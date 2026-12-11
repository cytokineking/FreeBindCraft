// omm-relax: AlphaFold2's amber relax, natively on the GPU - a predicted PDB in, the relaxed PDB (hydrogens included,
// B-factors per residue) out, as alphafold.relax.AmberRelaxation with run_alphafold.py's settings.
//   omm-relax --pdb=<prediction.pdb> --out=<relaxed.pdb> [--max-outer=3] [--max-iterations=0] [--tolerance=9.99976] [--seed=0]
//   omm-relax --serve [--max-outer=3] [--max-iterations=0] [--tolerance=9.99976] [--seed=0]
// (--max-iterations: L-BFGS iterations a pass, 0 none - AlphaFold's run_alphafold.py 0, ColabFold 2000; --tolerance:
// kJ/mol/nm, AlphaFold's 9.99976 = 2.39 kcal/mol/nm, ColabFold's fork 99.9976)
#define OMM_RELAX_THROW_ON_FAIL
#include "pipeline.h"
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>

using namespace omm_relax;

namespace {

std::string jsonEscape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 16);
    for (unsigned char c : s) {
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    snprintf(buf, sizeof buf, "\\u%04x", (unsigned)c);
                    out += buf;
                } else {
                    out.push_back((char)c);
                }
        }
    }
    return out;
}

bool parseJsonString(const std::string& s, size_t& pos, std::string& out, std::string& err) {
    if (pos >= s.size() || s[pos] != '"') { err = "expected string"; return false; }
    pos++;
    out.clear();
    while (pos < s.size()) {
        char c = s[pos++];
        if (c == '"') return true;
        if (c == '\\') {
            if (pos >= s.size()) { err = "unterminated escape"; return false; }
            char e = s[pos++];
            switch (e) {
                case '"':  out.push_back('"'); break;
                case '\\': out.push_back('\\'); break;
                case '/':  out.push_back('/'); break;
                case 'b':  out.push_back('\b'); break;
                case 'f':  out.push_back('\f'); break;
                case 'n':  out.push_back('\n'); break;
                case 'r':  out.push_back('\r'); break;
                case 't':  out.push_back('\t'); break;
                case 'u': {
                    if (pos + 4 > s.size()) { err = "truncated \\u escape"; return false; }
                    unsigned code = 0;
                    for (int k = 0; k < 4; k++) {
                        char h = s[pos++];
                        code <<= 4;
                        if (h >= '0' && h <= '9') code |= (unsigned)(h - '0');
                        else if (h >= 'a' && h <= 'f') code |= (unsigned)(h - 'a' + 10);
                        else if (h >= 'A' && h <= 'F') code |= (unsigned)(h - 'A' + 10);
                        else { err = "invalid hex in \\u escape"; return false; }
                    }
                    if (code < 0x80) {
                        out.push_back((char)code);
                    } else if (code < 0x800) {
                        out.push_back((char)(0xC0 | (code >> 6)));
                        out.push_back((char)(0x80 | (code & 0x3F)));
                    } else {
                        out.push_back((char)(0xE0 | (code >> 12)));
                        out.push_back((char)(0x80 | ((code >> 6) & 0x3F)));
                        out.push_back((char)(0x80 | (code & 0x3F)));
                    }
                    break;
                }
                default: err = std::string("unknown escape \\") + e; return false;
            }
        } else {
            out.push_back(c);
        }
    }
    err = "unterminated string";
    return false;
}

bool parseFlatJsonObject(
    const std::string& s,
    std::map<std::string, std::string>& strFields,
    std::map<std::string, std::string>& numFields,
    std::string& err
) {
    auto skipWs = [&](size_t& p) { while (p < s.size() && std::isspace((unsigned char)s[p])) p++; };
    size_t pos = 0;
    skipWs(pos);
    if (pos >= s.size() || s[pos] != '{') { err = "expected '{'"; return false; }
    pos++;
    skipWs(pos);
    if (pos < s.size() && s[pos] == '}') return true;
    while (pos < s.size()) {
        skipWs(pos);
        std::string key;
        if (!parseJsonString(s, pos, key, err)) return false;
        skipWs(pos);
        if (pos >= s.size() || s[pos] != ':') { err = "expected ':' after key " + key; return false; }
        pos++;
        skipWs(pos);
        if (pos >= s.size()) { err = "unexpected end after ':'"; return false; }
        if (s[pos] == '"') {
            std::string val;
            if (!parseJsonString(s, pos, val, err)) return false;
            strFields[key] = val;
        } else if (s.compare(pos, 4, "null") == 0) {
            pos += 4;
        } else if (s.compare(pos, 4, "true") == 0) {
            pos += 4;
        } else if (s.compare(pos, 5, "false") == 0) {
            pos += 5;
        } else {
            size_t start = pos;
            if (s[pos] == '-') pos++;
            while (pos < s.size() && (std::isdigit((unsigned char)s[pos]) || s[pos] == '.' || s[pos] == 'e' || s[pos] == 'E' || s[pos] == '+' || s[pos] == '-')) {
                pos++;
            }
            if (pos == start) { err = "unsupported JSON value for key " + key; return false; }
            numFields[key] = s.substr(start, pos - start);
        }
        skipWs(pos);
        if (pos < s.size() && s[pos] == ',') { pos++; continue; }
        if (pos < s.size() && s[pos] == '}') { pos++; skipWs(pos); return pos == s.size(); }
        err = "expected ',' or '}'";
        return false;
    }
    err = "unterminated JSON object";
    return false;
}

RelaxResult runOne(const std::string& inPath, const std::string& outPath, const RelaxOptions& opt, double& dt) {
    if (opt.maxOuter <= 0) throw std::runtime_error("omm-relax: max-outer must be > 0");
    if (opt.maxIterations < 0) throw std::runtime_error("omm-relax: max-iterations must be >= 0");
    if (!std::isfinite(opt.tolerance) || opt.tolerance <= 0.0) {
        throw std::runtime_error("omm-relax: tolerance must be finite and > 0");
    }
    std::ifstream f(inPath);
    if (!f) throw std::runtime_error("omm-relax: cannot read " + inPath);
    std::string text((std::istreambuf_iterator<char>(f)), {});
    if (text.empty()) throw std::runtime_error("omm-relax: empty input PDB " + inPath);
    auto t0 = std::chrono::steady_clock::now();
    RelaxResult r = relaxProtein(readPdb(text), opt);
    dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (r.passes <= 0 || r.relaxed.chains.empty()) {
        throw std::runtime_error("omm-relax: minimization executed 0 passes or returned empty structure");
    }
    if (!std::isfinite(r.einit) || !std::isfinite(r.efinal) || !std::isfinite(r.rmsd) || !std::isfinite(dt)) {
        throw std::runtime_error("omm-relax: non-finite energy, RMSD, or timing after minimization");
    }
    std::ofstream ofs(outPath);
    if (!ofs) throw std::runtime_error("omm-relax: cannot write " + outPath);
    ofs << writePdb(r.relaxed);
    ofs.flush();
    if (!ofs) throw std::runtime_error("omm-relax: failed writing " + outPath);
    return r;
}

void printResultJson(const RelaxResult& r, double dt) {
    if (!std::isfinite(r.einit) || !std::isfinite(r.efinal) || !std::isfinite(r.rmsd) || !std::isfinite(dt)) {
        throw std::runtime_error("omm-relax: refusing to serialize non-finite metrics");
    }
    printf("{\"ok\": true, \"initial_energy\": %.4f, \"final_energy\": %.4f, \"rmsd\": %.4f, \"passes\": %d, \"evaluations\": %d, \"residues_with_violations\": %d, \"excluded\": %d, \"status\": %d, \"seconds\": %.3f}\n",
           r.einit, r.efinal, r.rmsd, r.passes, r.evaluations, r.violatingResidues, r.excluded, r.status, dt);
    fflush(stdout);
}

void printErrorJson(const std::string& msg) {
    const bool isCuda = msg.find("CUDA:") != std::string::npos;
    printf("{\"ok\": false, \"error\": \"%s\", \"cuda_error\": %s}\n",
           jsonEscape(msg).c_str(), isCuda ? "true" : "false");
    fflush(stdout);
}

int serveLoop(const RelaxOptions& defaults) {
    std::string line;
    while (std::getline(std::cin, line)) {
        size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) continue;
        std::map<std::string, std::string> strFields, numFields;
        std::string err;
        if (!parseFlatJsonObject(line, strFields, numFields, err)) {
            printErrorJson("invalid JSON request: " + err);
            continue;
        }
        const std::string cmd = strFields["cmd"];
        if (cmd == "ping") {
            printf("{\"ok\": true, \"protocol\": 1, \"mode\": \"serve\"}\n");
            fflush(stdout);
            continue;
        }
        if (cmd == "shutdown" || cmd == "quit" || cmd == "exit") {
            printf("{\"ok\": true, \"shutdown\": true}\n");
            fflush(stdout);
            return 0;
        }
        if (cmd == "relax") {
            try {
                const std::string inPath = strFields["pdb"];
                const std::string outPath = strFields["out"];
                if (inPath.empty() || outPath.empty()) {
                    printErrorJson("relax request requires non-empty 'pdb' and 'out' fields");
                    continue;
                }
                RelaxOptions reqOpt = defaults;
                if (numFields.count("max_outer")) reqOpt.maxOuter = std::stoi(numFields["max_outer"]);
                if (numFields.count("max_iterations")) reqOpt.maxIterations = std::stoi(numFields["max_iterations"]);
                if (numFields.count("tolerance")) reqOpt.tolerance = std::stod(numFields["tolerance"]);
                if (numFields.count("seed")) reqOpt.seed = (unsigned)std::stoul(numFields["seed"]);
                double dt = 0.0;
                RelaxResult r = runOne(inPath, outPath, reqOpt, dt);
                printResultJson(r, dt);
            } catch (const std::exception& e) {
                printErrorJson(e.what());
            }
            continue;
        }
        printErrorJson("unknown cmd: " + cmd);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    std::string in, out;
    RelaxOptions opt;
    bool serve = false;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto val = [&](const char* k) { size_t m = strlen(k); return a.compare(0, m, k) == 0 ? a.substr(m) : std::string(); };
        if (a == "--help" || a == "-h") {
            printf("usage: omm-relax --pdb=<in.pdb> --out=<out.pdb> [--max-outer=3] [--max-iterations=0] [--tolerance=9.99976] [--seed=0]\n"
                   "       omm-relax --serve [--max-outer=3] [--max-iterations=0] [--tolerance=9.99976] [--seed=0]\n");
            return 0;
        }
        if (a == "--serve") serve = true;
        else if (!val("--pdb=").empty()) in = val("--pdb=");
        else if (!val("--out=").empty()) out = val("--out=");
        else if (!val("--max-outer=").empty()) opt.maxOuter = std::stoi(val("--max-outer="));
        else if (!val("--seed=").empty()) opt.seed = (unsigned)std::stoul(val("--seed="));
        else if (!val("--max-iterations=").empty()) opt.maxIterations = std::stoi(val("--max-iterations="));
        else if (!val("--tolerance=").empty()) opt.tolerance = std::stod(val("--tolerance="));
        else { fprintf(stderr, "Error: omm-relax: unknown argument %s (--help)\n", argv[i]); return 1; }
    }
    if (serve) {
        return serveLoop(opt);
    }
    if (in.empty() || out.empty()) {
        fprintf(stderr, "usage: omm-relax --pdb=<in.pdb> --out=<out.pdb> [--max-outer=3] [--max-iterations=0] [--tolerance=9.99976] [--seed=0]\n");
        return 1;
    }
    try {
        double dt = 0.0;
        RelaxResult r = runOne(in, out, opt, dt);
        printResultJson(r, dt);
        return 0;
    } catch (const std::exception& e) {
        fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
