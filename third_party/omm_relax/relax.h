// omm's relax: AlphaFold2's amber relax (alphafold/relax: PDBFixer's cleaning, amber99sb, heavy-atom restraints, L-BFGS,
// the violation-driven outer loop) natively. This file: a structure read from PDB, its amber99sb System built from the
// generated tables (amber99sb.inc, gen_amber99sb.py: every term OpenMM's createSystem makes, given per residue), and
// a double-precision energy on the host (the reference the GPU's is held to).
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
#include "amber99sb.inc"

namespace omm_relax {

#ifdef OMM_RELAX_THROW_ON_FAIL
[[noreturn]] inline void fail(const std::string& m) { throw std::runtime_error("omm relax: " + m); }
#else
[[noreturn]] inline void fail(const std::string& m) { fprintf(stderr, "omm relax: %s\n", m.c_str()); exit(1); }
#endif

// ---- a structure: chains of residues of named atoms (positions in nm)
struct Atom { std::string name, element; double x[3]; double bfactor = 0; };
struct Residue { std::string name, chain, id; std::vector<Atom> atoms; int find(const std::string& n) const { for (size_t k = 0; k < atoms.size(); k++) if (atoms[k].name == n) return k; return -1; } };
struct Structure { std::vector<std::vector<Residue>> chains; };

inline std::string trim(const std::string& s) { size_t a = s.find_first_not_of(' '), b = s.find_last_not_of(' '); return a == std::string::npos ? "" : s.substr(a, b - a + 1); }

inline Structure readPdb(const std::string& text) {
    Structure s; std::istringstream in(text); std::string l; std::string lastChain = "\x01", lastRes = "";
    while (std::getline(in, l)) {
        if (l.compare(0, 4, "ATOM") != 0 && l.compare(0, 6, "HETATM") != 0) { if (l.compare(0, 3, "TER") == 0) lastChain = "\x01"; continue; }
        if (l.size() < 54) fail("a short ATOM record: " + l);
        Atom a; a.name = trim(l.substr(12, 4));
        for (int k = 0; k < 3; k++) a.x[k] = std::stod(l.substr(30 + 8 * k, 8)) * 0.1;
        a.bfactor = l.size() >= 66 ? std::atof(l.substr(60, 6).c_str()) : 0;
        a.element = l.size() >= 78 ? trim(l.substr(76, 2)) : "";
        if (a.element.empty()) { for (char c : a.name) if (isalpha(c)) { a.element = std::string(1, c); break; } }
        const std::string chain = l.substr(21, 1), rid = l.substr(22, 5), rname = trim(l.substr(17, 3));
        if (chain != lastChain) { s.chains.emplace_back(); lastChain = chain; lastRes = ""; }
        if (rid != lastRes) { Residue r; r.name = rname; r.chain = chain; r.id = rid; s.chains.back().push_back(r); lastRes = rid; }
        s.chains.back().back().atoms.push_back(a);
    }
    return s;
}

// PDB text as OpenMM's PDBFile writes it (AlphaFold's relaxed output): one TER a chain, positions in A to 0.001.
// Canonicalizes N-terminal amine proton H -> H1 when H2 and H3 are present (and H1 absent) for tmol/Rosetta parity.
inline std::string writePdb(const Structure& s) {
    std::string out; char buf[128]; int serial = 1;
    for (const auto& ch : s.chains) {
        if (ch.empty()) continue;
        for (const Residue& R : ch) {
            const bool renameNtermH = (R.find("H2") >= 0 && R.find("H3") >= 0 && R.find("H1") < 0);
            for (const Atom& a : R.atoms) {
                std::string an = (renameNtermH && a.name == "H") ? std::string("H1") : a.name;
                if (an.size() < 4 && isalpha((unsigned char)an[0]) && a.element.size() < 2) an = " " + an;
                snprintf(buf, sizeof buf, "ATOM  %5d %-4s %3s %s%5s   %8.3f%8.3f%8.3f  1.00%6.2f          %2s  \n", serial++ % 100000, an.c_str(), R.name.c_str(), R.chain.c_str(), R.id.c_str(),
                         a.x[0] * 10, a.x[1] * 10, a.x[2] * 10, a.bfactor, a.element.c_str());
                out += buf;
            }
        }
        const Residue& L = ch.back();
        snprintf(buf, sizeof buf, "TER   %5d      %3s %s%5s\n", serial++ % 100000, L.name.c_str(), L.chain.c_str(), L.id.c_str()); out += buf;
    }
    return out + "END\n";
}

// ---- the tables
struct TermDef { char kind, next; std::vector<std::pair<int, std::string>> at; double p[3]; std::vector<int> nid; };   // nid: at's names interned (nameId)   // kind: B(ond) C(onstraint) A(ngle) T(orsion); next: '*' any, 'A' not a proline, 'P' a proline
struct AtomDef { std::string name, element, cls; double q, sig, eps, mass; };
struct VariantDef { std::vector<AtomDef> atoms; std::vector<TermDef> terms; int find(const std::string& n) const { for (size_t k = 0; k < atoms.size(); k++) if (atoms[k].name == n) return k; return -1; } };
struct ImproperDef { std::string cls[4]; std::vector<int> per; std::vector<double> phase, k; };   // cls[0] the centre; "" a wildcard
struct HydrogenDef { std::string res, name, parent, variants, terminal; double maxph; };
struct Tables {
    std::map<std::string, VariantDef> var;               // "ALA M", "HID N", ...
    std::map<char, std::vector<TermDef>> ssbond;         // the terms between two disulfide-bonded CYX (sides 0 and 1)
    std::vector<HydrogenDef> hydrogens;
    std::vector<ImproperDef> impropers;           // amber99sb's, in its order
    std::map<std::string, std::vector<TermDef>> oxtSoft;   // PDBFixer's soft force field through a C-terminal residue's OXT
};
// atom names as small integers (buildSystem's lookups)
inline int nameId(const std::string& n) { static std::unordered_map<std::string, int> ids; auto it = ids.find(n); if (it != ids.end()) return it->second; const int k = ids.size(); ids[n] = k; return k; }
inline const Tables& tables() {
    static Tables T; static bool done = false;
    if (done) return T;
    std::istringstream in(AMBER99SB_TABLE); std::string line; VariantDef* cur = nullptr; std::vector<TermDef>* curTerms = nullptr;
    auto term = [](std::istringstream& ls, char kind) {
        TermDef t; t.kind = kind; std::string nx; ls >> nx; t.next = nx[0]; const int na = kind == 'A' ? 3 : (kind == 'T' || kind == 'I') ? 4 : 2, np = (kind == 'T' || kind == 'I') ? 3 : kind == 'C' ? 1 : 2;
        for (int k = 0; k < na; k++) { int o; std::string n; ls >> o >> n; t.at.push_back({o, n}); }
        for (int k = 0; k < np; k++) ls >> t.p[k];
        for (auto& a : t.at) t.nid.push_back(nameId(a.second));
        return t;
    };
    while (std::getline(in, line)) {
        std::istringstream ls(line); std::string tag; if (!(ls >> tag)) continue;
        if (tag == "VAR") { std::string n, st; ls >> n >> st; cur = &T.var[n + " " + st]; curTerms = &cur->terms; }
        else if (tag == "SSBOND") { std::string st; ls >> st; curTerms = &T.ssbond[st[0]]; cur = nullptr; }
        else if (tag == "A") { AtomDef a; ls >> a.name >> a.element >> a.cls >> a.q >> a.sig >> a.eps >> a.mass; cur->atoms.push_back(a); }
        else if (tag == "IMPDEF") { ImproperDef d; for (auto& c : d.cls) { ls >> c; if (c == "*") c.clear(); } int nt; ls >> nt; for (int k = 0; k < nt; k++) { double a, b, c; ls >> a >> b >> c; d.per.push_back((int)a); d.phase.push_back(b); d.k.push_back(c); } T.impropers.push_back(d); }
        else if (tag == "BOND") curTerms->push_back(term(ls, 'B'));
        else if (tag == "CONS") curTerms->push_back(term(ls, 'C'));
        else if (tag == "ANGLE") curTerms->push_back(term(ls, 'A'));
        else if (tag == "TORS") curTerms->push_back(term(ls, 'T'));
        else if (tag == "OXTSOFT") { std::string rn, k; ls >> rn >> k; T.oxtSoft[rn].push_back(term(ls, k == "BOND" ? 'B' : k == "ANGLE" ? 'A' : k == "IMPR" ? 'I' : 'T')); }
        else if (tag == "IMPR") curTerms->push_back(term(ls, 'I'));
        else if (tag == "H") { HydrogenDef h; std::string mp; ls >> h.res >> h.name >> h.parent >> mp >> h.variants >> h.terminal; h.maxph = std::strtod(mp.c_str(), nullptr); T.hydrogens.push_back(h); }   // (maxph may be "inf")
    }
    done = true; return T;
}

// ---- a System: amber99sb on a structure that has every atom its templates want (heavy atoms, OXT, hydrogens)
struct Bond { int i, j; double r0, k; };
struct Constraint { int i, j; double d; };
struct Angle { int i, j, l; double th0, k; };
struct Torsion { int i, j, l, m; int per; double phase, k; };
struct Exception { int i, j; double qq, sig, eps; };
struct System {
    int n = 0;
    std::vector<double> x;                                       // positions, nm (3n)
    std::vector<double> q, sig, eps, mass; std::vector<char> heavy; std::vector<std::string> element, cls;
    std::vector<int> resOf; std::vector<std::string> names;      // each atom's residue (flat index) and name
    std::vector<Bond> bonds; std::vector<Constraint> cons; std::vector<Angle> angles; std::vector<Torsion> torsions;
    std::vector<Exception> exceptions;                           // every 1-2 and 1-3 pair (qq = eps = 0) and 1-4 pair (scaled)
    std::vector<std::string> variant;                            // per residue ("HIE", "CYX", ...)
};

// a residue's variant from the hydrogens it has, as amber99sb's templates tell them apart
inline std::string variantOf(const Residue& r) {
    auto has = [&](const char* n) { return r.find(n) >= 0; };
    if (r.name == "HIS") return has("HD1") && has("HE2") ? "HIP" : has("HD1") ? "HID" : "HIE";
    if (r.name == "CYS") return has("HG") ? "CYS" : "CYX";
    if (r.name == "ASP") return has("HD2") ? "ASH" : "ASP";
    if (r.name == "GLU") return has("HE2") ? "GLH" : "GLU";
    if (r.name == "LYS") return has("HZ3") ? "LYS" : "LYN";
    return r.name;
}

// Topology.createDisulfideBonds on n sulfurs at at(k): each in turn to the nearest earlier one still free, within 0.3 nm
template <class At> std::vector<std::pair<int, int>> disulfidePairs(int n, At at) {
    std::vector<std::pair<int, int>> out; std::vector<char> taken(n, 0);
    for (int b = 0; b < n; b++) {
        int best = -1; double least = 0.3 * 0.3;
        for (int a = 0; a < b; a++) {
            double d2 = 0; for (int m = 0; m < 3; m++) d2 += std::pow(at(a)[m] - at(b)[m], 2);
            if (d2 < least && !taken[a]) { least = d2; best = a; }
        }
        if (best >= 0) { taken[best] = taken[b] = 1; out.push_back({best, b}); }
    }
    return out;
}

inline System buildSystem(const Structure& s) {
    const Tables& T = tables(); System S;
    std::vector<std::vector<int>> first;              // per chain, per residue: the residue's first atom index
    std::vector<const VariantDef*> vdef; std::vector<int> resBase; std::vector<std::pair<int, int>> resPos;   // (chain, index)
    for (size_t c = 0; c < s.chains.size(); c++) {
        for (size_t r = 0; r < s.chains[c].size(); r++) {
            const Residue& R = s.chains[c][r];
            const std::string v = variantOf(R);
            const char st = r == 0 ? 'N' : (r + 1 == s.chains[c].size() ? 'C' : 'M');
            auto it = T.var.find(v + " " + st);
            if (it == T.var.end()) fail("no amber99sb template for " + v + " (" + std::string(1, st) + ") at residue " + R.id + " chain " + R.chain);
            const VariantDef& D = it->second;
            if (D.atoms.size() != R.atoms.size()) fail("residue " + R.name + " " + R.id + " has " + std::to_string(R.atoms.size()) + " atoms, its template " + std::to_string(D.atoms.size()));
            resBase.push_back(S.n); vdef.push_back(&D); resPos.push_back({(int)c, (int)r}); S.variant.push_back(v);
            for (const Atom& a : R.atoms) {
                const int k = D.find(a.name); if (k < 0) fail("atom " + a.name + " of " + R.name + " " + R.id + " is not in its template");
                const AtomDef& d = D.atoms[k];
                for (int m = 0; m < 3; m++) S.x.push_back(a.x[m]);
                S.q.push_back(d.q); S.sig.push_back(d.sig); S.eps.push_back(d.eps); S.mass.push_back(d.mass); S.heavy.push_back(d.element != "H"); S.element.push_back(d.element); S.cls.push_back(d.cls);
                S.resOf.push_back((int)resBase.size() - 1); S.names.push_back(a.name); S.n++;
            }
        }
    }
    // atom lookup: (flat residue, name id), through each residue's table of its atoms by name id
    std::vector<std::vector<int>> lut(vdef.size());
    for (int res = 0; res < (int)vdef.size(); res++) {
        const auto [c, r] = resPos[res]; const Residue& R = s.chains[c][r];
        for (int k = 0; k < (int)R.atoms.size(); k++) { const int id = nameId(R.atoms[k].name); if (id >= (int)lut[res].size()) lut[res].resize(id + 1, -1); if (lut[res][id] < 0) lut[res][id] = resBase[res] + k; }
    }
    auto atomAt = [&](int res, int id) { return id < (int)lut[res].size() ? lut[res][id] : -1; };
    auto neighbour = [&](int res, int off) {            // the flat index of the residue off along its chain, or -1
        const auto [c, r] = resPos[res]; const int t = r + off;
        if (t < 0 || t >= (int)s.chains[c].size()) return -1;
        return res + off;
    };
    std::vector<std::pair<int, int>> graph;
    auto instantiate = [&](const TermDef& t, auto resolve) {
        int ix[4]; for (size_t k = 0; k < t.at.size(); k++) { const int a = resolve(t.at[k].first, t.nid[k]); if (a < 0) return; ix[k] = a; }
        if (t.kind == 'B') { S.bonds.push_back({ix[0], ix[1], t.p[0], t.p[1]}); graph.push_back({ix[0], ix[1]}); }
        else if (t.kind == 'C') { S.cons.push_back({ix[0], ix[1], t.p[0]}); graph.push_back({ix[0], ix[1]}); }
        else if (t.kind == 'A') S.angles.push_back({ix[0], ix[1], ix[2], t.p[0], t.p[1]});
        else {
            // an improper (a1, a2, centre, a4): OpenMM orders a1 and a2 by atom index when they are the same element
            if (t.kind == 'I' && S.element[ix[0]] == S.element[ix[1]] && ix[0] > ix[1]) std::swap(ix[0], ix[1]);
            S.torsions.push_back({ix[0], ix[1], ix[2], ix[3], (int)t.p[0], t.p[1], t.p[2]});
        }
    };
    for (int res = 0; res < (int)vdef.size(); res++) {
        const int nx = neighbour(res, 1); const bool nextPro = nx >= 0 && S.variant[nx] == "PRO";
        for (const TermDef& t : vdef[res]->terms) {
            if ((t.next == 'A' && nextPro) || (t.next == 'P' && !nextPro)) continue;
            instantiate(t, [&](int o, int id) { const int r2 = neighbour(res, o); return r2 < 0 ? -1 : atomAt(r2, id); });
        }
    }
    // disulfides: CYX pairs with SG within 0.3 nm (OpenMM's Topology.createDisulfideBonds)
    std::vector<int> cyx; for (int res = 0; res < (int)vdef.size(); res++) if (S.variant[res] == "CYX") cyx.push_back(res);
    std::vector<char> paired(vdef.size(), 0);
    for (const auto& p : disulfidePairs(cyx.size(), [&](int k) { return &S.x[3 * atomAt(cyx[k], nameId("SG"))]; })) {
        paired[cyx[p.first]] = paired[cyx[p.second]] = 1;
        for (const TermDef& t : T.ssbond.at('M')) instantiate(t, [&](int side, int id) { return atomAt(cyx[side == 0 ? p.first : p.second], id); });
    }
    for (int res : cyx) if (!paired[res]) fail("a CYS without its hydrogen and no disulfide partner (residue " + std::to_string(res) + ")");
    // the exceptions, from the bond graph as NonbondedForce.createExceptionsFromBonds: 1-2 and 1-3 excluded, 1-4 scaled
    std::vector<std::vector<int>> nb(S.n);
    for (auto [i, j] : graph) { nb[i].push_back(j); nb[j].push_back(i); }
    for (auto& v : nb) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); }
    // the impropers, as OpenMM's ForceField makes them (_matchImproper, "default" ordering): every atom with three or
    // more bonded atoms, every three of them in index order; the first permutation of the three matching a definition's
    // classes (a later definition without wildcards overriding one with), written (a1, a2, centre, a4) with a1 and a2
    // swapped by index when they are one element, else when a1 is not a carbon and a2 is (or is heavier)
    std::unordered_map<std::string, int> clsId; auto cid = [&](const std::string& c) { if (c.empty()) return -1; auto it = clsId.find(c); if (it != clsId.end()) return it->second; const int k = clsId.size(); clsId[c] = k; return k; };
    std::vector<int> acls(S.n); for (int i = 0; i < S.n; i++) acls[i] = cid(S.cls[i]);
    struct Imp { int c[4]; bool wild; const ImproperDef* d; }; std::vector<Imp> imps;
    for (const ImproperDef& d : T.impropers) { Imp m; for (int k = 0; k < 4; k++) m.c[k] = cid(d.cls[k]); m.wild = m.c[0] < 0 || m.c[1] < 0 || m.c[2] < 0 || m.c[3] < 0; m.d = &d; imps.push_back(m); }
    for (int c = 0; c < S.n; c++) {
        const auto& b = nb[c]; if (b.size() < 3) continue;
        for (size_t x = 0; x < b.size(); x++) for (size_t y = x + 1; y < b.size(); y++) for (size_t z = y + 1; z < b.size(); z++) {
            const int tor[4] = {c, b[x], b[y], b[z]};
            const ImproperDef* md = nullptr; int ma[4];
            auto isC = [&](int a, int want) { return want < 0 || acls[a] == want; };
            for (const Imp& im : imps) {
                const ImproperDef& d = *im.d; const int* cl = im.c;
                if (md && im.wild) continue;
                if (!isC(tor[0], cl[0])) continue;
                static const int perm[6][3] = {{1, 2, 3}, {1, 3, 2}, {2, 1, 3}, {2, 3, 1}, {3, 1, 2}, {3, 2, 1}};
                for (auto& p : perm) {
                    if (!isC(tor[p[0]], cl[1]) || !isC(tor[p[1]], cl[2]) || !isC(tor[p[2]], cl[3])) continue;
                    int a1 = tor[p[0]], a2 = tor[p[1]];
                    const std::string &e1 = S.element[a1], &e2 = S.element[a2];
                    if (e1 == e2 && a1 > a2) std::swap(a1, a2);
                    else if (e1 != "C" && (e2 == "C" || S.mass[a1] < S.mass[a2])) std::swap(a1, a2);
                    ma[0] = a1; ma[1] = a2; ma[2] = tor[0]; ma[3] = tor[p[2]]; md = &d;
                    break;
                }
            }
            if (md) for (size_t k = 0; k < md->k.size(); k++) if (md->k[k] != 0) S.torsions.push_back({ma[0], ma[1], ma[2], ma[3], md->per[k], md->phase[k], md->k[k]});
        }
    }
    std::vector<std::pair<long long, int>> seen;    // (pair, bonds apart): each pair at the fewest, in pair order
    auto key = [&](int a, int b) { const auto k = std::minmax(a, b); return (long long)k.first * S.n + k.second; };
    for (int i = 0; i < S.n; i++) {
        for (int j : nb[i]) seen.push_back({key(i, j), 1});
        for (int j : nb[i]) for (int l : nb[j]) if (l != i) seen.push_back({key(i, l), 2});
        for (int j : nb[i]) for (int l : nb[j]) for (int m : nb[l]) if (m != j && m != i) seen.push_back({key(i, m), 3});
    }
    std::sort(seen.begin(), seen.end());
    for (size_t q = 0; q < seen.size(); q++) {
        if (q > 0 && seen[q].first == seen[q - 1].first) continue;
        const int i = seen[q].first / S.n, j = seen[q].first % S.n, d = seen[q].second;
        if (d < 3) S.exceptions.push_back({i, j, 0, 1, 0});
        else S.exceptions.push_back({i, j, 0.833333 * S.q[i] * S.q[j], 0.5 * (S.sig[i] + S.sig[j]), 0.5 * std::sqrt(S.eps[i] * S.eps[j])});
    }
    return S;
}

// a periodic torsion k (1 + cos(n phi - phase)) on atoms i j l m: its energy, its forces added to f (GROMACS's
// formulation: phi the IUPAC dihedral)
inline double torsionTerm(const double* x, int i, int j, int l, int m, int per, double phase, double k, double* f) {
    auto cross = [](const double* a, const double* b, double* o) { o[0] = a[1] * b[2] - a[2] * b[1]; o[1] = a[2] * b[0] - a[0] * b[2]; o[2] = a[0] * b[1] - a[1] * b[0]; };
    auto dot = [](const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    double rij[3], rkj[3], rkl[3]; for (int q = 0; q < 3; q++) { rij[q] = x[3 * i + q] - x[3 * j + q]; rkj[q] = x[3 * l + q] - x[3 * j + q]; rkl[q] = x[3 * l + q] - x[3 * m + q]; }
    double mv[3], nv[3]; cross(rij, rkj, mv); cross(rkj, rkl, nv);
    const double m2 = dot(mv, mv), n2 = dot(nv, nv), rkjn = std::sqrt(dot(rkj, rkj));
    double c = dot(mv, nv) / std::sqrt(m2 * n2); c = std::max(-1.0, std::min(1.0, c));
    const double phi = (dot(rij, nv) < 0 ? -1.0 : 1.0) * std::acos(c);
    const double E = k * (1 + std::cos(per * phi - phase)), dV = -k * per * std::sin(per * phi - phase);
    const double p_ = dot(rij, rkj) / (rkjn * rkjn), q_ = dot(rkl, rkj) / (rkjn * rkjn);
    for (int q = 0; q < 3; q++) {
        const double fi = -dV * rkjn / m2 * mv[q], fl = dV * rkjn / n2 * nv[q];
        f[3 * i + q] += fi; f[3 * m + q] += fl; f[3 * j + q] += -fi + p_ * fi - q_ * fl; f[3 * l + q] += -fl - p_ * fi + q_ * fl;
    }
    return E;
}
// a harmonic angle 0.5 k (theta - th0)^2 on i j l
inline double angleTerm(const double* x, int i, int j, int l, double th0, double k, double* f) {
    double u[3], v[3]; for (int q = 0; q < 3; q++) { u[q] = x[3 * i + q] - x[3 * j + q]; v[q] = x[3 * l + q] - x[3 * j + q]; }
    const double ru = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]), rv = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    double c = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (ru * rv); c = std::max(-1.0, std::min(1.0, c));
    const double dth = std::acos(c) - th0, s = std::max(1e-12, std::sqrt(1 - c * c)), g = -k * dth / s;
    for (int q = 0; q < 3; q++) {
        const double dci = (v[q] / (ru * rv) - c * u[q] / (ru * ru)), dcl = (u[q] / (ru * rv) - c * v[q] / (rv * rv));
        f[3 * i + q] -= g * dci; f[3 * l + q] -= g * dcl; f[3 * j + q] += g * (dci + dcl);
    }
    return 0.5 * k * dth * dth;
}

// ---- energies (kJ/mol) and forces (kJ/mol/nm) on the host, in double: bonds, angles, torsions, nonbonded (all pairs, no
// cutoff, the exceptions in place of their pairs), and the restraints (k to x0 on the atoms with restrain[i])
struct Energies { double bond = 0, angle = 0, torsion = 0, nonbonded = 0, restraint = 0; double total() const { return bond + angle + torsion + nonbonded + restraint; } };
constexpr double ONE_4PI_EPS0 = 138.935456;
inline Energies energyHost(const System& S, const double* x, double* f, const std::vector<char>& restrain, const std::vector<double>& x0, double kRestraint) {
    Energies E; std::fill(f, f + 3 * S.n, 0.0);
    auto d3 = [&](int i, int j, double* d) { for (int m = 0; m < 3; m++) d[m] = x[3 * i + m] - x[3 * j + m]; };
    for (const Bond& b : S.bonds) {
        double d[3]; d3(b.i, b.j, d); const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), dr = r - b.r0;
        E.bond += 0.5 * b.k * dr * dr; const double g = b.k * dr / r;
        for (int m = 0; m < 3; m++) { f[3 * b.i + m] -= g * d[m]; f[3 * b.j + m] += g * d[m]; }
    }
    for (const Angle& a : S.angles) {
        double u[3], v[3]; d3(a.i, a.j, u); d3(a.l, a.j, v);
        const double ru = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]), rv = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        double c = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (ru * rv); c = std::max(-1.0, std::min(1.0, c));
        const double th = std::acos(c), dth = th - a.th0; E.angle += 0.5 * a.k * dth * dth;
        const double s = std::max(1e-12, std::sqrt(1 - c * c)), g = -a.k * dth / s;   // dE/dcos
        for (int m = 0; m < 3; m++) {
            const double dci = (v[m] / (ru * rv) - c * u[m] / (ru * ru)), dcl = (u[m] / (ru * rv) - c * v[m] / (rv * rv));
            f[3 * a.i + m] -= g * dci; f[3 * a.l + m] -= g * dcl; f[3 * a.j + m] += g * (dci + dcl);
        }
    }
    for (const Torsion& t : S.torsions) {   // (GROMACS's formulation: phi the IUPAC dihedral, trans = pi)
        auto cross = [](const double* a, const double* b, double* o) { o[0] = a[1] * b[2] - a[2] * b[1]; o[1] = a[2] * b[0] - a[0] * b[2]; o[2] = a[0] * b[1] - a[1] * b[0]; };
        auto dot = [](const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
        double rij[3], rkj[3], rkl[3]; d3(t.i, t.j, rij); d3(t.l, t.j, rkj); d3(t.l, t.m, rkl);
        double mv[3], nv[3]; cross(rij, rkj, mv); cross(rkj, rkl, nv);
        const double m2 = dot(mv, mv), n2 = dot(nv, nv), rkjn = std::sqrt(dot(rkj, rkj));
        double c = dot(mv, nv) / std::sqrt(m2 * n2); c = std::max(-1.0, std::min(1.0, c));
        const double phi = (dot(rij, nv) < 0 ? -1.0 : 1.0) * std::acos(c);
        E.torsion += t.k * (1 + std::cos(t.per * phi - t.phase));
        const double dV = -t.k * t.per * std::sin(t.per * phi - t.phase);
        const double p_ = dot(rij, rkj) / (rkjn * rkjn), q_ = dot(rkl, rkj) / (rkjn * rkjn);
        for (int m = 0; m < 3; m++) {
            const double fi = -dV * rkjn / m2 * mv[m], fl = dV * rkjn / n2 * nv[m];
            f[3 * t.i + m] += fi; f[3 * t.m + m] += fl;
            f[3 * t.j + m] += -fi + p_ * fi - q_ * fl;
            f[3 * t.l + m] += -fl - p_ * fi + q_ * fl;
        }
    }
    // nonbonded: all pairs, minus the excepted ones, plus the exceptions' own
    std::set<std::pair<int, int>> ex; for (const Exception& e : S.exceptions) ex.insert({e.i, e.j});
    auto pair = [&](int i, int j, double qq, double sg, double ep) {
        double d[3]; d3(i, j, d); const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2], ir2 = 1 / r2, ir = std::sqrt(ir2);
        const double s6 = std::pow(sg * sg * ir2, 3);
        E.nonbonded += ONE_4PI_EPS0 * qq * ir + 4 * ep * (s6 * s6 - s6);
        const double g = (ONE_4PI_EPS0 * qq * ir + 24 * ep * (2 * s6 * s6 - s6)) * ir2;
        for (int m = 0; m < 3; m++) { f[3 * i + m] += g * d[m]; f[3 * j + m] -= g * d[m]; }
    };
    for (int i = 0; i < S.n; i++)
        for (int j = i + 1; j < S.n; j++)
            if (!ex.count({i, j})) pair(i, j, S.q[i] * S.q[j], 0.5 * (S.sig[i] + S.sig[j]), std::sqrt(S.eps[i] * S.eps[j]));
    for (const Exception& e : S.exceptions) if (e.qq != 0 || e.eps != 0) pair(e.i, e.j, e.qq, e.sig, e.eps);
    for (int i = 0; i < S.n; i++) if (restrain[i]) {
        double d[3]; for (int m = 0; m < 3; m++) d[m] = x[3 * i + m] - x0[3 * i + m];
        E.restraint += 0.5 * kRestraint * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        for (int m = 0; m < 3; m++) f[3 * i + m] -= kRestraint * d[m];
    }
    return E;
}

}  // namespace omm_relax
