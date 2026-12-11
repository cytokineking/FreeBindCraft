// omm's relax: AlphaFold2's amber relax as run_alphafold.py runs it (alphafold/relax/relax.py, amber_minimize.py's
// run_pipeline): the prediction cleaned; then up to max_outer passes of a restrained minimization (heavy atoms
// restrained to the cleaned positions at 10 kcal/mol/A^2, but those of residues with a violation so far; L-BFGS at
// 2.39 kcal/mol/nm, no iteration limit), each followed by AlphaFold's violation check on the minimized heavy atoms and
// a fresh cleaning of them (place_hydrogens_every_iteration), until a pass leaves no violation. The output is the
// last pass's minimized structure, hydrogens included, every atom's B-factor its residue's CA B-factor in the
// prediction (utils.overwrite_b_factors).
#pragma once
#include "cleanup.h"
#include "minimize.h"
#include "violations.h"

namespace omm_relax {

// tolerance: the minimizer's, kJ/mol/nm - AlphaFold's 2.39 kcal/mol (every release, and its main since the 2025-09-02 unit
// fix: 2.39 kcal/mol/nm); ColabFold's fork of the relax converts it per A, 10x looser (100)
struct RelaxOptions { int maxOuter = 3; double stiffness = 10.0 /* kcal/mol/A^2 */, tolerance = 2.39 * 4.184 /* kJ/mol/nm */; int maxIterations = 0; unsigned seed = 0; };
struct RelaxResult {
    Structure relaxed;                      // hydrogens included
    double einit = 0, efinal = 0, rmsd = 0; // kcal/mol (the last pass's), A (all atoms, its start to its end)
    int passes = 0, evaluations = 0, violatingResidues = 0, excluded = 0, status = 0;
    std::vector<char> violations;           // per residue, after the last pass
};

// the heavy atoms of a structure as AlphaFold's protein.from_pdb_string keeps them (hydrogens dropped; OXT kept)
inline Structure heavyOnly(const Structure& s) {
    Structure h = s; for (auto& ch : h.chains) for (auto& R : ch) { std::vector<Atom> k; for (auto& a : R.atoms) if (a.element != "H") k.push_back(a); R.atoms = k; }
    return h;
}
inline void roundPdb(Structure& s) { for (auto& ch : s.chains) for (auto& R : ch) for (auto& a : R.atoms) for (int m = 0; m < 3; m++) a.x[m] = std::round(a.x[m] * 1e4) / 1e4; }

inline RelaxResult relaxProtein(const Structure& prediction, const RelaxOptions& opt) {
    if (opt.maxOuter <= 0) fail("maxOuter must be > 0 (refusing no-op relaxation)");
    if (opt.maxIterations < 0) fail("maxIterations must be >= 0");
    if (!std::isfinite(opt.tolerance) || opt.tolerance <= 0.0) fail("tolerance must be finite and > 0");
    if (prediction.chains.empty()) fail("input structure has no chains");
    for (const auto& ch : prediction.chains) for (const Residue& R : ch) if (R.atoms.empty()) fail("residue " + R.name + " " + R.id + " has no atoms: AlphaFold's relax takes only well-defined residues");
    // the prediction's per-residue B-factors (its CA's)
    std::vector<double> bres; for (const auto& ch : prediction.chains) for (const Residue& R : ch) { const int k = R.find("CA"); bres.push_back(k >= 0 ? R.atoms[k].bfactor : R.atoms[0].bfactor); }
    RelaxResult out; CleanInfo ci;
    Structure clean = cleanProtein(prediction, opt.seed, ci);
    if (clean.chains.empty()) fail("cleanProtein produced an empty structure (check for 1-residue chains)");
    std::set<int> exclude;
    double violations = 1e30; unsigned seed = opt.seed;
    const double kR = opt.stiffness * 4.184 * 100, tol = opt.tolerance;   // kJ/mol/nm^2, kJ/mol/nm
    for (int iter = 0; violations > 0 && iter < opt.maxOuter; iter++) {
        System S = buildSystem(clean);
        std::vector<char> rs(S.n); for (int i = 0; i < S.n; i++) rs[i] = S.heavy[i] && !exclude.count(S.resOf[i]);
        GpuSystem G; G.setup(S, rs, S.x, kR);
        std::vector<double> x = S.x, f(3 * S.n);
        out.einit = G.evaluate(x.data(), f.data()) / 4.184;
        if (!std::isfinite(out.einit)) fail("non-finite initial energy before minimization");
        MinimizeStats st; minimize(S, G, x, tol, opt.maxIterations, st); out.evaluations += st.evaluations; out.status = st.status;
        out.efinal = G.evaluate(x.data(), f.data()) / 4.184;
        if (!std::isfinite(out.efinal)) fail("non-finite final energy after minimization");
        double r2 = 0;
        for (int i = 0; i < 3 * S.n; i++) {
            if (!std::isfinite(x[i])) fail("non-finite coordinate after minimization");
            r2 += (x[i] - S.x[i]) * (x[i] - S.x[i]);
        }
        out.rmsd = std::sqrt(r2 / S.n) * 10;
        if (!std::isfinite(out.rmsd)) fail("non-finite RMSD after minimization");
        Structure minimized = clean; { int k = 0; for (auto& ch : minimized.chains) for (auto& R : ch) for (auto& a : R.atoms) { for (int m = 0; m < 3; m++) a.x[m] = x[3 * k + m]; k++; } }
        roundPdb(minimized);   // (AlphaFold reads the minimized structure back from PDB text)
        out.relaxed = minimized; out.passes = iter + 1;
        Structure prot = heavyOnly(minimized);
        ViolationReport v = findViolations(prot);
        out.violations = v.perResidue; out.violatingResidues = v.residues; violations = v.fraction;
        for (size_t r = 0; r < v.perResidue.size(); r++) if (v.perResidue[r]) exclude.insert(r);
        out.excluded = exclude.size();
        if (violations > 0 && iter + 1 < opt.maxOuter) { CleanInfo c2; clean = cleanProtein(prot, ++seed, c2); }   // (fresh hydrogens, as AlphaFold places them every pass)
    }
    if (out.passes <= 0 || out.relaxed.chains.empty()) fail("relaxProtein executed 0 minimization passes");
    { int r = 0; for (auto& ch : out.relaxed.chains) for (auto& R : ch) { for (auto& a : R.atoms) a.bfactor = bres[r]; r++; } }
    return out;
}

}  // namespace omm_relax
