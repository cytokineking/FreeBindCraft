// omm's relax as a library unit (cf-af2 --relax links it): AlphaFold2's amber relax (pipeline.h) on PDB text.
#include "pipeline.h"
#include "lbfgs/lbfgs.cpp"   // (OpenMM's bundled liblbfgs, MIT: one unit with the relax)

namespace omm_relax {
// the relaxed structure as PDB text (hydrogens included, B-factors per residue); a one-line summary into `summary`
std::string relaxPdbText(const std::string& pdb, int maxOuter, int maxIterations, unsigned seed, std::string& summary) {
    RelaxOptions o; o.maxOuter = maxOuter; o.maxIterations = maxIterations; o.seed = seed;
    RelaxResult r = relaxProtein(readPdb(pdb), o);
    char b[256];
    snprintf(b, sizeof b, "energy %.1f -> %.1f kcal/mol, rmsd %.3f A, %d pass%s, %d residues with violations", r.einit, r.efinal, r.rmsd, r.passes, r.passes == 1 ? "" : "es", r.violatingResidues);
    summary = b;
    return writePdb(r.relaxed);
}
}  // namespace omm_relax
