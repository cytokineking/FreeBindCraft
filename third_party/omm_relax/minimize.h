// omm's relax: OpenMM's LocalEnergyMinimizer as its CPU and Reference platforms run it (ReferenceMinimize.cpp, OpenMM
// 8.6), on a GpuSystem. L-BFGS (liblbfgs's, run on the GPU by lbfgs_gpu.cuh: strong-Wolfe backtracking, epsilon = tolerance over the positions' RMS, xtol
// 1e-7 as for a platform without double precision) on the energy plus each constraint as a spring k (r - d)^2 / 2,
// k = 100 / the working tolerance (max(1e-4, the integrator's 1e-5)); after each pass, if a constraint is still off by
// more than that tolerance, k ten times stiffer and again (from the start if one was off by more than 100x), until they
// hold or stop improving; then the constraints applied exactly at the integrator's tolerance (SHAKE, mass-weighted).
#pragma once
#include "lbfgs_gpu.cuh"
#include "lbfgs/lbfgs.h"

namespace omm_relax {

// the constraints made to hold, |r - d| / d < tol, by SHAKE (mass-weighted along the bonds as they are)
inline void applyConstraints(const System& S, std::vector<double>& x, double tol) {
    const std::vector<double> ref = x;
    for (int it = 0; it < 1000; it++) {
        double worst = 0;
        for (const Constraint& c : S.cons) {
            double d[3], r[3], r2 = 0, dot = 0;
            for (int m = 0; m < 3; m++) { d[m] = x[3 * c.i + m] - x[3 * c.j + m]; r[m] = ref[3 * c.i + m] - ref[3 * c.j + m]; r2 += d[m] * d[m]; }
            worst = std::max(worst, std::fabs(std::sqrt(r2) - c.d) / c.d);
            for (int m = 0; m < 3; m++) dot += d[m] * r[m];
            const double wi = 1 / S.mass[c.i], wj = 1 / S.mass[c.j], g = (c.d * c.d - r2) / (2 * (wi + wj) * dot);
            for (int m = 0; m < 3; m++) { x[3 * c.i + m] += g * wi * r[m]; x[3 * c.j + m] -= g * wj * r[m]; }
        }
        if (worst < tol) return;
    }
    fail("the constraints did not converge in 1000 SHAKE iterations");
}
inline double constraintError(const System& S, const double* x) {
    double worst = 0;
    for (const Constraint& c : S.cons) { double r2 = 0; for (int m = 0; m < 3; m++) r2 += std::pow(x[3 * c.i + m] - x[3 * c.j + m], 2); worst = std::max(worst, std::fabs(std::sqrt(r2) - c.d) / c.d); }
    return worst;
}

struct MinimizeStats { int evaluations = 0, passes = 0; int status = 0; };
inline void minimize(const System& S, GpuSystem& G, std::vector<double>& x, double tolerance, int maxIterations, MinimizeStats& st, double constraintTol = 1e-5) {
    const int n = S.n;
    if (n <= 0) fail("cannot minimize empty system");
    if (!std::isfinite(tolerance) || tolerance <= 0.0) fail("tolerance must be finite and > 0");
    if (maxIterations < 0) fail("maxIterations must be >= 0");
    const double workingTol = std::max(1e-4, constraintTol); double k = 100 / workingTol;
    applyConstraints(S, x, workingTol);
    const std::vector<double> initial = x;
    double norm = 0; for (double v : x) norm += v * v; norm /= n; norm = norm < 1 ? 1 : std::sqrt(norm);
    if (!std::isfinite(norm)) fail("non-finite initial coordinate norm");
    GpuLbfgs lb(G, nullptr);   // (the positions on the device throughout; back to the host after each pass for the constraints' test)
    G.copy(G.x, x.data(), 3 * n * 8, cudaMemcpyHostToDevice);
    double prev1 = 1e10, prev2 = 1e10;
    while (true) {
        G.setConstraintK(k); st.status = lb.run(tolerance / norm, maxIterations, st.evaluations); st.passes++;
        if (isHardLbfgsFailure(st.status)) {
            fail("L-BFGS minimization failed with hard error status " + std::to_string(st.status));
        }
        G.copy(x.data(), G.x, 3 * n * 8, cudaMemcpyDeviceToHost);
        for (double v : x) {
            if (!std::isfinite(v)) fail("non-finite coordinate produced by L-BFGS minimization");
        }
        const double err = constraintError(S, x.data());
        if (!std::isfinite(err)) fail("non-finite constraint error after L-BFGS minimization");
        if (err <= workingTol) break;
        if (err >= prev2) break;
        prev2 = prev1; prev1 = err; k *= 10;
        if (err > 100 * workingTol) G.copy(G.x, initial.data(), 3 * n * 8, cudaMemcpyHostToDevice);
    }
    G.setConstraintK(0);
    if (constraintTol < workingTol) applyConstraints(S, x, constraintTol);
    for (double v : x) {
        if (!std::isfinite(v)) fail("non-finite coordinate after final SHAKE constraints");
    }
}

}  // namespace omm_relax
