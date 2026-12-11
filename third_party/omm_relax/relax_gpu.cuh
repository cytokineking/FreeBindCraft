// omm's relax on the GPU: a System's energy and forces (relax.h's, as energyHost computes them) for the minimizer, and
// the hydrogens' force field for the cleaning. Nonbonded: every pair, no cutoff (amber99sb in vacuum, as AlphaFold's
// relax runs it), over 32 x 32 tiles (rxTiles), in float relative to each 32-atom block's origin, accumulated in
// double; a pair the exceptions replace is skipped by a mask over the 128 atoms after the lower one (the exceptions of
// a protein's atoms in residue order lie within ~35 of each other; one further - a disulfide's - is taken out again
// by rxPairs in double, leaving the float pair's rounding; those within its C-S-S-C are skipped).
// The exceptions, bonded terms, restraints and the minimizer's constraint springs: one kernel, a thread a
// term, in double (rxTerms), on a branch of the evaluation's graph beside the pairs.
#pragma once
#include "relax.h"
#include <cuda_runtime.h>
#include <cstring>

namespace omm_relax {

#define RCK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) fail(std::string("CUDA: ") + cudaGetErrorString(e_) + " at " #x); } while (0)

constexpr int EXW = 128;   // the exclusion mask's window: bit d - 1 for the pair (i, i + d), d = 1..128

// Every pair once over tiles of 32 x 32 atoms (blocks I <= J of 32 consecutive atoms; a diagonal tile its pairs j > i),
// a warp a tile, four tiles a block: thread l holds atom I*32+l and walks the J block's 32 (held in shared memory) in a
// rotated order, so each step every lane touches a different j and the j's forces accumulate in shared memory without
// atomics. In float: each atom's position relative to its block's first (rxPrep), the pair's difference that plus the
// two origins' difference in double - as exact as the double difference rounded to float - and the tile's forces
// summed in float, its energy in double, both added to the totals in double. P says what a pair is: P::I / P::J an
// atom's parameters, P::pair(i-params, j-params, i, j, r2, &e, &g) whether it counts, its energy and g (the force on i
// is g (x_i - x_j)).
// (and each block's box: its centre and half extent relative to its origin, for a pair term with a cutoff to skip a
// tile whose boxes are further apart)
__global__ void rxPrep(int n, const double* __restrict__ x, float4* xf, double* org, float4* box) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x, o = i & ~31;
    float v[3] = {0, 0, 0}; const bool live = i < n;
    if (live) { for (int m = 0; m < 3; m++) v[m] = (float)(x[3 * i + m] - x[3 * o + m]); xf[i] = make_float4(v[0], v[1], v[2], 0.f); }
    if (live && i == o) for (int m = 0; m < 3; m++) org[3 * (i >> 5) + m] = x[3 * i + m];
    float lo[3], hi[3]; for (int m = 0; m < 3; m++) lo[m] = hi[m] = live ? v[m] : 0.f;   // (atom o itself is 0: always in)
    for (int k = 16; k; k >>= 1) for (int m = 0; m < 3; m++) { lo[m] = fminf(lo[m], __shfl_xor_sync(0xffffffffu, lo[m], k)); hi[m] = fmaxf(hi[m], __shfl_xor_sync(0xffffffffu, hi[m], k)); }
    if (live && i == o) box[i >> 5] = make_float4(0.5f * (lo[0] + hi[0]), 0.5f * (lo[1] + hi[1]), 0.5f * (lo[2] + hi[2]),
                                                  0.5f * sqrtf((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])));
}
template <class P, bool NEAR, bool FULL>   // (FULL: every i and j real, no exclusion near - no test a pair)
__device__ __forceinline__ void rxTileLoop(const P& p, const typename P::I& pi, const float4& xi, const float4 (&sx)[32], const typename P::J (&sj)[32], int i, int jb, int n, bool diag,
                                           float ox, float oy, float oz, int l, float& fx, float& fy, float& fz, float& ax, float& ay, float& az, double& e) {
    const bool live = i < n; float et = 0;   // (the tile's energy summed in float, added in double)
    const float4 xo = make_float4(xi.x + ox, xi.y + oy, xi.z + oz, 0.f);   // (i relative to the J block's origin: exact enough - a large offset is a far pair)
    #pragma unroll 4
    for (int s = 0; s < 32; s++) {
        const int k = (l + s) & 31, j = jb + k;
        if (FULL || (live && j < n && (!diag || j > i))) {
            const float4 xj = sx[k];
            const float dx = xo.x - xj.x, dy = xo.y - xj.y, dz = xo.z - xj.z;
            float ee, g;
            if (p.template pair<NEAR>(pi, sj[k], i, j, dx * dx + dy * dy + dz * dz, ee, g)) {
                et += ee; fx = fmaf(g, dx, fx); fy = fmaf(g, dy, fy); fz = fmaf(g, dz, fz); ax = fmaf(-g, dx, ax); ay = fmaf(-g, dy, ay); az = fmaf(-g, dz, az);
            }
        }
        // (the accumulator for j = jb + k passes to the lane that takes that j next step)
        ax = __shfl_sync(0xffffffffu, ax, (l + 1) & 31); ay = __shfl_sync(0xffffffffu, ay, (l + 1) & 31); az = __shfl_sync(0xffffffffu, az, (l + 1) & 31);
    }
    e += et;
}
template <class P>
__global__ void __launch_bounds__(128) rxTiles(int n, int nt, const int4* __restrict__ tiles, const float4* __restrict__ xf, const double* __restrict__ org, const float4* __restrict__ box, P p, double* f, double* energy) {
    __shared__ float4 sx[4][32]; __shared__ typename P::J sj[4][32];
    const int w = threadIdx.x >> 5, l = threadIdx.x & 31, t = blockIdx.x * 4 + w;
    if (t >= nt) return;   // (a whole warp: nothing below synchronizes more than a warp)
    const int4 T = tiles[t]; const int I = T.x, i = I * 32 + l;   // (a row of tiles: I against J = T.y .. T.y + T.z - 1)
    float4 xi = make_float4(0, 0, 0, 0); typename P::I pi{};
    if (i < n) { xi = xf[i]; pi = p.i(i); }
    float fx = 0, fy = 0, fz = 0; double e = 0;
    for (int Jt = T.y; Jt < T.y + T.z; Jt++) {
        if (P::cutoff2 > 0) {   // (the boxes' centres apart by more than the cutoff and both radii: no pair counts)
            const float4 a = box[I], b = box[Jt];
            const float cx = (float)(org[3 * I] - org[3 * Jt]) + a.x - b.x, cy = (float)(org[3 * I + 1] - org[3 * Jt + 1]) + a.y - b.y, cz = (float)(org[3 * I + 2] - org[3 * Jt + 2]) + a.z - b.z;
            const float reach = sqrtf(P::cutoff2) + a.w + b.w;
            if (cx * cx + cy * cy + cz * cz > reach * reach) continue;   // (the same in every lane)
        }
        const int jl = Jt * 32 + l;
        __syncwarp();
        if (jl < n) { sx[w][l] = xf[jl]; sj[w][l] = p.j(jl); }
        const float ox = (float)(org[3 * I] - org[3 * Jt]), oy = (float)(org[3 * I + 1] - org[3 * Jt + 1]), oz = (float)(org[3 * I + 2] - org[3 * Jt + 2]);
        __syncwarp();
        float ax = 0, ay = 0, az = 0;
        if ((Jt - I) * 32 <= EXW + 32) rxTileLoop<P, true, false>(p, pi, xi, sx[w], sj[w], i, Jt * 32, n, I == Jt, ox, oy, oz, l, fx, fy, fz, ax, ay, az, e);
        else if ((Jt + 1) * 32 <= n) rxTileLoop<P, false, true>(p, pi, xi, sx[w], sj[w], i, Jt * 32, n, false, ox, oy, oz, l, fx, fy, fz, ax, ay, az, e);   // (I < Jt: i real too)
        else rxTileLoop<P, false, false>(p, pi, xi, sx[w], sj[w], i, Jt * 32, n, false, ox, oy, oz, l, fx, fy, fz, ax, ay, az, e);
        if (jl < n) { atomicAdd(&f[3 * jl], (double)ax); atomicAdd(&f[3 * jl + 1], (double)ay); atomicAdd(&f[3 * jl + 2], (double)az); }
    }
    if (i < n) { atomicAdd(&f[3 * i], (double)fx); atomicAdd(&f[3 * i + 1], (double)fy); atomicAdd(&f[3 * i + 2], (double)fz); }
    for (int o = 16; o; o >>= 1) e += __shfl_xor_sync(0xffffffffu, e, o);
    if (l == 0 && e != 0) atomicAdd(energy, e);
}
// the tiles of n atoms in rows (I, the first J, how many): every I <= J, or those with a block flagged in need (a
// mobile atom's). A row's i forces are summed in registers and added once, so longer rows mean fewer atomics but
// fewer warps: one tile a row below ~3000 tiles, two to ~20000, three above (A100: 1170, 3758 and 7516 atoms best so)
inline std::vector<int4> tileList(int n, const std::vector<char>* need = nullptr) {
    const int nb = (n + 31) / 32; std::vector<char> nd(nb, need ? 0 : 1);
    if (need) for (int i = 0; i < n; i++) if ((*need)[i]) nd[i / 32] = 1;
    long long all = 0; for (int a = 0; a < nb; a++) for (int b = a; b < nb; b++) all += nd[a] || nd[b];
    const int ROW = 1 + (all >= 3000) + (all >= 20000);
    std::vector<int4> t;
    for (int a = 0; a < nb; a++) {
        int first = -1, cnt = 0;
        for (int b = a; b < nb; b++) {
            if (!(nd[a] || nd[b])) { if (cnt) t.push_back(make_int4(a, first, cnt, 0)); cnt = 0; continue; }
            if (!cnt) first = b; cnt++;
            if (cnt == ROW) { t.push_back(make_int4(a, first, cnt, 0)); cnt = 0; }
        }
        if (cnt) t.push_back(make_int4(a, first, cnt, 0));
    }
    return t;
}
// amber99sb's nonbonded pair, no cutoff: Coulomb and Lennard-Jones (Lorentz-Berthelot), but a pair an exception
// replaces within EXW in atom order (the mask of the lower atom; one further is taken out by rxPairs). Per atom: q
// (times sqrt(138.935456)), sigma / 2 and sqrt(4 epsilon)
struct AmberPair {
    static constexpr float cutoff2 = 0;
    const float4* qse; const ulonglong2* exm;
    struct I { float4 p; ulonglong2 m; }; using J = float4;
    __device__ I i(int a) const { return {qse[a], exm[a]}; }
    __device__ J j(int a) const { return qse[a]; }
    template <bool NEAR> __device__ bool pair(const I& a, const J& b, int i, int j, float r2, float& e, float& g) const {
        const int d = j - i;
        if (a.p.w != 0 && a.p.w == b.w) return false;   // (within a disulfide's C-S-S-C: GpuSystem::setup)
        if (NEAR && d <= EXW) { const unsigned long long w = d <= 64 ? a.m.x : a.m.y; if ((w >> ((d - 1) & 63)) & 1ull) return false; }
        float ir; asm("rsqrt.approx.ftz.f32 %0, %1;" : "=f"(ir) : "f"(r2));   // (r2 is never denormal: no fix-up)
        const float ir2 = ir * ir, sg = a.p.y + b.y, ep4 = a.p.z * b.z, s2 = sg * sg * ir2, s6 = s2 * s2 * s2;
        const float qq = a.p.x * b.x * ir;
        e = fmaf(ep4, fmaf(s6, s6, -s6), qq); g = fmaf(6.f * ep4, s6 * fmaf(2.f, s6, -1.f), qq) * ir2;
        return true;
    }
};

// a pair in double: sign +1 adds it, -1 takes it out (an excluded pair the mask did not cover)
__device__ __forceinline__ void rxPair(const double* x, int i, int j, double qq, double sg, double ep, double sign, double* f, double& e) {
    double d[3]; for (int m = 0; m < 3; m++) d[m] = x[3 * i + m] - x[3 * j + m];
    const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2], ir2 = 1 / r2, ir = sqrt(ir2), s6 = pow(sg * sg * ir2, 3);
    e += sign * (138.935456 * qq * ir + 4 * ep * (s6 * s6 - s6));
    const double g = sign * (138.935456 * qq * ir + 24 * ep * (2 * s6 * s6 - s6)) * ir2;
    for (int m = 0; m < 3; m++) { atomicAdd(&f[3 * i + m], g * d[m]); atomicAdd(&f[3 * j + m], -g * d[m]); }
}

struct DPair { int i, j; double qq, sig, eps, sign; };
__device__ __forceinline__ double termPair(int k, const DPair* p, const double* x, double* f) {
    double e = 0;
    rxPair(x, p[k].i, p[k].j, p[k].qq, p[k].sig, p[k].eps, p[k].sign, f, e);
    return e;
}
__device__ __forceinline__ double termBond(int k, const Bond* b, const double* x, double* f) {
    double e = 0;
    {
        const Bond B = b[k]; double d[3]; for (int m = 0; m < 3; m++) d[m] = x[3 * B.i + m] - x[3 * B.j + m];
        const double r = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), dr = r - B.r0; e = 0.5 * B.k * dr * dr;
        const double g = B.k * dr / r; for (int m = 0; m < 3; m++) { atomicAdd(&f[3 * B.i + m], -g * d[m]); atomicAdd(&f[3 * B.j + m], g * d[m]); }
    }
    return e;
}
__device__ __forceinline__ double termAngle(int k, const Angle* a, const double* x, double* f) {
    double e = 0;
    {
        const Angle A = a[k]; double u[3], v[3]; for (int m = 0; m < 3; m++) { u[m] = x[3 * A.i + m] - x[3 * A.j + m]; v[m] = x[3 * A.l + m] - x[3 * A.j + m]; }
        const double ru = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]), rv = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        double c = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (ru * rv); c = fmax(-1.0, fmin(1.0, c));
        const double dth = acos(c) - A.th0, s = fmax(1e-12, sqrt(1 - c * c)), g = -A.k * dth / s; e = 0.5 * A.k * dth * dth;
        for (int m = 0; m < 3; m++) {
            const double dci = (v[m] / (ru * rv) - c * u[m] / (ru * ru)), dcl = (u[m] / (ru * rv) - c * v[m] / (rv * rv));
            atomicAdd(&f[3 * A.i + m], -g * dci); atomicAdd(&f[3 * A.l + m], -g * dcl); atomicAdd(&f[3 * A.j + m], g * (dci + dcl));
        }
    }
    return e;
}
__device__ __forceinline__ double termTorsion(int k, const Torsion* t, const double* x, double* f) {
    double e = 0;
    {
        const Torsion T = t[k];
        double rij[3], rkj[3], rkl[3]; for (int q = 0; q < 3; q++) { rij[q] = x[3 * T.i + q] - x[3 * T.j + q]; rkj[q] = x[3 * T.l + q] - x[3 * T.j + q]; rkl[q] = x[3 * T.l + q] - x[3 * T.m + q]; }
        const double mv[3] = {rij[1] * rkj[2] - rij[2] * rkj[1], rij[2] * rkj[0] - rij[0] * rkj[2], rij[0] * rkj[1] - rij[1] * rkj[0]};
        const double nv[3] = {rkj[1] * rkl[2] - rkj[2] * rkl[1], rkj[2] * rkl[0] - rkj[0] * rkl[2], rkj[0] * rkl[1] - rkj[1] * rkl[0]};
        const double m2 = mv[0] * mv[0] + mv[1] * mv[1] + mv[2] * mv[2], n2 = nv[0] * nv[0] + nv[1] * nv[1] + nv[2] * nv[2];
        const double rkjn = sqrt(rkj[0] * rkj[0] + rkj[1] * rkj[1] + rkj[2] * rkj[2]);
        double c = (mv[0] * nv[0] + mv[1] * nv[1] + mv[2] * nv[2]) / sqrt(m2 * n2); c = fmax(-1.0, fmin(1.0, c));
        const double phi = ((rij[0] * nv[0] + rij[1] * nv[1] + rij[2] * nv[2]) < 0 ? -1.0 : 1.0) * acos(c);
        e = T.k * (1 + cos(T.per * phi - T.phase)); const double dV = -T.k * T.per * sin(T.per * phi - T.phase);
        const double p_ = (rij[0] * rkj[0] + rij[1] * rkj[1] + rij[2] * rkj[2]) / (rkjn * rkjn), q_ = (rkl[0] * rkj[0] + rkl[1] * rkj[1] + rkl[2] * rkj[2]) / (rkjn * rkjn);
        for (int q = 0; q < 3; q++) {
            const double fi = -dV * rkjn / m2 * mv[q], fl = dV * rkjn / n2 * nv[q];
            atomicAdd(&f[3 * T.i + q], fi); atomicAdd(&f[3 * T.m + q], fl);
            atomicAdd(&f[3 * T.j + q], -fi + p_ * fi - q_ * fl); atomicAdd(&f[3 * T.l + q], -fl - p_ * fi + q_ * fl);
        }
    }
    return e;
}
// harmonic springs to fixed points (the restraints: 0.5 k |x - x0|^2) and between atoms (the minimizer's constraints:
// 0.5 k (r - d)^2), each k given per term so one kernel serves both
struct DSpring { int i, j; double d, k; double x0[3]; };   // j < 0: to the point x0
__device__ __forceinline__ double termSpring(int k, const DSpring* s, const double* x, double* f) {
    double e = 0;
    {
        const DSpring S = s[k];
        if (S.j < 0) { double d[3]; for (int m = 0; m < 3; m++) d[m] = x[3 * S.i + m] - S.x0[m]; e = 0.5 * S.k * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]); for (int m = 0; m < 3; m++) atomicAdd(&f[3 * S.i + m], -S.k * d[m]); }
        else {
            double d[3]; for (int m = 0; m < 3; m++) d[m] = x[3 * S.j + m] - x[3 * S.i + m];
            const double r = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), dr = r - S.d; e = 0.5 * S.k * dr * dr;
            for (int m = 0; m < 3; m++) { atomicAdd(&f[3 * S.i + m], S.k * dr * d[m] / r); atomicAdd(&f[3 * S.j + m], -S.k * dr * d[m] / r); }
        }
    }
    return e;
}

// every bonded term, a thread a term: the exceptions out of the mask's reach (pairs), bonds, angles, torsions, the
// restraints and the constraint springs (k 0 when off: nothing), in one kernel
struct Terms { const DPair* p; const Bond* b; const Angle* a; const Torsion* t; const DSpring* s; const DSpring* c; int np, nb, na, nt, ns, nc; int total() const { return np + nb + na + nt + ns + nc; } };
__global__ void rxTerms(Terms T, const double* x, double* f, double* energy) {
    int k = blockIdx.x * blockDim.x + threadIdx.x; double e = 0;
    if (k < T.np) e = termPair(k, T.p, x, f); else { k -= T.np;
    if (k < T.nb) e = termBond(k, T.b, x, f); else { k -= T.nb;
    if (k < T.na) e = termAngle(k, T.a, x, f); else { k -= T.na;
    if (k < T.nt) e = termTorsion(k, T.t, x, f); else { k -= T.nt;
    if (k < T.ns) e = termSpring(k, T.s, x, f); else { k -= T.ns;
    if (k < T.nc) e = termSpring(k, T.c, x, f); } } } } }
    for (int o = 16; o; o >>= 1) e += __shfl_xor_sync(0xffffffffu, e, o);
    if ((threadIdx.x & 31) == 0 && e != 0) atomicAdd(energy, e);
}

// What a GPU evaluation shares: positions in, forces and energy out, through pinned buffers, the kernels between them
// captured once as a graph
struct GpuEval {
    int n = 0; double *x = nullptr, *f = nullptr, *energy = nullptr, *hx = nullptr, *hf = nullptr, *org = nullptr; float4 *xf = nullptr, *box = nullptr; cudaStream_t st = nullptr;
    cudaGraphExec_t graph = nullptr; std::vector<void*> owned;
    Terms terms{}; cudaStream_t st2 = nullptr; cudaEvent_t fork = nullptr, join = nullptr;
    GpuEval() = default; GpuEval(const GpuEval&) = delete; GpuEval& operator=(const GpuEval&) = delete;
    virtual ~GpuEval() {   // (a resident server relaxes job after job: nothing kept)
        if (graph) cudaGraphExecDestroy(graph);
        for (void* p : owned) cudaFree(p);
        if (hx) cudaFreeHost(hx);
        if (fork) cudaEventDestroy(fork);
        if (join) cudaEventDestroy(join);
        if (st2) cudaStreamDestroy(st2);
        if (st) cudaStreamDestroy(st);
    }
    template <typename T> T* alloc(size_t k) { T* d; RCK(cudaMalloc(&d, std::max<size_t>(1, k) * sizeof(T))); owned.push_back(d); return d; }
    // a copy in st's order, finished on return (cf-af2 builds with a per-thread default stream, which a plain cudaMemcpy
    // would not order against st)
    void copy(void* dst, const void* src, size_t bytes, cudaMemcpyKind kind) { RCK(cudaMemcpyAsync(dst, src, bytes, kind, st)); RCK(cudaStreamSynchronize(st)); }
    template <typename T> T* up(const std::vector<T>& v) { T* d = alloc<T>(v.size()); if (!v.empty()) copy(d, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice); return d; }
    void init(int atoms) {
        n = atoms; RCK(cudaStreamCreateWithFlags(&st, cudaStreamNonBlocking)); RCK(cudaStreamCreateWithFlags(&st2, cudaStreamNonBlocking));   // (no tie to the legacy default stream: another thread's work there cannot touch a capture)
        RCK(cudaEventCreateWithFlags(&fork, cudaEventDisableTiming)); RCK(cudaEventCreateWithFlags(&join, cudaEventDisableTiming));
        x = alloc<double>(3 * n); f = alloc<double>(3 * n); energy = alloc<double>(1); xf = alloc<float4>(n); org = alloc<double>(3 * ((n + 31) / 32)); box = alloc<float4>((n + 31) / 32);
        RCK(cudaMallocHost(&hx, (6 * n + 1) * 8)); hf = hx + 3 * n;
    }
    virtual void launchPairs() = 0;   // (the pair kernel on st, after rxPrep)
    // the energy and forces at x into energy and f, on st: the bonded terms on a branch beside the pairs (zero: f and
    // energy zeroed first - else already)
    void launchEval(bool zero = true) {
        if (zero) { RCK(cudaMemsetAsync(f, 0, 3 * n * 8, st)); RCK(cudaMemsetAsync(energy, 0, 8, st)); }
        RCK(cudaEventRecord(fork, st)); RCK(cudaStreamWaitEvent(st2, fork, 0));
        if (terms.total()) rxTerms<<<(terms.total() + 127) / 128, 128, 0, st2>>>(terms, x, f, energy);
        RCK(cudaEventRecord(join, st2));
        rxPrep<<<(n + 127) / 128, 128, 0, st>>>(n, x, xf, org, box); launchPairs();
        RCK(cudaStreamWaitEvent(st, join, 0));
    }
    // energy at in (host, 3n, nm); forces into force (host, 3n, kJ/mol/nm)
    double evaluate(const double* in, double* force) {
        if (!graph) {
            cudaGraph_t g; RCK(cudaStreamBeginCapture(st, cudaStreamCaptureModeThreadLocal));
            RCK(cudaMemcpyAsync(x, hx, 3 * n * 8, cudaMemcpyHostToDevice, st));
            launchEval();
            RCK(cudaMemcpyAsync(hf, f, 3 * n * 8, cudaMemcpyDeviceToHost, st)); RCK(cudaMemcpyAsync(hf + 3 * n, energy, 8, cudaMemcpyDeviceToHost, st));
            RCK(cudaStreamEndCapture(st, &g)); RCK(cudaGraphInstantiate(&graph, g, 0)); RCK(cudaGraphDestroy(g));
        }
        std::memcpy(hx, in, 3 * n * 8);
        RCK(cudaGraphLaunch(graph, st)); RCK(cudaStreamSynchronize(st)); RCK(cudaGetLastError());
        std::memcpy(force, hf, 3 * n * 8);
        return hf[3 * n];
    }
};

// A System on the device: energy and forces at any positions, the restraints (k to x0 on the restrained atoms) and
// the constraint springs (k, set per call) included
struct GpuSystem : GpuEval {
    AmberPair amber{}; int4* tiles = nullptr; Bond* bonds = nullptr; Angle* angles = nullptr; Torsion* tors = nullptr; DPair* pairs = nullptr; DSpring* springs = nullptr; DSpring* cons = nullptr;
    int ntl = 0, nb = 0, na = 0, nt = 0, np = 0, ns = 0, nc = 0;
    std::vector<DSpring> hcons;
    void setup(const System& S, const std::vector<char>& restrain, const std::vector<double>& x0, double kRestraint) {
        init(S.n);
        std::vector<float4> hqse(n); for (int i = 0; i < n; i++) hqse[i] = make_float4((float)(S.q[i] * std::sqrt(138.935456)), (float)(0.5 * S.sig[i]), (float)std::sqrt(4 * S.eps[i]), 0.f);
        std::vector<ulonglong2> hm(n, make_ulonglong2(0, 0)); std::vector<DPair> hp;
        // (the pairs among a disulfide's C-S-S-C, all exceptions, are skipped by a tag the four share: a prediction can put
        // them under 1 A apart, where the float pair's rounding, left when it is taken out in double, stops the line search)
        for (const Angle& a : S.angles) for (int end : {a.i, a.l})
            if (S.element[a.j] == "S" && S.element[end] == "S") hqse[a.i].w = hqse[a.j].w = hqse[a.l].w = 1.f + std::min(a.j, end);
        for (const Exception& e : S.exceptions) {
            const int lo = std::min(e.i, e.j), d = std::abs(e.i - e.j);
            if (d <= EXW) { if (d <= 64) hm[lo].x |= 1ull << (d - 1); else hm[lo].y |= 1ull << (d - 65); }
            else if (hqse[e.i].w == 0 || hqse[e.i].w != hqse[e.j].w) hp.push_back({e.i, e.j, S.q[e.i] * S.q[e.j], 0.5 * (S.sig[e.i] + S.sig[e.j]), std::sqrt(S.eps[e.i] * S.eps[e.j]), -1.0});   // (out of the all-pairs sum)
            if (e.qq != 0 || e.eps != 0) hp.push_back({e.i, e.j, e.qq, e.sig, e.eps, 1.0});
        }
        std::vector<DSpring> hsp; for (int i = 0; i < n; i++) if (restrain[i]) { DSpring s{i, -1, 0, kRestraint, {x0[3 * i], x0[3 * i + 1], x0[3 * i + 2]}}; hsp.push_back(s); }
        for (const Constraint& c : S.cons) hcons.push_back({c.i, c.j, c.d, 0, {0, 0, 0}});
        amber = {up(hqse), up(hm)};
        const std::vector<int4> tl = tileList(n); tiles = up(tl); ntl = tl.size();
        bonds = up(S.bonds); angles = up(S.angles); tors = up(S.torsions); pairs = up(hp); springs = up(hsp); cons = up(hcons);
        nb = S.bonds.size(); na = S.angles.size(); nt = S.torsions.size(); np = hp.size(); ns = hsp.size(); nc = hcons.size();
        terms = {pairs, bonds, angles, tors, springs, cons, np, nb, na, nt, ns, nc};
    }
    void setConstraintK(double k) { for (auto& c : hcons) c.k = k; if (nc) copy(cons, hcons.data(), nc * sizeof(DSpring), cudaMemcpyHostToDevice); }
    void launchPairs() override { rxTiles<<<(ntl + 3) / 4, 128, 0, st>>>(n, ntl, tiles, xf, org, box, amber, f, energy); }
};

// Modeller's hydrogen force field (cleanup.h) on the device: 100 / (r / 0.1)^4 between every pair with a mobile atom
// within 1 nm, the H-parent bonds (0.1 nm, k 1e5) and the X-O-H angles (1.894, k 460.24)
struct HydrogenPair {
    static constexpr float cutoff2 = 1.f;
    const char* mobile;
    struct I { char m; }; struct J { char m; };
    __device__ I i(int a) const { return {mobile[a]}; }
    __device__ J j(int a) const { return {mobile[a]}; }
    template <bool> __device__ bool pair(const I& a, const J& b, int, int, float r2, float& e, float& g) const {
        if (!(a.m | b.m) || r2 >= 1.f) return false;
        const float ir2 = 1.f / r2; e = 0.01f * ir2 * ir2; g = 4.f * e * ir2; return true;
    }
};
struct GpuHydrogens : GpuEval {
    HydrogenPair hyd{}; int4* tiles = nullptr; int ntl = 0;
    void setup(const std::vector<char>& mobile, const std::vector<Bond>& b, const std::vector<Angle>& a) {
        init(mobile.size());
        hyd = {up(mobile)}; const std::vector<int4> tl = tileList(n, &mobile); tiles = up(tl); ntl = tl.size();
        terms = {nullptr, up(b), up(a), nullptr, nullptr, nullptr, 0, (int)b.size(), (int)a.size(), 0, 0, 0};
    }
    void launchPairs() override { if (ntl) rxTiles<<<(ntl + 3) / 4, 128, 0, st>>>(n, ntl, tiles, xf, org, box, hyd, f, energy); }
};

}  // namespace omm_relax
