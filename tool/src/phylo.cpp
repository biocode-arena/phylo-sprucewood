// Sprucewood: maximum-likelihood phylogenetic tree inference.
// Original implementation (no code from other phylogenetics packages).
//   start tree : neighbor joining on corrected p-distances
//   model      : GTR (DNA, ML-estimated rates, empirical freqs) or LG (protein)
//   rates      : per-site rate categories (CAT approximation of Gamma), ML assigned
//   search     : parallel lazy SPR scan on a frozen tree + sequential verified application,
//                Newton-Raphson branch length optimisation
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <omp.h>
#include <unistd.h>
#if defined(__SSE2__)
#include <xmmintrin.h>
#include <pmmintrin.h>
#endif
#include "lg.h"

#ifdef USE_FLOAT
typedef float Real;
#define SCALE_EXP 30
#else
typedef double Real;
#define SCALE_EXP 256
#endif

typedef Real VR __attribute__((vector_size(4 * sizeof(Real))));
typedef Real VRu __attribute__((vector_size(4 * sizeof(Real)), aligned(1), may_alias));
typedef double VD __attribute__((vector_size(32)));
typedef double VDu __attribute__((vector_size(32), aligned(1), may_alias));
static inline VR ld(const Real* p) { return *(const VRu*)p; }
static inline void stv(Real* p, VR v) { *(VRu*)p = v; }
static inline VR bc(Real x) { return (VR){x, x, x, x}; }
static inline VD ldD(const double* p) { return *(const VDu*)p; }
static inline void stD(double* p, VD v) { *(VDu*)p = v; }
static inline VD bcD(double x) { return (VD){x, x, x, x}; }
static inline VD toD(VR v) { return __builtin_convertvector(v, VD); }
static inline double hsum(VD a) { return (a[0] + a[1]) + (a[2] + a[3]); }

// ---------------------------------------------------------------- globals
static int N = 0, S = 4, L = 0, NCODE = 15, K = 1, NN = 0, NT = 1;
static const int GMAX = 24;                 // max number of rate categories
static std::vector<std::string> names;
static std::vector<uint8_t> tipc;           // N*L pattern codes
static std::vector<double> wt;              // pattern weights
static std::vector<uint8_t> cat;            // rate category of each pattern
static std::vector<double> catRate;         // rate of each category
static uint32_t codeMask[32];
static Real THRESH, FACTOR;
static double LNF;
static double freq[20], exch[20][20], evals[20], Ucol[20][20], Uinv[20][20];
static double UiTd[32 * 20];
static Real PiR[20];
static bool gParSites = false;
static bool gG4 = false;      // Gamma(4) mixture mode: 4 cells (rate classes) per site pattern
static int RC = 1;            // cells per site pattern
static bool gRatePrior = false;
static double gRateLo = 0.005, gRateHi = 16.0;
static bool verbose = false;
static double T0 = 0;
static const double TMIN = 1e-6, TMAX = 12.0;

static std::vector<int> nbv;
static std::vector<double> blv;
#define NB(v, k) nbv[(size_t)(v) * 3 + (k)]
#define BL(v, k) blv[(size_t)(v) * 3 + (k)]
static Real* clv = nullptr;
static int* sclv = nullptr;
static std::vector<char> valid;

static double now() { return omp_get_wtime(); }
static double availableMemory();
static double memoryNeed(double nPat, double realSize);
#define LOG(...)                                                \
    do {                                                        \
        if (verbose) {                                          \
            fprintf(stderr, "[%8.2fs] ", now() - T0);           \
            fprintf(stderr, __VA_ARGS__);                       \
            fputc('\n', stderr);                                \
        }                                                       \
    } while (0)

static inline int slotOf(int v, int w) {
    if (NB(v, 0) == w) return 0;
    if (NB(v, 1) == w) return 1;
    if (NB(v, 2) == w) return 2;
    return -1;
}
static inline size_t did(int v, int k) { return (size_t)(v - N) * 3 + k; }
static inline Real* CLVp(int v, int k) { return clv + did(v, k) * (size_t)L * S; }
static inline int* SCLp(int v, int k) { return sclv + did(v, k) * (size_t)L; }

struct Child {
    const uint8_t* codes;
    const Real* clv;
    const int* scl;
};
// subtree hanging off v through slot k (as seen from v)
static inline Child childOf(int v, int k) {
    int w = NB(v, k);
    Child c;
    if (w < N) { c.codes = &tipc[(size_t)w * L]; c.clv = nullptr; c.scl = nullptr; }
    else { int j = slotOf(w, v); c.codes = nullptr; c.clv = CLVp(w, j); c.scl = SCLp(w, j); }
    return c;
}
// node v itself looking away from slot k
static inline Child selfChild(int v, int k) {
    Child c;
    if (v < N) { c.codes = &tipc[(size_t)v * L]; c.clv = nullptr; c.scl = nullptr; }
    else { c.codes = nullptr; c.clv = CLVp(v, k); c.scl = SCLp(v, k); }
    return c;
}

// ---------------------------------------------------------------- model
static void jacobi(int n, double a[20][20], double d[20], double v[20][20]) {
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) v[i][j] = (i == j);
    for (int sweep = 0; sweep < 200; ++sweep) {
        double off = 0;
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) off += a[i][j] * a[i][j];
        if (off < 1e-26) break;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) {
                if (std::fabs(a[p][q]) < 1e-200) continue;
                double theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
                double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < n; ++k) {
                    double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {
                    double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {
                    double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq;
                }
            }
    }
    for (int i = 0; i < n; ++i) d[i] = a[i][i];
}

static void setupModel() {
    double fs = 0;
    for (int i = 0; i < S; ++i) fs += freq[i];
    for (int i = 0; i < S; ++i) freq[i] /= fs;
    double mu = 0;
    for (int i = 0; i < S; ++i)
        for (int j = 0; j < S; ++j)
            if (i != j) mu += freq[i] * exch[i][j] * freq[j];
    static double B[20][20], V[20][20];
    for (int i = 0; i < S; ++i) {
        double diag = 0;
        for (int j = 0; j < S; ++j)
            if (i != j) {
                B[i][j] = std::sqrt(freq[i] * freq[j]) * exch[i][j] / mu;
                diag += exch[i][j] * freq[j] / mu;
            }
        B[i][i] = -diag;
    }
    jacobi(S, B, evals, V);
    for (int k = 0; k < S; ++k) {
        if (evals[k] > 0) evals[k] = 0;
        for (int i = 0; i < S; ++i) {
            Ucol[k][i] = V[i][k] / std::sqrt(freq[i]);
            Uinv[k][i] = V[i][k] * std::sqrt(freq[i]);
        }
    }
    for (int c = 0; c < NCODE; ++c)
        for (int k = 0; k < S; ++k) {
            double s = 0;
            for (int j = 0; j < S; ++j)
                if (codeMask[c] >> j & 1) s += Uinv[k][j];
            UiTd[c * S + k] = s;
        }
    for (int i = 0; i < S; ++i) PiR[i] = (Real)freq[i];
}

// transition probability tables for all categories: PT[(c*NCODE+code)*S + i] = sum_{j in code} P_c[i][j]
static void buildPT(double t, Real* PT) {
    const int s = S;
    for (int c = 0; c < K; ++c) {
        double e[20];
        double rt = catRate[c] * t;
        for (int k = 0; k < s; ++k) e[k] = std::exp(evals[k] * rt);
        Real* base = PT + (size_t)c * NCODE * s;
        for (int j = 0; j < s; ++j) {
            double col[20];
            for (int i = 0; i < s; ++i) col[i] = 0;
            for (int k = 0; k < s; ++k) {
                double f = e[k] * Uinv[k][j];
                const double* u = Ucol[k];
                for (int i = 0; i < s; ++i) col[i] += f * u[i];
            }
            for (int i = 0; i < s; ++i) base[j * s + i] = (Real)(col[i] > 0 ? col[i] : 0);
        }
        for (int code = s; code < NCODE; ++code) {
            Real* d = base + code * s;
            for (int i = 0; i < s; ++i) d[i] = 0;
            for (int j = 0; j < s; ++j)
                if (codeMask[code] >> j & 1)
                    for (int i = 0; i < s; ++i) d[i] += base[j * s + i];
        }
    }
}

// ---------------------------------------------------------------- discrete gamma
static double gammP(double a, double x) {   // regularised lower incomplete gamma
    if (x <= 0) return 0;
    double gln = std::lgamma(a);
    if (x < a + 1) {
        double ap = a, sum = 1 / a, del = sum;
        for (int n = 0; n < 2000; ++n) {
            ap += 1; del *= x / ap; sum += del;
            if (std::fabs(del) < std::fabs(sum) * 1e-15) break;
        }
        return sum * std::exp(-x + a * std::log(x) - gln);
    }
    double b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (int i = 1; i < 2000; ++i) {
        double an = -i * (i - a);
        b += 2;
        d = an * d + b; if (std::fabs(d) < 1e-300) d = 1e-300;
        c = b + an / c; if (std::fabs(c) < 1e-300) c = 1e-300;
        d = 1 / d;
        double del = d * c;
        h *= del;
        if (std::fabs(del - 1) < 1e-15) break;
    }
    return 1 - std::exp(-x + a * std::log(x) - gln) * h;
}
static void setGammaRates(double alpha) {   // mean rates of the 4 equiprobable classes (Yang 1994)
    double xb[5];
    xb[0] = 0;
    for (int i = 1; i < 4; ++i) {
        double lo = 0, hi = alpha + 40 * std::sqrt(alpha) + 60;
        for (int it = 0; it < 200; ++it) {
            double mid = 0.5 * (lo + hi);
            if (gammP(alpha, mid) < i / 4.0) lo = mid; else hi = mid;
        }
        xb[i] = 0.5 * (lo + hi);
    }
    double r[4], tot = 0;
    for (int i = 0; i < 4; ++i) {
        double up = i == 3 ? 1.0 : gammP(alpha + 1, xb[i + 1]);
        double dn = i == 0 ? 0.0 : gammP(alpha + 1, xb[i]);
        r[i] = std::max(1e-6, 4 * (up - dn));
        tot += r[i];
    }
    catRate.resize(4);
    for (int i = 0; i < 4; ++i) catRate[i] = r[i] * 4 / tot;
}

// ---------------------------------------------------------------- workspace
struct WS {
    std::vector<Real> tmp, W, topX, t1, ptA, ptB, ptC, ptD;
    std::vector<int> tmpScl, Wscl, topXscl, t1scl;
    std::vector<double> stb, e0, e1, e2;
    std::vector<int> act;        // active (non-gap) sites of the pruned subtree
    std::vector<int> cscl;       // per-cell scaler sums of the current sumtable (G4 mode)
    const int* idx = nullptr;    // optional site subset used by the kernels
    int nIdx = 0;
    int depth = 0;
    void init(int maxDepth, int ntop) {
        size_t ls = (size_t)L * S;
        depth = maxDepth;
        tmp.assign(ls * (maxDepth + 2), 0); tmpScl.assign((size_t)L * (maxDepth + 2), 0);
        W.assign(ls, 0); Wscl.assign(L, 0);
        topX.assign(ls * ntop, 0); topXscl.assign((size_t)L * ntop, 0);
        t1.assign(ls, 0); t1scl.assign(L, 0);
        stb.assign(ls, 0);
        cscl.assign(L, 0);
        size_t ps = (size_t)GMAX * NCODE * S;
        ptA.assign(ps, 0); ptB.assign(ps, 0); ptC.assign(ps, 0); ptD.assign(ps, 0);
        e0.assign(GMAX * 20, 0); e1.assign(GMAX * 20, 0); e2.assign(GMAX * 20, 0);
    }
};
static WS gws;

struct Move {
    double gain;
    int p, ks, s, c, far;
    double tx, ty, tz;
};

static double gDeadline = 1e30;

// ---------------------------------------------------------------- engine
template <int S_> struct Eng {
    enum { SS = S_, NV = S_ / 4 };

    static inline void matvec(const Real* P, const Real* x, VR* y) {
        VR acc[NV];
        VR x0 = bc(x[0]);
        for (int v = 0; v < NV; ++v) acc[v] = ld(P + 4 * v) * x0;
        for (int j = 1; j < SS; ++j) {
            VR xj = bc(x[j]);
            const Real* pj = P + j * SS;
            for (int v = 0; v < NV; ++v) acc[v] += ld(pj + 4 * v) * xj;
        }
        for (int v = 0; v < NV; ++v) y[v] = acc[v];
    }
    static inline void matvecD(const double* P, const Real* x, VD* y) {
        VD acc[NV];
        VD x0 = bcD((double)x[0]);
        for (int v = 0; v < NV; ++v) acc[v] = ldD(P + 4 * v) * x0;
        for (int j = 1; j < SS; ++j) {
            VD xj = bcD((double)x[j]);
            const double* pj = P + j * SS;
            for (int v = 0; v < NV; ++v) acc[v] += ldD(pj + 4 * v) * xj;
        }
        for (int v = 0; v < NV; ++v) y[v] = acc[v];
    }
    static inline void getv(const Child& c, const Real* pcat, int s, VR* y, int& sc) {
        if (c.codes) {
            const Real* q = pcat + (size_t)c.codes[s] * SS;
            for (int v = 0; v < NV; ++v) y[v] = ld(q + 4 * v);
        } else {
            matvec(pcat, c.clv + (size_t)s * SS, y);
            sc += c.scl[s];
        }
    }

    // ---- newview
    static void newviewRange(int lo, int hi, const Child& A, const Real* PA, const Child& B, const Real* PB,
                             Real* dst, int* dscl, const int* idx = nullptr) {
        const size_t cs = (size_t)NCODE * SS;
        const Real th = THRESH, fa = FACTOR;
        for (int ii = lo; ii < hi; ++ii) {
            const int s = idx ? idx[ii] : ii;
            const Real* pa = PA + cat[s] * cs;
            const Real* pb = PB + cat[s] * cs;
            VR ya[NV], yb[NV];
            int sc = 0;
            getv(A, pa, s, ya, sc);
            getv(B, pb, s, yb, sc);
            VR m = ya[0] * yb[0];
            ya[0] = m;
            for (int v = 1; v < NV; ++v) {
                ya[v] = ya[v] * yb[v];
                m = (ya[v] > m) ? ya[v] : m;
            }
            Real mx = std::max(std::max(m[0], m[1]), std::max(m[2], m[3]));
            if (mx < th) {
                int guard = 0;
                while (mx < th && mx > 0 && guard < 40) {
                    VR f = bc(fa);
                    for (int v = 0; v < NV; ++v) ya[v] = ya[v] * f;
                    mx *= fa; ++sc; ++guard;
                }
            }
            Real* d = dst + (size_t)s * SS;
            for (int v = 0; v < NV; ++v) stv(d + 4 * v, ya[v]);
            dscl[s] = sc;
        }
    }
    static void newview(const Child& A, const Real* PA, const Child& B, const Real* PB, Real* dst, int* dscl) {
        if (gParSites && !omp_in_parallel()) {
#pragma omp parallel
            {
                int nt = omp_get_num_threads(), id = omp_get_thread_num();
                int lo = (int)((long long)(L / RC) * id / nt) * RC, hi = (int)((long long)(L / RC) * (id + 1) / nt) * RC;
                newviewRange(lo, hi, A, PA, B, PB, dst, dscl);
            }
        } else newviewRange(0, L, A, PA, B, PB, dst, dscl);
    }

    // ---- pendant vector W = pi * (P(tz) Z)
    static void pendant(const Child& Z, const Real* PZ, Real* W, int* Wscl, std::vector<int>& act) {
        const size_t cs = (size_t)NCODE * SS;
        VR pi[NV];
        for (int v = 0; v < NV; ++v) pi[v] = ld(PiR + 4 * v);
        act.clear();
        bool grpAct = false;
        const VR one = bc((Real)1), eps = bc((Real)1e-6);
        for (int s = 0; s < L; ++s) {
            VR y[NV];
            int sc = 0;
            getv(Z, PZ + cat[s] * cs, s, y, sc);
            bool gap = (sc == 0);
            if (gap)
                for (int v = 0; v < NV; ++v) {
                    VR d = y[v] - one;
                    d = (d < 0) ? -d : d;
                    for (int q = 0; q < 4; ++q) if (d[q] > eps[q]) gap = false;
                }
            if (RC == 1) { if (!gap) act.push_back(s); }
            else {
                if ((s & 3) == 0) grpAct = false;
                if (!gap) grpAct = true;
                if ((s & 3) == 3 && grpAct) { act.push_back(s - 3); act.push_back(s - 2); act.push_back(s - 1); act.push_back(s); }
            }
            Real* d = W + (size_t)s * SS;
            for (int v = 0; v < NV; ++v) stv(d + 4 * v, y[v] * pi[v]);
            Wscl[s] = sc;
        }
    }

    // ---- lazy insertion score: sum_s w_s log sum_i W[i] (Ph X)[i] (Ph Y)[i]
    static double evalInsert(const Real* W, const int* Wscl, const Child& X, const Real* PX, const Child& Y,
                             const Real* PY, const int* idx, int n) {
        const size_t cs = (size_t)NCODE * SS;
        double sum = 0, prod = 1, scs = 0;
        for (int ii = 0; ii < n; ++ii) {
            const int s = idx ? idx[ii] : ii;
            VR ya[NV], yb[NV];
            int sc = Wscl[s];
            getv(X, PX + cat[s] * cs, s, ya, sc);
            getv(Y, PY + cat[s] * cs, s, yb, sc);
            const Real* w = W + (size_t)s * SS;
            VD acc = toD(ld(w)) * toD(ya[0]) * toD(yb[0]);
            for (int v = 1; v < NV; ++v) acc += toD(ld(w + 4 * v)) * toD(ya[v]) * toD(yb[v]);
            double Ls = hsum(acc);
            double ww = wt[s];
            scs += ww * sc;
            if (ww == 1.0 && Ls > 1e-60) {
                prod *= Ls;
                if (prod < 1e-200) { sum += std::log(prod); prod = 1; }
            } else sum += ww * std::log(Ls > 1e-300 ? Ls : 1e-300);
        }
        sum += std::log(prod);
        return sum - scs * LNF;
    }

    static double evalInsertG(const Real* W, const int* Wscl, const Child& X, const Real* PX, const Child& Y,
                              const Real* PY, const int* idx, int n) {
        const size_t cs = (size_t)NCODE * SS;
        double sum = 0, prod = 1, scs = 0;
        for (int ii = 0; ii < n; ii += 4) {
            double Lc[4];
            int scv[4], m = 1 << 30;
            for (int r = 0; r < 4; ++r) {
                const int s = idx ? idx[ii + r] : ii + r;
                VR ya[NV], yb[NV];
                int sc = Wscl[s];
                getv(X, PX + cat[s] * cs, s, ya, sc);
                getv(Y, PY + cat[s] * cs, s, yb, sc);
                const Real* w = W + (size_t)s * SS;
                VD acc = toD(ld(w)) * toD(ya[0]) * toD(yb[0]);
                for (int v = 1; v < NV; ++v) acc += toD(ld(w + 4 * v)) * toD(ya[v]) * toD(yb[v]);
                Lc[r] = hsum(acc); scv[r] = sc;
                if (sc < m) m = sc;
            }
            double Ls = 0;
            for (int r = 0; r < 4; ++r) Ls += scv[r] == m ? Lc[r] : Lc[r] * std::ldexp(1.0, -SCALE_EXP * std::min(8, scv[r] - m));
            Ls *= 0.25;
            double ww = wt[idx ? idx[ii] : ii];
            scs += ww * m;
            if (ww == 1.0 && Ls > 1e-60) {
                prod *= Ls;
                if (prod < 1e-200) { sum += std::log(prod); prod = 1; }
            } else sum += ww * std::log(Ls > 1e-300 ? Ls : 1e-300);
        }
        sum += std::log(prod);
        return sum - scs * LNF;
    }
    static inline double evalIns(const Real* W, const int* Wscl, const Child& X, const Real* PX, const Child& Y,
                                 const Real* PY, const int* idx, int n) {
        return gG4 ? evalInsertG(W, Wscl, X, PX, Y, PY, idx, n) : evalInsert(W, Wscl, X, PX, Y, PY, idx, n);
    }

    // ---- sumtable in eigen space; returns weighted scaler sum
    static double sumtableRange(int lo, int hi, const Child& A, const Child& B, double* stb, const int* idx = nullptr,
                                int* cscl = nullptr) {
        double scs = 0;
        for (int ii = lo; ii < hi; ++ii) {
            const int s = idx ? idx[ii] : ii;
            VD a[NV], b[NV];
            int sc = 0;
            if (A.codes) { const double* q = UiTd + (size_t)A.codes[s] * SS; for (int v = 0; v < NV; ++v) a[v] = ldD(q + 4 * v); }
            else { matvecD(UiTd, A.clv + (size_t)s * SS, a); sc += A.scl[s]; }
            if (B.codes) { const double* q = UiTd + (size_t)B.codes[s] * SS; for (int v = 0; v < NV; ++v) b[v] = ldD(q + 4 * v); }
            else { matvecD(UiTd, B.clv + (size_t)s * SS, b); sc += B.scl[s]; }
            double* d = stb + (size_t)s * SS;
            for (int v = 0; v < NV; ++v) stD(d + 4 * v, a[v] * b[v]);
            if (cscl) cscl[s] = sc; else scs += wt[s] * sc;
        }
        return scs;
    }
    static double sumtable(const Child& A, const Child& B, WS& ws) {
        double* stb = ws.stb.data();
        int* cscl = gG4 ? ws.cscl.data() : nullptr;
        if (gParSites && !omp_in_parallel()) {
            double tot = 0;
#pragma omp parallel reduction(+ : tot)
            {
                int nt = omp_get_num_threads(), id = omp_get_thread_num();
                int lo = (int)((long long)(L / RC) * id / nt) * RC, hi = (int)((long long)(L / RC) * (id + 1) / nt) * RC;
                tot += sumtableRange(lo, hi, A, B, stb, nullptr, cscl);
            }
            return tot;
        }
        return sumtableRange(0, L, A, B, stb, nullptr, cscl);
    }

    static void nrEvalRange(int lo, int hi, const double* stb, const double* e0, const double* e1, const double* e2,
                            bool wantL, double& lnL, double& d1, double& d2, const int* idx = nullptr) {
        double sl = 0, s1 = 0, s2 = 0, prod = 1;
        for (int ii = lo; ii < hi; ++ii) {
            const int s = idx ? idx[ii] : ii;
            const double* t = stb + (size_t)s * SS;
            const int c = cat[s];
            const double *q0 = e0 + c * SS, *q1 = e1 + c * SS, *q2 = e2 + c * SS;
            VD x = ldD(t);
            VD a0 = x * ldD(q0), a1 = x * ldD(q1), a2 = x * ldD(q2);
            for (int v = 1; v < NV; ++v) {
                x = ldD(t + 4 * v);
                a0 += x * ldD(q0 + 4 * v); a1 += x * ldD(q1 + 4 * v); a2 += x * ldD(q2 + 4 * v);
            }
            double L0 = hsum(a0), L1 = hsum(a1), L2 = hsum(a2);
            if (L0 < 1e-300) L0 = 1e-300;
            double inv = 1.0 / L0;
            double r1 = L1 * inv, r2 = L2 * inv;
            double w = wt[s];
            s1 += w * r1;
            s2 += w * (r2 - r1 * r1);
            if (wantL) {
                if (w == 1.0 && L0 > 1e-60) {
                    prod *= L0;
                    if (prod < 1e-200) { sl += std::log(prod); prod = 1; }
                } else sl += w * std::log(L0);
            }
        }
        if (wantL) sl += std::log(prod);
        lnL = sl; d1 = s1; d2 = s2;
    }
    static void nrEvalRangeG(int lo, int hi, const double* stb, const int* cscl, const double* e0, const double* e1,
                             const double* e2, bool wantL, double& lnL, double& d1, double& d2, const int* idx = nullptr) {
        double sl = 0, s1 = 0, s2 = 0;
        for (int ii = lo; ii < hi; ii += 4) {
            double c0[4], c1[4], c2[4];
            int scv[4], m = 1 << 30;
            for (int r = 0; r < 4; ++r) {
                const int s = idx ? idx[ii + r] : ii + r;
                const double* t = stb + (size_t)s * SS;
                const int c = cat[s];
                const double *q0 = e0 + c * SS, *q1 = e1 + c * SS, *q2 = e2 + c * SS;
                VD x = ldD(t);
                VD a0 = x * ldD(q0), a1 = x * ldD(q1), a2 = x * ldD(q2);
                for (int v = 1; v < NV; ++v) {
                    x = ldD(t + 4 * v);
                    a0 += x * ldD(q0 + 4 * v); a1 += x * ldD(q1 + 4 * v); a2 += x * ldD(q2 + 4 * v);
                }
                c0[r] = hsum(a0); c1[r] = hsum(a1); c2[r] = hsum(a2);
                scv[r] = cscl[s];
                if (scv[r] < m) m = scv[r];
            }
            double L0 = 0, L1 = 0, L2 = 0;
            for (int r = 0; r < 4; ++r) {
                double f = scv[r] == m ? 1.0 : std::ldexp(1.0, -SCALE_EXP * std::min(8, scv[r] - m));
                L0 += f * c0[r]; L1 += f * c1[r]; L2 += f * c2[r];
            }
            if (L0 < 1e-300) L0 = 1e-300;
            double inv = 1.0 / L0, r1 = L1 * inv, r2 = L2 * inv;
            double w = wt[idx ? idx[ii] : ii];
            s1 += w * r1;
            s2 += w * (r2 - r1 * r1);
            if (wantL) sl += w * (std::log(0.25 * L0) - m * LNF);
        }
        lnL = sl; d1 = s1; d2 = s2;
    }
    static void nrEval(WS& ws, double t, bool wantL, double& lnL, double& d1, double& d2) {
        double* e0 = ws.e0.data(); double* e1 = ws.e1.data(); double* e2 = ws.e2.data();
        for (int c = 0; c < K; ++c)
            for (int k = 0; k < SS; ++k) {
                double lr = evals[k] * catRate[c];
                double e = std::exp(lr * t);
                e0[c * SS + k] = e; e1[c * SS + k] = e * lr; e2[c * SS + k] = e * lr * lr;
            }
        const double* stb = ws.stb.data();
        if (gG4) {
            const int* cscl = ws.cscl.data();
            if (ws.idx) nrEvalRangeG(0, ws.nIdx, stb, cscl, e0, e1, e2, wantL, lnL, d1, d2, ws.idx);
            else if (gParSites && !omp_in_parallel()) {
                double a = 0, b = 0, c2 = 0;
#pragma omp parallel reduction(+ : a, b, c2)
                {
                    int nt = omp_get_num_threads(), id = omp_get_thread_num();
                    int lo = (int)((long long)(L / RC) * id / nt) * RC, hi = (int)((long long)(L / RC) * (id + 1) / nt) * RC;
                    double x, y, z;
                    nrEvalRangeG(lo, hi, stb, cscl, e0, e1, e2, wantL, x, y, z);
                    a += x; b += y; c2 += z;
                }
                lnL = a; d1 = b; d2 = c2;
            } else nrEvalRangeG(0, L, stb, cscl, e0, e1, e2, wantL, lnL, d1, d2);
            return;
        }
        if (ws.idx) nrEvalRange(0, ws.nIdx, stb, e0, e1, e2, wantL, lnL, d1, d2, ws.idx);
        else if (gParSites && !omp_in_parallel()) {
            double a = 0, b = 0, c2 = 0;
#pragma omp parallel reduction(+ : a, b, c2)
            {
                int nt = omp_get_num_threads(), id = omp_get_thread_num();
                int lo = (int)((long long)(L / RC) * id / nt) * RC, hi = (int)((long long)(L / RC) * (id + 1) / nt) * RC;
                double x, y, z;
                nrEvalRange(lo, hi, stb, e0, e1, e2, wantL, x, y, z);
                a += x; b += y; c2 += z;
            }
            lnL = a; d1 = b; d2 = c2;
        } else nrEvalRange(0, L, stb, e0, e1, e2, wantL, lnL, d1, d2);
    }
    // Newton-Raphson on one branch given the sumtable in ws.stb
    static double nrOpt(WS& ws, double t0, int maxIt, double scaleSum, double* lnLout) {
        double t = t0, l, d1, d2;
        for (int it = 0; it < maxIt; ++it) {
            nrEval(ws, t, false, l, d1, d2);
            double tn;
            if (d2 < 0) {
                tn = t - d1 / d2;
                if (tn < t * 0.1) tn = t * 0.1;
                if (tn > t * 8 + 0.02) tn = t * 8 + 0.02;
            } else tn = d1 > 0 ? t * 4 : t * 0.25;
            if (tn < TMIN) tn = TMIN;
            if (tn > TMAX) tn = TMAX;
            double diff = std::fabs(tn - t);
            t = tn;
            if (diff < 1e-4 * t + 1e-9) break;
        }
        if (lnLout) {
            nrEval(ws, t, true, l, d1, d2);
            *lnLout = l - scaleSum * LNF;
        }
        return t;
    }

    // ---- CLV validity management
    static std::vector<std::pair<int, int>> stk, stk2;
    static void ensure(int v, int k) {
        if (v < N || valid[did(v, k)]) return;
        stk.clear();
        stk.push_back({v, k});
        while (!stk.empty()) {
            int a = stk.back().first, ka = stk.back().second;
            if (valid[did(a, ka)]) { stk.pop_back(); continue; }
            int k1 = (ka + 1) % 3, k2 = (ka + 2) % 3;
            int c1 = NB(a, k1), c2 = NB(a, k2);
            bool ok = true;
            if (c1 >= N) { int j = slotOf(c1, a); if (!valid[did(c1, j)]) { stk.push_back({c1, j}); ok = false; } }
            if (c2 >= N) { int j = slotOf(c2, a); if (!valid[did(c2, j)]) { stk.push_back({c2, j}); ok = false; } }
            if (!ok) continue;
            buildPT(BL(a, k1), gws.ptA.data());
            buildPT(BL(a, k2), gws.ptB.data());
            newview(childOf(a, k1), gws.ptA.data(), childOf(a, k2), gws.ptB.data(), CLVp(a, ka), SCLp(a, ka));
            valid[did(a, ka)] = 1;
            stk.pop_back();
        }
    }
    // invalidate CLVs at v (and beyond) that contain the direction 'from'
    static void inval(int v, int from) {
        if (v < N) return;
        stk2.clear();
        stk2.push_back({v, from});
        while (!stk2.empty()) {
            int a = stk2.back().first, f = stk2.back().second;
            stk2.pop_back();
            for (int k = 0; k < 3; ++k) {
                int w = NB(a, k);
                if (w == f) continue;
                size_t d = did(a, k);
                if (valid[d]) {
                    valid[d] = 0;
                    if (w >= N) stk2.push_back({w, a});
                }
            }
        }
    }
    static void invalidateAll() { std::fill(valid.begin(), valid.end(), 0); }
    // recompute every invalid CLV; CLVs of the same dependency level are computed in parallel
    static void ensureAll(int rootV = -1, int rootK = 0) {
        size_t nclv = (size_t)(N - 2) * 3;
        std::vector<int> level(nclv, -1);
        std::vector<std::pair<int, int>> st;
        int maxLevel = 0;
        for (int v = N; v < NN; ++v)
            for (int k = 0; k < 3; ++k) {
                if (rootV >= 0 && (v != rootV || k != rootK)) continue;
                if (level[did(v, k)] >= 0) continue;
                st.push_back({v, k});
                while (!st.empty()) {
                    int a = st.back().first, ka = st.back().second;
                    size_t d = did(a, ka);
                    if (level[d] >= 0) { st.pop_back(); continue; }
                    if (valid[d]) { level[d] = 0; st.pop_back(); continue; }
                    int lv = 0;
                    bool ready = true;
                    for (int t = 1; t <= 2; ++t) {
                        int c = NB(a, (ka + t) % 3);
                        if (c < N) continue;
                        size_t dc = did(c, slotOf(c, a));
                        if (level[dc] < 0) { st.push_back({c, slotOf(c, a)}); ready = false; }
                        else lv = std::max(lv, level[dc]);
                    }
                    if (!ready) continue;
                    level[d] = lv + 1;
                    maxLevel = std::max(maxLevel, lv + 1);
                    st.pop_back();
                }
            }
        std::vector<std::vector<std::pair<int, int>>> buckets(maxLevel + 1);
        for (int v = N; v < NN; ++v)
            for (int k = 0; k < 3; ++k)
                if (!valid[did(v, k)] && level[did(v, k)] > 0) buckets[level[did(v, k)]].push_back({v, k});
        static std::vector<std::vector<Real>> pbA, pbB;
        if ((int)pbA.size() < NT) { pbA.resize(NT); pbB.resize(NT); }
        size_t ps = (size_t)GMAX * NCODE * S;
        for (int lv = 1; lv <= maxLevel; ++lv) {
            auto& b = buckets[lv];
            if ((int)b.size() < 2 * NT || NT == 1) {
                for (auto& pr : b) ensure(pr.first, pr.second);
                continue;
            }
#pragma omp parallel
            {
                int id = omp_get_thread_num();
                if (pbA[id].size() < ps) { pbA[id].assign(ps, 0); pbB[id].assign(ps, 0); }
#pragma omp for schedule(dynamic, 2)
                for (int i = 0; i < (int)b.size(); ++i) {
                    int a = b[i].first, ka = b[i].second;
                    int k1 = (ka + 1) % 3, k2 = (ka + 2) % 3;
                    buildPT(BL(a, k1), pbA[id].data());
                    buildPT(BL(a, k2), pbB[id].data());
                    newviewRange(0, L, childOf(a, k1), pbA[id].data(), childOf(a, k2), pbB[id].data(), CLVp(a, ka),
                                 SCLp(a, ka));
                }
            }
            for (auto& pr : b) valid[did(pr.first, pr.second)] = 1;
        }
    }
    static void setLen(int v, int k, double t) {
        int w = NB(v, k);
        BL(v, k) = t;
        BL(w, slotOf(w, v)) = t;
        inval(v, w);
        inval(w, v);
    }
    static double optEdge(int v, int k, int maxIt, bool wantL) {
        int w = NB(v, k), j = slotOf(w, v);
        ensure(v, k);
        ensure(w, j);
        double sc = sumtable(selfChild(v, k), selfChild(w, j), gws);
        double t = BL(v, k), lnL = 0;
        double tn = nrOpt(gws, t, maxIt, sc, wantL ? &lnL : nullptr);
        if (tn != t) setLen(v, k, tn);
        return lnL;
    }
    static double fullLnL() {
        int v = NB(0, 0), k = slotOf(v, 0);
        return optEdge(v, k, 0, true);
    }
    // same, but recomputes the (large) set of invalid CLVs level-parallel first
    static double fullLnLPar() {
        int v = NB(0, 0);
        ensureAll(v, slotOf(v, 0));
        return fullLnL();
    }
    static void smooth(int passes, int maxIt) {
        std::vector<std::pair<int, int>> st;
        for (int pass = 0; pass < passes; ++pass) {
            int v0 = NB(0, 0);
            st.clear();
            for (int k = 0; k < 3; ++k) st.push_back({v0, k});
            while (!st.empty()) {
                int v = st.back().first, k = st.back().second;
                st.pop_back();
                optEdge(v, k, maxIt, false);
                int w = NB(v, k);
                if (w >= N)
                    for (int j = 0; j < 3; ++j)
                        if (NB(w, j) != v) st.push_back({w, j});
            }
        }
    }

    // optimise only the branches inside the region marked active (after a round with few changes)
    static void smoothLocal(int maxIt) {
        for (int v = 0; v < NN; ++v) {
            if (!active[v]) continue;
            for (int k = 0; k < 3; ++k) {
                int w = NB(v, k);
                if (w < 0 || w < v || !active[w]) continue;
                optEdge(v, k, maxIt, false);
            }
        }
    }
    // ---- per-site rate categories
    static void siteLnL(std::vector<double>& out) {
        int v = NB(0, 0), k = slotOf(v, 0);
        int w = 0;
        ensureAll(v, k);
        ensure(v, k);
        Child A = selfChild(v, k), B = selfChild(w, 0);
        sumtable(A, B, gws);
        double t = BL(v, k);
        double e0[20];
        for (int kk = 0; kk < SS; ++kk) e0[kk] = std::exp(evals[kk] * catRate[0] * t);
        const double* stb = gws.stb.data();
#pragma omp parallel for schedule(static)
        for (int s = 0; s < L; ++s) {
            double L0 = 0;
            for (int kk = 0; kk < SS; ++kk) L0 += stb[(size_t)s * SS + kk] * e0[kk];
            if (L0 < 1e-300) L0 = 1e-300;
            int sc = (A.scl ? A.scl[s] : 0);
            out[s] = std::log(L0) - sc * LNF;
        }
    }
    static void assignCats() {
        const int G = GMAX;
        double grid[GMAX];
        const double rlo = gRateLo, rhi = gRateHi;
        for (int g = 0; g < G; ++g) grid[g] = rlo * std::pow(rhi / rlo, (double)g / (G - 1));
        std::vector<double> best(L, -1e300), cur(L);
        std::vector<int> bestg(L, 0);
        std::vector<float> all((size_t)L * G);
        K = 1;
        catRate.assign(1, 1.0);
        std::fill(cat.begin(), cat.end(), 0);
        for (int g = 0; g < G; ++g) {
            catRate[0] = grid[g];
            invalidateAll();
            siteLnL(cur);
            for (int s = 0; s < L; ++s) {
                if (cur[s] > best[s]) { best[s] = cur[s]; bestg[s] = g; }
                all[(size_t)s * G + g] = (float)cur[s];
            }
        }
        if (gRatePrior) {
            // empirical-Bayes regularisation: fit a Gamma(shape a, mean m) prior over the rate grid by
            // maximising the marginal likelihood, then assign every pattern its MAP rate.
            for (int s = 0; s < L; ++s)
                for (int g = 0; g < G; ++g) all[(size_t)s * G + g] = std::exp(all[(size_t)s * G + g] - (float)best[s]);
            double bestScore = -1e300, bestA = 1, bestM = 1;
            std::vector<double> bestLp(G, 0.0);
            const int NA = 24, NM = 24;
            for (int ia = 0; ia < NA; ++ia)
                for (int im = 0; im < NM; ++im) {
                    double a = 0.1 * std::pow(100.0, (double)ia / (NA - 1));
                    double m = 0.1 * std::pow(100.0, (double)im / (NM - 1));
                    double lp[GMAX], mxl = -1e300;
                    for (int g = 0; g < G; ++g) {
                        double x = grid[g] * a / m;   // Gamma(shape a, rate a/m), density in log-rate space
                        lp[g] = a * std::log(x) - x;
                        mxl = std::max(mxl, lp[g]);
                    }
                    double tot = 0;
                    for (int g = 0; g < G; ++g) tot += std::exp(lp[g] - mxl);
                    float pf[GMAX];
                    for (int g = 0; g < G; ++g) { lp[g] -= mxl + std::log(tot); pf[g] = (float)std::exp(lp[g]); }
                    double score = 0;
#pragma omp parallel for schedule(static) reduction(+ : score)
                    for (int s = 0; s < L; ++s) {
                        const float* e = &all[(size_t)s * G];
                        float acc = 0;
                        for (int g = 0; g < G; ++g) acc += e[g] * pf[g];
                        score += wt[s] * std::log((double)acc + 1e-300);
                    }
                    if (score > bestScore) { bestScore = score; bestA = a; bestM = m; for (int g = 0; g < G; ++g) bestLp[g] = lp[g]; }
                }
            for (int s = 0; s < L; ++s) {
                const float* e = &all[(size_t)s * G];
                double bv = -1e300;
                for (int g = 0; g < G; ++g) {
                    double v = std::log((double)e[g] + 1e-300) + bestLp[g];
                    if (v > bv) { bv = v; bestg[s] = g; }
                }
            }
            LOG("rate prior: gamma shape %.3f mean %.3f", bestA, bestM);
        }
        // compact used categories
        int map[GMAX];
        std::vector<double> rates;
        for (int g = 0; g < G; ++g) map[g] = -1;
        for (int s = 0; s < L; ++s) map[bestg[s]] = 0;
        for (int g = 0; g < G; ++g)
            if (map[g] == 0) { map[g] = (int)rates.size(); rates.push_back(grid[g]); }
        double sw = 0, swr = 0;
        for (int s = 0; s < L; ++s) { sw += wt[s]; swr += wt[s] * grid[bestg[s]]; }
        double m = swr / sw;
        for (auto& r : rates) r /= m;
        for (size_t i = 0; i < blv.size(); ++i)
            if (nbv[i] >= 0) blv[i] = std::min(TMAX, std::max(TMIN, blv[i] * m));
        K = (int)rates.size();
        catRate = rates;
        // sort patterns by category for cache locality
        std::vector<int> perm(L);
        for (int s = 0; s < L; ++s) perm[s] = s;
        std::stable_sort(perm.begin(), perm.end(), [&](int a, int b) { return bestg[a] < bestg[b]; });
        std::vector<double> nw(L);
        for (int s = 0; s < L; ++s) { nw[s] = wt[perm[s]]; cat[s] = (uint8_t)map[bestg[perm[s]]]; }
        wt.swap(nw);
#pragma omp parallel
        {
            std::vector<uint8_t> row(L);
#pragma omp for schedule(static)
            for (int t = 0; t < N; ++t) {
                uint8_t* r = &tipc[(size_t)t * L];
                for (int s = 0; s < L; ++s) row[s] = r[perm[s]];
                memcpy(r, row.data(), L);
            }
        }
        invalidateAll();
    }

    // ---- GTR rate optimisation (DNA only)
    static void setGTR(const double* r) {
        int idx = 0;
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j) { exch[i][j] = exch[j][i] = r[idx++]; }
        setupModel();
        invalidateAll();
    }
    static void optGTR(int sweeps) {
        double r[6];
        int idx = 0;
        for (int i = 0; i < 4; ++i) for (int j = i + 1; j < 4; ++j) r[idx++] = exch[i][j];
        double cur = fullLnLPar();
        for (int sw = 0; sw < sweeps; ++sw) {
            for (int p = 0; p < 5; ++p) {
                double x0 = std::log(r[p]), h = (sw == 0 ? 0.6 : 0.25);
                double f0 = cur;
                r[p] = std::exp(x0 + h); setGTR(r); double fp = fullLnLPar();
                r[p] = std::exp(x0 - h); setGTR(r); double fm = fullLnLPar();
                double denom = fp - 2 * f0 + fm;
                double xn = x0;
                if (denom < -1e-9) xn = x0 - h * (fp - fm) / (2 * denom);
                else xn = fp > fm ? x0 + 2 * h : x0 - 2 * h;
                xn = std::max(x0 - 3 * h, std::min(x0 + 3 * h, xn));
                xn = std::max(std::log(0.02), std::min(std::log(50.0), xn));
                r[p] = std::exp(xn); setGTR(r); double fn = fullLnLPar();
                double bx = xn, bf = fn;
                if (f0 > bf) { bf = f0; bx = x0; }
                if (fp > bf) { bf = fp; bx = x0 + h; }
                if (fm > bf) { bf = fm; bx = x0 - h; }
                r[p] = std::exp(bx);
                cur = bf;
            }
            setGTR(r);
        }
        setGTR(r);
        LOG("GTR rates: %.3f %.3f %.3f %.3f %.3f %.3f lnL %.3f", r[0], r[1], r[2], r[3], r[4], r[5], cur);
    }

    // ---- Gamma(4) mode
    static double gAlpha;
    static bool switchToG4() {
        const int Lp = L;
        double sw = 0, sv = 0;
        for (int s = 0; s < Lp; ++s) {
            double r = catRate[cat[s]];
            sw += wt[s]; sv += wt[s] * (r - 1) * (r - 1);
        }
        gAlpha = std::min(10.0, std::max(0.1, sw / std::max(1e-9, sv)));
        std::vector<uint8_t> t2((size_t)N * Lp * 4);
#pragma omp parallel for schedule(static)
        for (int t = 0; t < N; ++t)
            for (int s2 = 0; s2 < Lp; ++s2) {
                uint8_t c = tipc[(size_t)t * Lp + s2];
                uint8_t* d = &t2[((size_t)t * Lp + s2) * 4];
                d[0] = c; d[1] = c; d[2] = c; d[3] = c;
            }
        tipc.swap(t2);
        std::vector<uint8_t>().swap(t2);
        std::vector<double> w2((size_t)Lp * 4);
        for (int s2 = 0; s2 < Lp; ++s2) for (int r = 0; r < 4; ++r) w2[(size_t)s2 * 4 + r] = wt[s2];
        wt.swap(w2);
        cat.resize((size_t)Lp * 4);
        for (int i = 0; i < Lp * 4; ++i) cat[i] = (uint8_t)(i & 3);
        L = Lp * 4; RC = 4; gG4 = true; K = 4;
        setGammaRates(gAlpha);
        free(clv); free(sclv);
        size_t nclv = (size_t)(N - 2) * 3;
        size_t bytes = nclv * (size_t)L * S * sizeof(Real);
        clv = (Real*)aligned_alloc(64, (bytes + 63) / 64 * 64);
        sclv = (int*)aligned_alloc(64, (nclv * (size_t)L * sizeof(int) + 63) / 64 * 64);
        if (!clv || !sclv) { fprintf(stderr, "out of memory\n"); exit(3); }
        invalidateAll();
        gws.init(0, 1);
        for (auto& w : tws) w.depth = -1;
        gParSites = (double)L * S * S >= 400000.0 && NT > 1;
        return true;
    }
    static void optAlpha() {
        double cur = fullLnLPar();
        for (int sw = 0; sw < 2; ++sw) {
            double x0 = std::log(gAlpha), h = sw == 0 ? 0.4 : 0.12, f0 = cur;
            auto ev = [&](double x) {
                setGammaRates(std::exp(x));
                invalidateAll();
                return fullLnLPar();
            };
            double fp = ev(x0 + h), fm = ev(x0 - h);
            double denom = fp - 2 * f0 + fm, xn;
            if (denom < -1e-9) xn = x0 - h * (fp - fm) / (2 * denom);
            else xn = fp > fm ? x0 + 2 * h : x0 - 2 * h;
            xn = std::max(x0 - 3 * h, std::min(x0 + 3 * h, xn));
            xn = std::max(std::log(0.05), std::min(std::log(20.0), xn));
            double fn = ev(xn), bx = xn, bf = fn;
            if (f0 > bf) { bf = f0; bx = x0; }
            if (fp > bf) { bf = fp; bx = x0 + h; }
            if (fm > bf) { bf = fm; bx = x0 - h; }
            gAlpha = std::exp(bx);
            cur = bf;
        }
        setGammaRates(gAlpha);
        invalidateAll();
        LOG("gamma shape alpha %.4f lnL %.3f", gAlpha, cur);
    }

    // ---- SPR scan
    static std::vector<Real> cacheFull, cacheHalf;
    static std::vector<int> eid;
    static size_t ptSize;
    static inline const Real* fullPT(int v, int k) { return cacheFull.data() + (size_t)eid[(size_t)v * 3 + k] * ptSize; }
    static inline const Real* halfPT(int v, int k) { return cacheHalf.data() + (size_t)eid[(size_t)v * 3 + k] * ptSize; }
    static void buildEdgeCache() {
        eid.assign((size_t)NN * 3, -1);
        std::vector<std::pair<int, int>> edges;
        for (int v = 0; v < NN; ++v)
            for (int k = 0; k < 3; ++k) {
                int w = NB(v, k);
                if (w < 0 || v > w) continue;
                eid[(size_t)v * 3 + k] = (int)edges.size();
                eid[(size_t)w * 3 + slotOf(w, v)] = (int)edges.size();
                edges.push_back({v, k});
            }
        ptSize = (size_t)K * NCODE * S;
        cacheFull.resize(edges.size() * ptSize);
        cacheHalf.resize(edges.size() * ptSize);
#pragma omp parallel for schedule(static)
        for (int e = 0; e < (int)edges.size(); ++e) {
            double t = BL(edges[e].first, edges[e].second);
            buildPT(t, cacheFull.data() + (size_t)e * ptSize);
            buildPT(t * 0.5, cacheHalf.data() + (size_t)e * ptSize);
        }
    }

    enum { NTOP = 2 };
    struct Scan {
        WS* ws;
        int radius;
        double curLnL, cutoff;
        int ntop;
        double topL[NTOP];
        int topC[NTOP], topK[NTOP];
        double sumDec;
        long long nDec, nPos;
        int ballId;
        double base;          // lnL of the current placement over the active sites
        const int* idx;
        int n;
    };
    static bool confine;
    static std::vector<int> ball;
    static void consider(Scan& sc, double l, int c, int k, const Real* X, const int* Xs) {
        int slot;
        if (sc.ntop < NTOP) slot = sc.ntop++;
        else {
            slot = 0;
            for (int i = 1; i < NTOP; ++i) if (sc.topL[i] < sc.topL[slot]) slot = i;
            if (l <= sc.topL[slot]) return;
        }
        sc.topL[slot] = l; sc.topC[slot] = c; sc.topK[slot] = k;
        Real* dx = sc.ws->topX.data() + (size_t)slot * L * SS;
        int* ds = sc.ws->topXscl.data() + (size_t)slot * L;
        if (sc.idx) {
            for (int ii = 0; ii < sc.n; ++ii) {
                const int s = sc.idx[ii];
                for (int v = 0; v < NV; ++v) stv(dx + (size_t)s * SS + 4 * v, ld(X + (size_t)s * SS + 4 * v));
                ds[s] = Xs[s];
            }
        } else {
            memcpy(dx, X, sizeof(Real) * (size_t)L * SS);
            memcpy(ds, Xs, sizeof(int) * (size_t)L);
        }
    }
    static void scanRec(Scan& sc, int c, int slotFrom, const Child& inc, const Real* incPT, int depth) {
        WS& ws = *sc.ws;
        for (int k = 0; k < 3; ++k) {
            if (k == slotFrom) continue;
            if (confine && ball[NB(c, k)] != sc.ballId) continue;
            int k2 = 3 - slotFrom - k;
            Real* X = ws.tmp.data() + (size_t)depth * L * SS;
            int* Xs = ws.tmpScl.data() + (size_t)depth * L;
            newviewRange(0, sc.n, inc, incPT, childOf(c, k2), fullPT(c, k2), X, Xs, sc.idx);
            Child xc{nullptr, X, Xs};
            const Real* hp = halfPT(c, k);
            double l = evalIns(ws.W.data(), ws.Wscl.data(), xc, hp, childOf(c, k), hp, sc.idx, sc.n);
            sc.nPos++;
            if (l < sc.base) { sc.sumDec += sc.base - l; sc.nDec++; }
            consider(sc, l, c, k, X, Xs);
            int d = NB(c, k);
            if (d >= N && depth < sc.radius && l > sc.base - sc.cutoff)
                scanRec(sc, d, slotOf(d, c), xc, fullPT(c, k), depth + 1);
        }
    }
    // optimise the three branches around an insertion point; returns lnL
    static double thorough(WS& ws, const Child& X, const Child& Y, const Child& Z, double& tx, double& ty, double& tz,
                           int sweeps) {
        double lnL = -1e300;
        Child T{nullptr, ws.t1.data(), ws.t1scl.data()};
        const int* idx = ws.idx;
        const int n = idx ? ws.nIdx : L;
        const double tsum = tx + ty;
        for (int sw = 0; sw < sweeps; ++sw) {
            buildPT(tx, ws.ptB.data());
            buildPT(ty, ws.ptC.data());
            newviewRange(0, n, X, ws.ptB.data(), Y, ws.ptC.data(), ws.t1.data(), ws.t1scl.data(), idx);
            double scs = sumtableRange(0, n, T, Z, ws.stb.data(), idx, gG4 ? ws.cscl.data() : nullptr);
            tz = nrOpt(ws, tz, 5, scs, nullptr);
            buildPT(tz, ws.ptD.data());
            newviewRange(0, n, Y, ws.ptC.data(), Z, ws.ptD.data(), ws.t1.data(), ws.t1scl.data(), idx);
            scs = sumtableRange(0, n, T, X, ws.stb.data(), idx, gG4 ? ws.cscl.data() : nullptr);
            tx = nrOpt(ws, tx, 5, scs, nullptr);
            if (idx && sw == sweeps - 1) {
                // only a subset of sites sees the pruned subtree: keep the total length of the
                // target edge (it is supported by all sites) and only move the attachment point
                double ty2 = tsum - tx;
                if (ty2 < TMIN) { ty2 = TMIN; tx = std::max(TMIN, tsum - TMIN); }
                ty = ty2;
                buildPT(tx, ws.ptB.data());
                newviewRange(0, n, X, ws.ptB.data(), Z, ws.ptD.data(), ws.t1.data(), ws.t1scl.data(), idx);
                scs = sumtableRange(0, n, T, Y, ws.stb.data(), idx, gG4 ? ws.cscl.data() : nullptr);
                ty = nrOpt(ws, ty, 0, scs, &lnL);
            } else {
                buildPT(tx, ws.ptB.data());
                newviewRange(0, n, X, ws.ptB.data(), Z, ws.ptD.data(), ws.t1.data(), ws.t1scl.data(), idx);
                scs = sumtableRange(0, n, T, Y, ws.stb.data(), idx, gG4 ? ws.cscl.data() : nullptr);
                ty = nrOpt(ws, ty, 5, scs, &lnL);
            }
        }
        return lnL;
    }
    static bool scanCandidate(Scan& sc, int p, int ks, Move& out, double minGain) {
        WS& ws = *sc.ws;
        int ka = (ks + 1) % 3, kb = (ks + 2) % 3;
        int a = NB(p, ka), b = NB(p, kb), s = NB(p, ks);
        if (a < N && b < N) return false;
        if (confine) {
            int bi = ball[p];
            if (bi < 0 || ball[a] != bi || ball[b] != bi || ball[s] != bi) return false;
            sc.ballId = bi;
        }
        double ta = BL(p, ka), tb = BL(p, kb), tz0 = BL(p, ks);
        Child Z = childOf(p, ks);
        pendant(Z, fullPT(p, ks), ws.W.data(), ws.Wscl.data(), ws.act);
        if (ws.act.empty()) return false;
        Child ca = childOf(p, ka), cb = childOf(p, kb);
        if ((double)ws.act.size() < 0.85 * L) {
            sc.idx = ws.act.data(); sc.n = (int)ws.act.size();
            sc.base = evalIns(ws.W.data(), ws.Wscl.data(), ca, fullPT(p, ka), cb, fullPT(p, kb), sc.idx, sc.n);
        } else { sc.idx = nullptr; sc.n = L; sc.base = sc.curLnL; }
        ws.idx = sc.idx; ws.nIdx = sc.n;
        buildPT(ta + tb, ws.ptA.data());
        sc.ntop = 0;
        if (a >= N) scanRec(sc, a, slotOf(a, p), cb, ws.ptA.data(), 1);
        if (b >= N) scanRec(sc, b, slotOf(b, p), ca, ws.ptA.data(), 1);
        if (sc.ntop == 0) return false;
        double bestL = -1e300;
        for (int i = 0; i < sc.ntop; ++i) {
            int c = sc.topC[i], k = sc.topK[i];
            Child X{nullptr, ws.topX.data() + (size_t)i * L * SS, ws.topXscl.data() + (size_t)i * L};
            Child Y = childOf(c, k);
            double tx = BL(c, k) * 0.5, ty = tx, tz = tz0;
            double l = thorough(ws, X, Y, Z, tx, ty, tz, 1);
            if (l > bestL) {
                bestL = l;
                out.p = p; out.ks = ks; out.s = s; out.c = c; out.far = NB(c, k);
                out.tx = tx; out.ty = ty; out.tz = tz;
            }
        }
        out.gain = bestL - sc.base;
        return out.gain > minGain;
    }

    static void doSPR(int p, int ks, int c, int far, double tx, double ty, double tz) {
        int ka = (ks + 1) % 3, kb = (ks + 2) % 3;
        int a = NB(p, ka), b = NB(p, kb), s = NB(p, ks);
        int ia = slotOf(a, p), ib = slotOf(b, p);
        double tj = BL(p, ka) + BL(p, kb);
        if (tj > TMAX) tj = TMAX;
        NB(a, ia) = b; BL(a, ia) = tj;
        NB(b, ib) = a; BL(b, ib) = tj;
        inval(a, b);
        inval(b, a);
        if (p >= N) for (int k = 0; k < 3; ++k) valid[did(p, k)] = 0;
        inval(s, p);
        int ic = slotOf(c, far), ifar = slotOf(far, c);
        NB(c, ic) = p; BL(c, ic) = tx;
        NB(far, ifar) = p; BL(far, ifar) = ty;
        NB(p, ka) = c; BL(p, ka) = tx;
        NB(p, kb) = far; BL(p, kb) = ty;
        BL(p, ks) = tz; BL(s, slotOf(s, p)) = tz;
        inval(c, p);
        inval(far, p);
    }
    // is node target reachable from p (not through slot ks) within maxDepth edges?
    static bool reachable(int p, int ks, int target, int maxDepth) {
        std::vector<std::pair<int, int>> cur, nxt;
        for (int k = 0; k < 3; ++k)
            if (k != ks) cur.push_back({NB(p, k), p});
        for (int d = 1; d <= maxDepth && !cur.empty(); ++d) {
            nxt.clear();
            for (auto& pr : cur) {
                int v = pr.first;
                if (v == target) return true;
                if (v < N) continue;
                for (int k = 0; k < 3; ++k) {
                    int w = NB(v, k);
                    if (w != pr.second) nxt.push_back({w, v});
                }
            }
            cur.swap(nxt);
        }
        return false;
    }

    struct RoundStats {
        int cands = 0, found = 0, applied = 0;
        double gain = 0, scanTime = 0, applyTime = 0, avgDec = 0;
        long long nPos = 0;
    };
    static std::vector<WS> tws;
    static std::vector<char> active;
    static int wsDepth;

    static RoundStats sprRound(int radius, bool dirtyOnly, double cutoff, double& curLnL) {
        RoundStats rs;
        double t0 = now();
        ensureAll();
        buildEdgeCache();
        std::vector<std::pair<int, int>> cands;
        for (int v = N; v < NN; ++v) {
            if (dirtyOnly && !active[v]) continue;
            for (int k = 0; k < 3; ++k) cands.push_back({v, k});
        }
        rs.cands = (int)cands.size();
        std::vector<Move> moves;
        double sumDec = 0;
        long long nDec = 0, nPos = 0;
        bool timeout = false;
        double tprep = now() - t0;
#pragma omp parallel
        {
            int id = omp_get_thread_num();
            WS& ws = tws[id];
            if (ws.depth < wsDepth) ws.init(wsDepth, NTOP);
            Scan sc;
            sc.ws = &ws; sc.radius = radius; sc.curLnL = curLnL; sc.cutoff = cutoff;
            sc.sumDec = 0; sc.nDec = 0; sc.nPos = 0; sc.ntop = 0; sc.ballId = -1;
            sc.base = curLnL; sc.idx = nullptr; sc.n = L;
            std::vector<Move> local;
#pragma omp for schedule(dynamic, 8) nowait
            for (int i = 0; i < (int)cands.size(); ++i) {
                if (timeout) continue;
                if ((i & 63) == 0 && now() > gDeadline) timeout = true;
                Move mv;
                if (scanCandidate(sc, cands[i].first, cands[i].second, mv, 0.02)) local.push_back(mv);
            }
#pragma omp critical
            {
                moves.insert(moves.end(), local.begin(), local.end());
                sumDec += sc.sumDec; nDec += sc.nDec; nPos += sc.nPos;
            }
        }
        rs.found = (int)moves.size();
        rs.nPos = nPos;
        rs.avgDec = nDec ? sumDec / nDec : 0;
        rs.scanTime = now() - t0;
        double t1 = now();
        std::sort(moves.begin(), moves.end(), [](const Move& x, const Move& y) {
            if (x.gain != y.gain) return x.gain > y.gain;
            if (x.p != y.p) return x.p < y.p;
            return x.ks < y.ks;
        });
        std::fill(active.begin(), active.end(), 0);
        std::vector<int> touched;
        double startLnL = curLnL;
        for (const Move& mv : moves) {
            int p = mv.p, ks = mv.ks;
            bool okm = (NB(p, ks) == mv.s) && mv.c != p && mv.far != p && slotOf(mv.c, mv.far) >= 0 &&
                       mv.c != mv.s && mv.far != mv.s;
            if (okm) okm = reachable(p, ks, mv.c, radius + 3);
            if (!okm) { touched.push_back(p); continue; }
            int ka = (ks + 1) % 3, kb = (ks + 2) % 3;
            int a = NB(p, ka), b = NB(p, kb);
            double ta = BL(p, ka), tb = BL(p, kb), tz = BL(p, ks);
            double tcf = BL(mv.c, slotOf(mv.c, mv.far));
            doSPR(p, ks, mv.c, mv.far, mv.tx, mv.ty, mv.tz);
            optEdge(p, ka, 4, false);
            optEdge(p, kb, 4, false);
            double l = optEdge(p, ks, 4, true);
            if (l > curLnL + 0.01) {
                curLnL = l;
                rs.applied++;
                touched.push_back(p); touched.push_back(a); touched.push_back(b);
                touched.push_back(mv.c); touched.push_back(mv.far); touched.push_back(mv.s);
            } else {
                doSPR(p, ks, a, b, ta, tb, tz);
                setLen(mv.c, slotOf(mv.c, mv.far), tcf);
                touched.push_back(p);
            }
            if (now() > gDeadline) break;
        }
        markActive(touched, std::min(radius, 5));
        rs.gain = curLnL - startLnL;
        rs.applyTime = now() - t1;
        (void)tprep;
        return rs;
    }


    static void markActive(const std::vector<int>& touched, int D) {
        std::fill(active.begin(), active.end(), 0);
        std::vector<int> depthOf(NN, -1), q;
        for (int v : touched) if (depthOf[v] < 0) { depthOf[v] = 0; q.push_back(v); }
        for (size_t h = 0; h < q.size(); ++h) {
            int v = q[h];
            active[v] = 1;
            if (depthOf[v] >= D) continue;
            for (int k = 0; k < 3; ++k) {
                int w = NB(v, k);
                if (w >= 0 && depthOf[w] < 0) { depthOf[w] = depthOf[v] + 1; q.push_back(w); }
            }
        }
    }
    // ---- perturbation for iterated local search
    static uint64_t rngState;
    static inline uint64_t rnd() {
        rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17;
        return rngState;
    }
    // invalidate everything that depends on the adjacency of node v
    static void invalNode(int v) {
        if (v >= N) for (int k = 0; k < 3; ++k) valid[did(v, k)] = 0;
        for (int k = 0; k < 3; ++k) {
            int w = NB(v, k);
            if (w >= N) inval(w, v);
        }
    }
    static void randomNNI(int u, int ku) {
        int v = NB(u, ku), kv = slotOf(v, u);
        int a = (ku + 1 + (int)(rnd() % 2)) % 3, b = (kv + 1 + (int)(rnd() % 2)) % 3;
        int x = NB(u, a), y = NB(v, b);
        double tx = BL(u, a), ty = BL(v, b);
        int sx = slotOf(x, u), sy = slotOf(y, v);
        invalNode(u); invalNode(v); invalNode(x); invalNode(y);
        NB(u, a) = y; BL(u, a) = ty; NB(y, sy) = u;
        NB(v, b) = x; BL(v, b) = tx; NB(x, sx) = v;
        invalNode(u); invalNode(v); invalNode(x); invalNode(y);
    }
    struct BallState {
        std::vector<int> nb;
        std::vector<double> bl;
    };
    static void grabBall(const std::vector<int>& nodes, const std::vector<int>& srcNb, const std::vector<double>& srcBl,
                         BallState& st) {
        st.nb.resize(nodes.size() * 3); st.bl.resize(nodes.size() * 3);
        for (size_t i = 0; i < nodes.size(); ++i)
            for (int k = 0; k < 3; ++k) {
                st.nb[i * 3 + k] = srcNb[(size_t)nodes[i] * 3 + k];
                st.bl[i * 3 + k] = srcBl[(size_t)nodes[i] * 3 + k];
            }
    }
    static void putBall(const std::vector<int>& nodes, const BallState& st) {
        for (int v : nodes) invalNode(v);
        for (size_t i = 0; i < nodes.size(); ++i)
            for (int k = 0; k < 3; ++k) {
                NB(nodes[i], k) = st.nb[i * 3 + k];
                BL(nodes[i], k) = st.bl[i * 3 + k];
            }
        for (int v : nodes) invalNode(v);
    }
    // One iteration of region-wise iterated local search. Returns number of regions improved.
    static int ilsIteration(int radius, int Dball, int maxNNI, double cutoff, double& lnL, int& nBalls, int& nChanged) {
        const double before = lnL;
        std::vector<int> oldNb = nbv;
        std::vector<double> oldBl = blv;
        // 1. disjoint balls around random centres
        ball.assign(NN, -1);
        std::vector<std::vector<int>> ballNodes;
        std::vector<int> centers, innerNodes;
        std::vector<int> order(NN - N);
        for (int i = 0; i < NN - N; ++i) order[i] = N + i;
        for (int i = NN - N - 1; i > 0; --i) std::swap(order[i], order[rnd() % (i + 1)]);
        std::vector<int> q, dep(NN, -1);
        for (int c : order) {
            if (ball[c] >= 0) continue;
            q.clear();
            q.push_back(c); dep[c] = 0;
            bool okb = true;
            for (size_t h = 0; h < q.size() && okb; ++h) {
                int v = q[h];
                if (ball[v] >= 0) { okb = false; break; }
                if (dep[v] >= Dball) continue;
                for (int k = 0; k < 3; ++k) {
                    int w = NB(v, k);
                    if (w >= 0 && dep[w] < 0) { dep[w] = dep[v] + 1; q.push_back(w); }
                }
            }
            if (okb) for (int v : q) if (ball[v] >= 0) { okb = false; break; }
            if (!okb || q.size() < 8) {
                for (int v : q) dep[v] = -1;
                continue;
            }
            int id = (int)ballNodes.size();
            for (int v : q) { ball[v] = id; if (dep[v] <= 2) innerNodes.push_back(v); dep[v] = -1; }
            ballNodes.push_back(q);
            centers.push_back(c);
        }
        nBalls = (int)ballNodes.size();
        // 2. perturb: 1-2 random NNIs at each centre
        for (int c : centers) {
            int nn = 1 + (int)(rnd() % maxNNI);
            for (int t = 0; t < nn; ++t) {
                int ks[3], nk = 0;
                for (int k = 0; k < 3; ++k) if (NB(c, k) >= N) ks[nk++] = k;
                if (nk == 0) break;
                randomNNI(c, ks[rnd() % nk]);
            }
        }
        lnL = fullLnLPar();
        // 3. confined hill climbing
        std::fill(active.begin(), active.end(), 0);
        for (int v : innerNodes) active[v] = 1;
        confine = true;
        for (int r = 0; r < 8; ++r) {
            if (now() > gDeadline) break;
            RoundStats rs = sprRound(radius, true, cutoff, lnL);
            if (rs.applied == 0) break;
        }
        confine = false;
        // 4. per-region decision: keep the new region only if it beats the old one
        std::vector<int> changed;
        for (int i = 0; i < nBalls; ++i) {
            bool diff = false;
            for (int v : ballNodes[i]) {
                for (int k = 0; k < 3 && !diff; ++k) {
                    int w = oldNb[(size_t)v * 3 + k];
                    if (w >= 0 && slotOf(v, w) < 0) diff = true;
                }
                if (diff) break;
            }
            if (diff) changed.push_back(i);
            else { BallState st; grabBall(ballNodes[i], oldNb, oldBl, st); putBall(ballNodes[i], st); }
        }
        nChanged = (int)changed.size();
        // optimise branch lengths inside the changed regions
        for (int i : changed)
            for (int v : ballNodes[i]) {
                bool ch = false;
                for (int k = 0; k < 3; ++k) {
                    int w = oldNb[(size_t)v * 3 + k];
                    if (w >= 0 && slotOf(v, w) < 0) ch = true;
                }
                if (!ch) continue;   // only branches at nodes whose neighbourhood changed
                for (int k = 0; k < 3; ++k) {
                    int w = NB(v, k);
                    if (w >= 0 && ball[w] == i) optEdge(v, k, 4, false);
                }
            }
        double cur = fullLnLPar();
        int kept = 0;
        for (int i : changed) {
            BallState newSt, oldSt;
            grabBall(ballNodes[i], nbv, blv, newSt);
            grabBall(ballNodes[i], oldNb, oldBl, oldSt);
            putBall(ballNodes[i], oldSt);
            double lo = fullLnL();
            if (lo >= cur - 0.005) cur = lo;
            else { putBall(ballNodes[i], newSt); ++kept; }
        }
        cur = fullLnL();
        if (cur < before - 0.05) {   // safety net: never accept a worse tree
            nbv = oldNb; blv = oldBl; invalidateAll();
            cur = fullLnL(); kept = 0;
        }
        lnL = cur;
        return kept;
    }

    // ---- output
    static void writeSub(std::string& out, int v, int from) {
        if (v < N) out += names[v];
        else {
            out += '(';
            bool first = true;
            for (int k = 0; k < 3; ++k) {
                int w = NB(v, k);
                if (w == from) continue;
                if (!first) out += ',';
                first = false;
                writeSub(out, w, v);
                char buf[40];
                snprintf(buf, sizeof buf, ":%.8g", BL(v, k));
                out += buf;
            }
            out += ')';
        }
    }
    static void writeTree(const char* path) {
        std::string out;
        out.reserve((size_t)N * 40);
        int r = NB(0, 0);
        writeSub(out, r, -1);
        out += ";\n";
        std::string tmp = std::string(path) + ".tmp";
        FILE* f = fopen(tmp.c_str(), "w");
        if (!f) { fprintf(stderr, "cannot write %s\n", tmp.c_str()); return; }
        fwrite(out.data(), 1, out.size(), f);
        fclose(f);
        rename(tmp.c_str(), path);
    }

    // ---- driver
    static void run(const char* outPath, double budgetSec) {
        size_t nclv = (size_t)(N - 2) * 3;
        size_t bytes = nclv * (size_t)L * S * sizeof(Real);
        LOG("allocating %.2f GB for CLVs (%s precision)", bytes / 1e9, sizeof(Real) == 8 ? "double" : "single");
        clv = (Real*)aligned_alloc(64, (bytes + 63) / 64 * 64);
        sclv = (int*)aligned_alloc(64, (nclv * (size_t)L * sizeof(int) + 63) / 64 * 64);
        if (!clv || !sclv) { fprintf(stderr, "out of memory\n"); exit(3); }
        valid.assign(nclv, 0);
        gws.init(0, 1);
        K = 1;
        catRate.assign(1, 1.0);
        cat.assign(L, 0);
        setupModel();
        gParSites = (double)L * S * S >= 400000.0 && NT > 1;
        gDeadline = T0 + budgetSec;

        smooth(2, 6);
        double lnL = fullLnL();
        LOG("NJ tree, uniform rates: lnL %.3f", lnL);
        assignCats();
        smooth(1, 6);
        lnL = fullLnL();
        LOG("after rate categories (K=%d): lnL %.3f", K, lnL);
        if (S == 4) {
            optGTR(2);
            smooth(1, 6);
            assignCats();
            smooth(1, 6);
            lnL = fullLnL();
            LOG("after GTR + rate categories (K=%d): lnL %.3f", K, lnL);
        }
        writeTree(outPath);

        // --- SPR search
        int rA = 5, rB = 10;
        if (getenv("TB_RA")) rA = atoi(getenv("TB_RA"));
        if (getenv("TB_RB")) rB = atoi(getenv("TB_RB"));
        double cutFactor = 1.5;
        if (getenv("TB_CUT")) cutFactor = atof(getenv("TB_CUT"));
        int maxRounds = 60;
        if (getenv("TB_ROUNDS")) maxRounds = atoi(getenv("TB_ROUNDS"));
        double roundBudget = N <= 2500 ? 150.0 : 600.0;
        wsDepth = std::max(rA, rB) + 1;
        tws.resize(NT);
        active.assign(NN, 1);
        double cutoff = 1e300;
        int round = 0;
        auto doRound = [&](int radius, bool full) {
            ++round;
            RoundStats rs = sprRound(radius, !full, cutoff, lnL);
            if (rs.avgDec > 0) cutoff = cutFactor * rs.avgDec;
            if (full || rs.applied > N / 50) smooth(1, 6);
            else if (rs.applied > 0) smoothLocal(6);
            double l2 = fullLnL();
            LOG("round %d r=%d %s: cands %d pos %lld found %d applied %d gain %.3f -> lnL %.3f (smoothed %.3f) scan %.1fs apply %.1fs avgDec %.2f",
                round, radius, full ? "full" : "dirty", rs.cands, rs.nPos, rs.found, rs.applied, rs.gain, lnL, l2,
                rs.scanTime, rs.applyTime, rs.avgDec);
            lnL = l2;
            return rs;
        };
        auto reCat = [&](bool gtr) {
            assignCats();
            smooth(1, 6);
            if (S == 4 && gtr) { optGTR(1); smooth(1, 6); }
            lnL = fullLnL();
            LOG("rate categories re-assigned (K=%d): lnL %.3f", K, lnL);
        };
        if (maxRounds > 0) {
            // round 1: local SPR over the whole tree
            RoundStats rs1 = doRound(rA, true);
            reCat(true);
            writeTree(outPath);
            // round 2: long-range SPR (radius limited by a time model)
            int rBig = rB;
            if (3.0 * rs1.scanTime > roundBudget)
                rBig = rA + (int)std::floor(5.0 * std::log(std::max(1.0, roundBudget / std::max(1e-3, rs1.scanTime))) / std::log(3.0));
            RoundStats rs = doRound(std::max(rA, std::min(rB, rBig)), rBig > rA);
            // dirty rounds until no move is found
            int guard = 0;
            while (rs.applied > 0 && rs.gain >= 0.05 && round < maxRounds && now() < gDeadline && guard++ < 40) {
                if (round == 3) reCat(false);
                rs = doRound(rA, false);
                if ((round & 3) == 0) writeTree(outPath);
            }
            // confirmation: new rate categories, one full scan, then dirty rounds again
            if (round < maxRounds && now() < gDeadline) {
                reCat(false);
                rs = doRound(rA, true);
                guard = 0;
                while (rs.applied > 0 && rs.gain >= 0.05 && round < maxRounds && now() < gDeadline && guard++ < 20)
                    rs = doRound(rA, false);
            }
        }
        // --- region-wise iterated local search
        {
            smooth(1, 8);
            lnL = fullLnL();
            writeTree(outPath);
            double base = now() - T0;
            double ilsBudget = std::min(1200.0, std::max(8.0, 2.0 * base));
            int maxIls = 100000, patience = 6, Dball = 4;
            if (getenv("TB_ILS")) maxIls = atoi(getenv("TB_ILS"));
            if (getenv("TB_ILSTIME")) ilsBudget = atof(getenv("TB_ILSTIME"));
            if (getenv("TB_PATIENCE")) patience = atoi(getenv("TB_PATIENCE"));
            if (getenv("TB_DBALL")) Dball = atoi(getenv("TB_DBALL"));
            int maxNNI = 2;
            if (getenv("TB_PNNI")) maxNNI = atoi(getenv("TB_PNNI"));
            double ilsStart = now();
            int stale = 0;
            std::vector<double> gains;
            for (int it = 1; it <= maxIls; ++it) {
                if (now() - ilsStart > ilsBudget || now() > gDeadline) break;
                double l0 = lnL;
                int nb = 0, nc = 0;
                int kept = ilsIteration(rA, Dball, maxNNI, cutoff, lnL, nb, nc);
                if (it % 4 == 0) { smooth(1, 4); lnL = fullLnL(); writeTree(outPath); }
                LOG("ILS %d: %d regions, %d changed, %d kept, lnL %.3f -> %.3f", it, nb, nc, kept, l0, lnL);
                if (lnL - l0 < 0.02) ++stale; else stale = 0;
                if (stale >= patience) break;
                gains.push_back(lnL - l0);
                if (gains.size() >= 8) {   // converged: less than one log-likelihood unit over the last 8 iterations
                    double g8 = 0;
                    for (size_t i = gains.size() - 8; i < gains.size(); ++i) g8 += gains[i];
                    if (g8 < 1.0) break;
                }
            }
        }
        // --- Gamma(4) polishing: switch from per-site rates to the GTR/LG+G4 mixture and re-climb
        {
            int useG4 = 0;   // optional (TB_G4=1): neutral for accuracy in our tests, 4x memory
            if (getenv("TB_G4")) useG4 = atoi(getenv("TB_G4"));
            double avail = availableMemory();
            double need = memoryNeed(4.0 * L, sizeof(Real));
            if (useG4 && need < 16e9 && (avail <= 0 || need < 0.5 * avail) && now() < gDeadline) {
                smooth(1, 6);
                switchToG4();
                smooth(1, 6);
                optAlpha();
                smooth(1, 6);
                lnL = fullLnL();
                LOG("G4 mode: lnL %.3f", lnL);
                cutoff = 1e300;
                if (useG4 == 1) {
                    RoundStats rs = doRound(rA, true);
                    int guard = 0;
                    while (rs.applied > 0 && rs.gain >= 0.05 && now() < gDeadline && guard++ < 25) rs = doRound(rA, false);
                }
                writeTree(outPath);
            }
        }
        smooth(2, 8);
        lnL = fullLnL();
        LOG("final lnL %.3f", lnL);
        writeTree(outPath);
    }
};
template <int S_> std::vector<std::pair<int, int>> Eng<S_>::stk;
template <int S_> std::vector<std::pair<int, int>> Eng<S_>::stk2;
template <int S_> std::vector<Real> Eng<S_>::cacheFull;
template <int S_> std::vector<Real> Eng<S_>::cacheHalf;
template <int S_> std::vector<int> Eng<S_>::eid;
template <int S_> size_t Eng<S_>::ptSize = 0;
template <int S_> std::vector<WS> Eng<S_>::tws;
template <int S_> std::vector<char> Eng<S_>::active;
template <int S_> int Eng<S_>::wsDepth = 0;
template <int S_> double Eng<S_>::gAlpha = 1.0;
template <int S_> bool Eng<S_>::confine = false;
template <int S_> std::vector<int> Eng<S_>::ball;
template <int S_> uint64_t Eng<S_>::rngState = 0x9E3779B97F4A7C15ull;

// ---------------------------------------------------------------- input
static bool readFasta(const char* path, std::vector<std::string>& nm, std::vector<std::string>& sq) {
    FILE* f = fopen(path, "rb");
    if (!f) return false;
    std::string data;
    char buf[1 << 16];
    size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0) data.append(buf, n);
    fclose(f);
    size_t i = 0, len = data.size();
    while (i < len) {
        size_t e = data.find('\n', i);
        if (e == std::string::npos) e = len;
        if (e > i && data[i] == '>') {
            size_t j = i + 1;
            while (j < e && data[j] != ' ' && data[j] != '\t' && data[j] != '\r') ++j;
            nm.push_back(data.substr(i + 1, j - i - 1));
            sq.emplace_back();
        } else if (!sq.empty()) {
            std::string& s = sq.back();
            for (size_t j = i; j < e; ++j) {
                char ch = data[j];
                if (ch == ' ' || ch == '\t' || ch == '\r') continue;
                s.push_back((char)toupper((unsigned char)ch));
            }
        }
        i = e + 1;
    }
    return !nm.empty();
}

// ---------------------------------------------------------------- NJ
static void neighborJoin(std::vector<float>& D, int n) {
    // D: n*n symmetric matrix (destroyed). Fills nbv/blv.
    NN = 2 * n - 2;
    nbv.assign((size_t)NN * 3, -1);
    blv.assign((size_t)NN * 3, 0.0);
    std::vector<int> id(n);
    std::vector<double> R(n);
    std::vector<float> Rf(n);
    for (int i = 0; i < n; ++i) id[i] = i;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        double s = 0;
        const float* row = &D[(size_t)i * n];
        for (int j = 0; j < n; ++j) s += row[j];
        R[i] = s;
    }
    auto link = [&](int child, int parent, int pslot, double len) {
        if (len < TMIN) len = TMIN;
        if (len > TMAX) len = TMAX;
        int cs = child < n ? 0 : 2;
        NB(child, cs) = parent; BL(child, cs) = len;
        NB(parent, pslot) = child; BL(parent, pslot) = len;
    };
    int next = n;
    int m = n;
    while (m > 3) {
        for (int i = 0; i < m; ++i) Rf[i] = (float)R[i];
        const float f = (float)(m - 2);
        float bestQ = 3e38f;
        int bi = -1;
#pragma omp parallel
        {
            float lq = 3e38f;
            int li = -1;
#pragma omp for schedule(dynamic, 64) nowait
            for (int i = 1; i < m; ++i) {
                const float* row = &D[(size_t)i * n];
                float mn = 3e38f;
#pragma omp simd reduction(min : mn)
                for (int j = 0; j < i; ++j) {
                    float q = f * row[j] - Rf[j];
                    mn = q < mn ? q : mn;
                }
                mn -= Rf[i];
                if (mn < lq) { lq = mn; li = i; }
            }
#pragma omp critical
            {
                if (li >= 0 && (lq < bestQ || (lq == bestQ && li < bi))) { bestQ = lq; bi = li; }
            }
        }
        int bj = 0;
        {
            const float* row = &D[(size_t)bi * n];
            float mn = 3e38f;
            for (int j = 0; j < bi; ++j) {
                float q = f * row[j] - Rf[j];
                if (q < mn) { mn = q; bj = j; }
            }
        }
        int i = bj, j = bi;   // i < j
        double dij = D[(size_t)i * n + j];
        double li = 0.5 * dij + (R[i] - R[j]) / (2.0 * (m - 2));
        double lj = dij - li;
        int u = next++;
        link(id[i], u, 0, li);
        link(id[j], u, 1, lj);
        // new distances into row/col i
        float* ri = &D[(size_t)i * n];
        float* rj = &D[(size_t)j * n];
        double ru = 0;
        for (int k = 0; k < m; ++k) {
            if (k == i || k == j) continue;
            float dn = 0.5f * (ri[k] + rj[k] - (float)dij);
            if (dn < 0) dn = 0;
            R[k] += (double)dn - ri[k] - rj[k];
            ri[k] = dn;
            D[(size_t)k * n + i] = dn;
            ru += dn;
        }
        ri[i] = 0;
        R[i] = ru;
        id[i] = u;
        // move last into j
        int last = m - 1;
        if (j != last) {
            float* rl = &D[(size_t)last * n];
            for (int k = 0; k < m; ++k) rj[k] = rl[k];
            for (int k = 0; k < m; ++k) D[(size_t)k * n + j] = D[(size_t)k * n + last];
            rj[j] = 0;
            R[j] = R[last];
            id[j] = id[last];
        }
        --m;
    }
    int u = next++;
    double d01 = D[1], d02 = D[2], d12 = D[(size_t)n + 2];
    auto link3 = [&](int child, int pslot, double len) {
        if (len < TMIN) len = TMIN;
        if (len > TMAX) len = TMAX;
        int cs = child < n ? 0 : 2;
        NB(child, cs) = u; BL(child, cs) = len;
        NB(u, pslot) = child; BL(u, pslot) = len;
    };
    link3(id[0], 0, 0.5 * (d01 + d02 - d12));
    link3(id[1], 1, 0.5 * (d01 + d12 - d02));
    link3(id[2], 2, 0.5 * (d02 + d12 - d01));
}

// ---------------------------------------------------------------- optional start tree (development aid)
static bool readStartTree(const char* path) {
    FILE* f = fopen(path, "rb");
    if (!f) return false;
    std::string s;
    char buf[1 << 16];
    size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0) s.append(buf, n);
    fclose(f);
    std::unordered_map<std::string, int> idx;
    for (int i = 0; i < N; ++i) idx[names[i]] = i;
    NN = 2 * N - 2;
    nbv.assign((size_t)NN * 3, -1);
    blv.assign((size_t)NN * 3, 0.0);
    int next = N;
    size_t pos = 0;
    bool okAll = true;
    auto pslot = [&](int v) { return v < N ? 0 : 2; };
    auto connect = [&](int a, int sa, int b, int sb, double len) {
        len = std::min(TMAX, std::max(TMIN, len));
        NB(a, sa) = b; BL(a, sa) = len; NB(b, sb) = a; BL(b, sb) = len;
    };
    struct R { int node; double len; };
    std::vector<std::vector<R>> stack;
    std::vector<R> done;
    // iterative parse
    R last{-1, 0};
    while (pos < s.size() && s[pos] != ';') {
        char ch = s[pos];
        if (ch == '(') { stack.emplace_back(); ++pos; continue; }
        if (ch == ',' ) { ++pos; continue; }
        if (ch == ')' || !(ch == ' ' || ch == '\n' || ch == '\r' || ch == '\t')) {
            int node = -1;
            std::vector<R> kids;
            if (ch == ')') { kids = stack.back(); stack.pop_back(); ++pos; }
            size_t st = pos;
            while (pos < s.size() && !strchr(",():;", s[pos])) ++pos;
            std::string name = s.substr(st, pos - st);
            double len = 0.1;
            if (pos < s.size() && s[pos] == ':') {
                ++pos; size_t st2 = pos;
                while (pos < s.size() && !strchr(",();", s[pos])) ++pos;
                len = atof(s.substr(st2, pos - st2).c_str());
            }
            if (kids.empty()) {
                auto it = idx.find(name);
                if (it == idx.end()) { okAll = false; node = 0; } else node = it->second;
            } else if (stack.empty()) {   // root
                if (kids.size() == 2) connect(kids[0].node, pslot(kids[0].node), kids[1].node, pslot(kids[1].node), kids[0].len + kids[1].len);
                else if (kids.size() == 3) { int u = next++; for (int i = 0; i < 3; ++i) connect(kids[i].node, pslot(kids[i].node), u, i, kids[i].len); }
                else okAll = false;
                node = -2;
            } else {
                if (kids.size() != 2) { okAll = false; }
                int u = next++;
                for (int i = 0; i < 2 && i < (int)kids.size(); ++i) connect(kids[i].node, pslot(kids[i].node), u, i, kids[i].len);
                node = u;
            }
            if (!stack.empty()) stack.back().push_back({node, len});
            last = {node, len};
            continue;
        }
        ++pos;
    }
    return okAll && next == NN;
}

static double availableMemory() {
    double avail = 0;
    FILE* f = fopen("/proc/meminfo", "r");
    if (f) {
        char line[256];
        while (fgets(line, sizeof line, f)) {
            long long kb;
            if (sscanf(line, "MemAvailable: %lld kB", &kb) == 1) { avail = kb * 1024.0; break; }
        }
        fclose(f);
    }
    const char* cg[] = {"/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"};
    for (const char* path : cg) {
        FILE* g = fopen(path, "r");
        if (!g) continue;
        double v = 0;
        if (fscanf(g, "%lf", &v) == 1 && v > 0 && (avail == 0 || v < avail)) avail = v;
        fclose(g);
    }
    if (getenv("TB_MEMGB")) avail = atof(getenv("TB_MEMGB")) * 1e9;
    return avail;
}
static double memoryNeed(double nPat, double realSize) {
    double clvs = 3.0 * (N - 2) * nPat * (S * realSize + 4);
    double caches = 2.0 * (2.0 * N) * GMAX * NCODE * S * realSize;
    double wsp = (double)NT * 20.0 * nPat * S * 8.0;
    return clvs + caches + wsp + 1e8;
}

int main(int argc, char** argv) {
    T0 = now();
    if (argc < 3) { fprintf(stderr, "usage: %s msa.fasta out.nwk [threads]\n", argv[0]); return 2; }
    if (argc >= 2 && !strcmp(argv[1], "--selftest")) {
        // exercise the SIMD / popcount instructions this binary was compiled for
        volatile double a = 1.5;
        volatile unsigned long long b = 0xF0F0F0F0ull;
        VD x = bcD(a), y = x * x + x;
        VR z = bc((Real)a);
        z = z * z + z;
        printf("ok %g %g %d\n", hsum(y), (double)z[0], __builtin_popcountll(b));
        return 0;
    }
    NT = argc > 3 ? atoi(argv[3]) : 1;
    if (NT < 1) NT = 1;
    omp_set_dynamic(0);
    omp_set_num_threads(NT);
    verbose = getenv("TB_VERBOSE") != nullptr;
    if (getenv("TB_RATEPRIOR")) gRatePrior = atoi(getenv("TB_RATEPRIOR")) != 0;
    if (getenv("TB_RLO")) gRateLo = atof(getenv("TB_RLO"));
    if (getenv("TB_RHI")) gRateHi = atof(getenv("TB_RHI"));
#if defined(__SSE2__)
#pragma omp parallel
    {
        _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
        _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
    }
#endif
    THRESH = (Real)std::ldexp(1.0, -SCALE_EXP);
    FACTOR = (Real)std::ldexp(1.0, SCALE_EXP);
    LNF = SCALE_EXP * std::log(2.0);

    std::vector<std::string> seqs;
    if (!readFasta(argv[1], names, seqs)) { fprintf(stderr, "cannot read %s\n", argv[1]); return 2; }
    N = (int)names.size();
    size_t L0 = 0;
    for (auto& s : seqs) L0 = std::max(L0, s.size());
    for (auto& s : seqs) s.resize(L0, '-');
    // alphabet detection
    {
        long long nuc = 0, tot = 0;
        for (int t = 0; t < N; t += std::max(1, N / 200))
            for (char ch : seqs[t]) {
                if (ch == '-' || ch == '?' || ch == '.' || ch == 'X' || ch == '*') continue;
                ++tot;
                if (ch == 'A' || ch == 'C' || ch == 'G' || ch == 'T' || ch == 'U' || ch == 'N') ++nuc;
            }
        S = (tot > 0 && (double)nuc / tot >= 0.9) ? 4 : 20;
    }
    uint8_t cmap[256];
    int GAP;
    if (S == 4) {
        NCODE = 15;
        int mask2code[16];
        mask2code[1] = 0; mask2code[2] = 1; mask2code[4] = 2; mask2code[8] = 3;
        codeMask[0] = 1; codeMask[1] = 2; codeMask[2] = 4; codeMask[3] = 8;
        int nc = 4;
        for (int m = 3; m < 16; ++m)
            if (m != 4 && m != 8) { mask2code[m] = nc; codeMask[nc] = m; ++nc; }
        GAP = mask2code[15];
        for (int i = 0; i < 256; ++i) cmap[i] = (uint8_t)GAP;
        auto setc = [&](char ch, int m) { cmap[(unsigned char)ch] = (uint8_t)mask2code[m]; };
        setc('A', 1); setc('C', 2); setc('G', 4); setc('T', 8); setc('U', 8);
        setc('R', 5); setc('Y', 10); setc('S', 6); setc('W', 9); setc('K', 12); setc('M', 3);
        setc('B', 14); setc('D', 13); setc('H', 11); setc('V', 7);
    } else {
        NCODE = 24;
        const char* aa = "ARNDCQEGHILKMFPSTWYV";
        GAP = 20;
        for (int i = 0; i < 256; ++i) cmap[i] = 20;
        for (int i = 0; i < 20; ++i) { cmap[(unsigned char)aa[i]] = (uint8_t)i; codeMask[i] = 1u << i; }
        codeMask[20] = (1u << 20) - 1;
        codeMask[21] = (1u << 2) | (1u << 3); cmap[(unsigned char)'B'] = 21;
        codeMask[22] = (1u << 5) | (1u << 6); cmap[(unsigned char)'Z'] = 22;
        codeMask[23] = (1u << 9) | (1u << 10); cmap[(unsigned char)'J'] = 23;
    }
    for (auto& s : seqs)
        for (auto& ch : s) ch = (char)cmap[(unsigned char)ch];
    LOG("read %d sequences x %zu columns, %s", N, L0, S == 4 ? "DNA" : "protein");

    if (N < 4) {   // trivial trees
        FILE* f = fopen(argv[2], "w");
        if (!f) return 2;
        fputc('(', f);
        for (int i = 0; i < N; ++i) fprintf(f, "%s%s:0.1", i ? "," : "", names[i].c_str());
        fputs(");\n", f);
        fclose(f);
        return 0;
    }

    // --- model base
    if (S == 4) {
        double cnt[4] = {1, 1, 1, 1};
        for (auto& s : seqs)
            for (unsigned char ch : s) if (ch < 4) cnt[ch] += 1;
        for (int i = 0; i < 4; ++i) freq[i] = cnt[i];
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) exch[i][j] = 1.0;
    } else {
        int idx = 0;
        for (int i = 1; i < 20; ++i)
            for (int j = 0; j < i; ++j) { exch[i][j] = exch[j][i] = LG_EXCH[idx++]; }
        for (int i = 0; i < 20; ++i) { freq[i] = LG_FREQ[i]; exch[i][i] = 0; }
    }

    // --- distances + NJ
    {
        int nb = S == 4 ? 2 : 5;
        size_t words = (L0 + 63) / 64;
        size_t per = (nb + 1) * words;
        std::vector<uint64_t> bits((size_t)N * per, 0);
#pragma omp parallel for schedule(static)
        for (int t = 0; t < N; ++t) {
            uint64_t* b = &bits[(size_t)t * per];
            for (size_t i = 0; i < L0; ++i) {
                unsigned c = (unsigned char)seqs[t][i];
                if ((int)c >= S) continue;
                b[i >> 6] |= 1ull << (i & 63);
                for (int k = 0; k < nb; ++k)
                    if (c >> k & 1) b[(k + 1) * words + (i >> 6)] |= 1ull << (i & 63);
            }
        }
        std::vector<float> D((size_t)N * N, 0.f);
        double njAlpha = S == 4 ? 1.0 : 0.0;
        if (getenv("TB_NJALPHA")) njAlpha = atof(getenv("TB_NJALPHA"));
#pragma omp parallel for schedule(dynamic, 8)
        for (int i = 1; i < N; ++i) {
            const uint64_t* a = &bits[(size_t)i * per];
            for (int j = 0; j < i; ++j) {
                const uint64_t* b = &bits[(size_t)j * per];
                long long nv = 0, nd = 0;
                for (size_t w = 0; w < words; ++w) {
                    uint64_t m = a[w] & b[w];
                    uint64_t d = 0;
                    for (int k = 1; k <= nb; ++k) d |= a[k * words + w] ^ b[k * words + w];
                    nv += __builtin_popcountll(m);
                    nd += __builtin_popcountll(d & m);
                }
                double dist;
                if (nv == 0) dist = 3.0;
                else {
                    double p = (double)nd / nv;
                    if (S == 4) {
                        double x = 1 - 4 * p / 3;
                        if (x < 0.02) x = 0.02;
                        dist = njAlpha > 0 ? 0.75 * njAlpha * (std::pow(x, -1.0 / njAlpha) - 1) : -0.75 * std::log(x);
                    } else {
                        double x = 1 - p - 0.2 * p * p;
                        if (x < 0.01) x = 0.01;
                        dist = njAlpha > 0 ? njAlpha * (std::pow(x, -1.0 / njAlpha) - 1) : -std::log(x);
                    }
                    if (dist > 6.0) dist = 6.0;
                }
                D[(size_t)i * N + j] = (float)dist;
                D[(size_t)j * N + i] = (float)dist;
            }
        }
        LOG("distances done");
        neighborJoin(D, N);
        LOG("NJ done");
    }
    if (getenv("TB_START")) {
        if (!readStartTree(getenv("TB_START"))) { fprintf(stderr, "bad start tree\n"); return 2; }
        LOG("start tree read from %s", getenv("TB_START"));
    }

    // --- pattern compression
    {
        std::vector<uint64_t> h1(L0, 1469598103934665603ull), h2(L0, 0x9E3779B97F4A7C15ull);
        std::vector<char> any(L0, 0);
        for (int t = 0; t < N; ++t) {
            const std::string& s = seqs[t];
            for (size_t i = 0; i < L0; ++i) {
                uint64_t c = (unsigned char)s[i];
                h1[i] = (h1[i] ^ c) * 1099511628211ull;
                h2[i] = (h2[i] + c + 1) * 0xD6E8FEB86659FD93ull;
                h2[i] ^= h2[i] >> 29;
                if ((int)c != GAP) any[i] = 1;
            }
        }
        struct KH { size_t operator()(const std::pair<uint64_t, uint64_t>& k) const { return (size_t)(k.first ^ (k.second * 31)); } };
        std::unordered_map<std::pair<uint64_t, uint64_t>, int, KH> mp;
        std::vector<size_t> rep;
        std::vector<int> pat(L0, -1);
        for (size_t i = 0; i < L0; ++i) {
            if (!any[i]) continue;
            auto key = std::make_pair(h1[i], h2[i]);
            auto it = mp.find(key);
            if (it == mp.end()) {
                mp.emplace(key, (int)rep.size());
                pat[i] = (int)rep.size();
                rep.push_back(i);
                wt.push_back(1.0);
            } else { pat[i] = it->second; wt[it->second] += 1.0; }
        }
        L = (int)rep.size();
        if (L == 0) { fprintf(stderr, "empty alignment\n"); return 2; }
        // memory safeguard: switch to single precision, then subsample columns if still too large
        {
            double avail = availableMemory();
            if (avail > 0) {
#ifndef USE_FLOAT
                if (memoryNeed(L, 8) > 0.6 * avail || memoryNeed(L, 8) > 10e9) {
                    std::string alt = std::string(argv[0]) + "_f32";
                    if (access(alt.c_str(), X_OK) == 0) {
                        LOG("large problem (%.1f GB needed, %.1f GB available): switching to single precision",
                            memoryNeed(L, 8) / 1e9, avail / 1e9);
                        execv(alt.c_str(), argv);
                    }
                }
#endif
                double need = memoryNeed(L, sizeof(Real));
                if (need > 0.8 * avail) {
                    int keep = std::max(100, (int)(L * 0.8 * avail / need));
                    if (keep < L) {
                        fprintf(stderr, "warning: not enough memory, using %d of %d site patterns\n", keep, L);
                        std::vector<size_t> rep2;
                        std::vector<double> wt2;
                        for (int i = 0; i < keep; ++i) {
                            size_t j = (size_t)((double)i * L / keep);
                            rep2.push_back(rep[j]); wt2.push_back(wt[j]);
                        }
                        rep.swap(rep2); wt.swap(wt2);
                        L = keep;
                    }
                }
            }
        }
        tipc.resize((size_t)N * L);
        for (int t = 0; t < N; ++t) {
            for (int s = 0; s < L; ++s) tipc[(size_t)t * L + s] = (uint8_t)seqs[t][rep[s]];
            std::string().swap(seqs[t]);
        }
        LOG("%d patterns from %zu columns", L, L0);
    }

    double budget = N <= 2500 ? 45 * 60.0 : 4 * 3600.0;
    if (getenv("TB_BUDGET")) budget = atof(getenv("TB_BUDGET"));
    if (S == 4) Eng<4>::run(argv[2], budget);
    else Eng<20>::run(argv[2], budget);
    LOG("done");
    return 0;
}
