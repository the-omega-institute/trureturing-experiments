// Proof pass for the branch-and-bound certificate (rigorous floating point, IEEE double, round to nearest).
// For one leaf box and one affine function s(w) = L.w - c0 this checks, at every one of the 2^20 vertices w,
// that the 20x20 matrix  D3(K(w)) + s(w) I - SHIFT I  passes a floating LDL^T with all pivots > 0.
//
// Error budget (all quantities bounded by the caller): entries of K(w) are sums of at most 5 numbers of size <= 1,
// diagonal entries of D3 are sums of 3 of them plus s(w).  With |s(w)| <= SMAX the total error of the computed matrix
// is far below 1e-11 in norm, and Rump's theorem (floating Cholesky runs to completion => lambda_min(A) >
// -gamma_{n+1}/(1-gamma_{n+1}) tr A) costs below 1e-11 as well.  SHIFT = 1e-8 dominates both, so "all pivots > 0"
// proves  f(w) + s(w) > 0  for the exact real numbers.
// Compile WITHOUT -ffast-math.
#include <cmath>
#include <cstdint>
#include <cstring>
#ifdef _OPENMP
#include <omp.h>
#endif
typedef double v8 __attribute__((vector_size(64)));
// layout: D3 entries given as list (row>=col, sign, index of upper entry of K)
extern "C" int64_t verify_box(const double *TK2, const double *lo, const double *hi, const double *L, double c0, double shift,
                              const int *rows, const int *cols, const int *ent, const double *sgn, int nent,
                              int nthreads, double *minpiv, double *smax) {
#ifdef _OPENMP
    omp_set_num_threads(nthreads);
#endif
    int64_t fail = 0; double mp = 1e300, sm = 0;
    #pragma omp parallel for schedule(dynamic, 4) reduction(+:fail) reduction(min:mp) reduction(max:sm)
    for (int64_t hb = 0; hb < 1024; ++hb) {
        double base[21], s0 = -c0; int n = 0;
        for (int a = 0; a < 6; ++a) for (int b = a; b < 6; ++b) base[n++] = (a == b) ? 2.0 : 0.0;
        for (int m = 10; m < 20; ++m) { double e = ((hb >> (m - 10)) & 1) ? hi[m] : lo[m]; s0 += L[m] * e; for (int k = 0; k < 21; ++k) base[k] += e * TK2[21 * m + k]; }
        v8 low[21], sl;
        for (int l = 0; l < 8; ++l) { double x = 0; for (int m = 0; m < 3; ++m) x += (((l >> m) & 1) ? hi[m] : lo[m]) * L[m]; sl[l] = x; }
        for (int k = 0; k < 21; ++k) for (int l = 0; l < 8; ++l) {
            double x = 0; for (int m = 0; m < 3; ++m) x += (((l >> m) & 1) ? hi[m] : lo[m]) * TK2[21 * m + k];
            low[k][l] = x;
        }
        for (int64_t lb = 0; lb < 128; ++lb) {
            double v[21], s1 = s0;
            for (int k = 0; k < 21; ++k) v[k] = base[k];
            for (int m = 3; m < 10; ++m) { double e = ((lb >> (m - 3)) & 1) ? hi[m] : lo[m]; s1 += L[m] * e; for (int k = 0; k < 21; ++k) v[k] += e * TK2[21 * m + k]; }
            v8 U[21]; for (int k = 0; k < 21; ++k) U[k] = 0.5 * (v[k] + low[k]);
            v8 s = s1 + sl;
            v8 A[20][20];
            std::memset(A, 0, sizeof A);
            for (int q = 0; q < nent; ++q) A[rows[q]][cols[q]] += sgn[q] * U[ent[q]];
            for (int i = 0; i < 20; ++i) A[i][i] += s - shift;
            v8 mnp = v8{} + 1e300;
            for (int k = 0; k < 20; ++k) {
                v8 d = A[k][k];
                mnp = d < mnp ? d : mnp;                       // a NaN pivot is caught below through the final test
                v8 inv = 1.0 / d;
                for (int i = k + 1; i < 20; ++i) {
                    v8 f = A[i][k] * inv;
                    for (int j = k + 1; j <= i; ++j) A[i][j] -= f * A[j][k];
                }
            }
            for (int l = 0; l < 8; ++l) {
                if (!(mnp[l] > 0) || !std::isfinite(A[19][19][l])) ++fail;
                if (mnp[l] < mp) mp = mnp[l];
                double as = std::fabs(s[l]); if (as > sm) sm = as;
            }
        }
    }
    *minpiv = mp; *smax = sm;
    return fail;
}
