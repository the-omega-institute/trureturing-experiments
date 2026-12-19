/* Interval primitives (outward rounding under FE_UPWARD).  Taken from round128/r13/base_from_r12.inc
   (primitive part only) plus a few helpers.  Build with -frounding-math -ffp-contract=off. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <time.h>
#pragma STDC FENV_ACCESS ON

typedef struct { double lo, hi; } I;
static inline I mk(double a, double b) { I r = {a, b}; return r; }
static inline I pt(double a) { I r = {a, a}; return r; }
static inline I add(I a, I b) { return mk(-((-a.lo) - b.lo), a.hi + b.hi); }
static inline I sub(I a, I b) { return mk(-(b.hi - a.lo), a.hi - b.lo); }
static inline I neg(I a) { return mk(-a.hi, -a.lo); }
static inline double mdn(double x, double y) { return -((-x) * y); }
static inline I mul(I a, I b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double q1 = mdn(a.lo, b.lo), q2 = mdn(a.lo, b.hi), q3 = mdn(a.hi, b.lo), q4 = mdn(a.hi, b.hi);
    if (isnan(p1) || isnan(p2) || isnan(p3) || isnan(p4) || isnan(q1) || isnan(q2) || isnan(q3) || isnan(q4))
        return mk(-INFINITY, INFINITY);
    double hi = fmax(fmax(p1, p2), fmax(p3, p4));
    double lo = fmin(fmin(q1, q2), fmin(q3, q4));
    return mk(lo, hi);
}
static inline I sq(I a) {
    if (a.lo >= 0) return mk(mdn(a.lo, a.lo), a.hi * a.hi);
    if (a.hi <= 0) return mk(mdn(a.hi, a.hi), a.lo * a.lo);
    double m = fmax(-a.lo, a.hi); return mk(0.0, m * m);
}
static inline I dv(I a, I b) {
    if (!(b.lo > 0 || b.hi < 0)) return mk(-INFINITY, INFINITY);
    double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
    double q1 = -((-a.lo) / b.lo), q2 = -((-a.lo) / b.hi), q3 = -((-a.hi) / b.lo), q4 = -((-a.hi) / b.hi);
    if (isnan(p1) || isnan(p2) || isnan(p3) || isnan(p4) || isnan(q1) || isnan(q2) || isnan(q3) || isnan(q4))
        return mk(-INFINITY, INFINITY);
    return mk(fmin(fmin(q1, q2), fmin(q3, q4)), fmax(fmax(p1, p2), fmax(p3, p4)));
}
static inline I sqrtnn(I a) {   /* sqrt of a quantity whose true value is >= 0 */
    double lo = a.lo > 0 ? a.lo : 0.0;
    if (!(a.hi >= 0)) return mk(NAN, NAN);
    double s1 = sqrt(lo), s2 = sqrt(a.hi);
    double l = nextafter(s1, -INFINITY); if (l < 0) l = 0;
    return mk(lo == 0 ? 0.0 : l, nextafter(s2, INFINITY));
}
static inline I absI(I a) {
    if (a.lo >= 0) return a;
    if (a.hi <= 0) return neg(a);
    return mk(0.0, fmax(-a.lo, a.hi));
}
static inline I clamp0(I a) { return mk(a.lo > 0 ? a.lo : 0.0, a.hi); }
static inline I scal(double k, I a) { return mul(pt(k), a); }
static I frac(long p, long q) { return dv(pt((double)p), pt((double)q)); }
static inline I imax0(I a) { return mk(a.lo > 0 ? a.lo : 0.0, a.hi > 0 ? a.hi : 0.0); }
static inline double nz(double z) { return isnan(z) ? -INFINITY : z; }
/* --- helpers added here --- */
static inline I hull(I a, I b) { return mk(fmin(a.lo, b.lo), fmax(a.hi, b.hi)); }
static inline I imin(I a, I b) { return mk(fmin(a.lo, b.lo), fmin(a.hi, b.hi)); }
static inline I imaxI(I a, I b) { return mk(fmax(a.lo, b.lo), fmax(a.hi, b.hi)); }
static inline I cube(I a) { /* monotone */
    I s = sq(a);
    if (a.lo >= 0) return mul(s, a);
    if (a.hi <= 0) return neg(mul(s, neg(a)));
    double t = -a.lo; double t3 = t * t * t; /* rounded up */
    return mk(-t3, a.hi * a.hi * a.hi);
}
/* a / s where every true s is > 0 and s.lo may be 0 */
static inline I divpos(I a, I s) {
    if (s.lo > 0) return dv(a, s);
    if (!(s.hi > 0)) return mk(-INFINITY, INFINITY);
    if (a.lo >= 0) { double l = -((-a.lo) / s.hi); if (isnan(l)) l = 0; if (l < 0) l = 0; return mk(l, INFINITY); }
    if (a.hi <= 0) { double h = a.hi / s.hi; if (isnan(h)) h = 0; if (h > 0) h = 0; return mk(-INFINITY, h); }
    return mk(-INFINITY, INFINITY);
}
/* product of a nonnegative-valued quantity with possibly infinite upper end and b; guards 0*inf */
static inline I mulnn(I a, I b) {
    if (a.lo >= 0 && b.lo >= 0) {
        double lo = mdn(a.lo, b.lo); if (isnan(lo)) lo = 0;
        double hi = a.hi * b.hi; if (isnan(hi)) hi = INFINITY;
        return mk(lo, hi);
    }
    return mul(a, b);
}
