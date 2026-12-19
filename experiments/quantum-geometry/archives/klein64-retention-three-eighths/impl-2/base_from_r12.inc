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
    /* r16 fast path (not in r12): both operands nonnegative and finite -> same result as the general case */
    if (a.lo >= 0 && b.lo >= 0 && a.hi < INFINITY && b.hi < INFINITY) return mk(mdn(a.lo, b.lo), a.hi * b.hi);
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

/* constants */
static I S23, S6, ONE3, TWO3, FOUR3, EIGHT3, R6, C422, S3H, F34;
static I BETA, KK, RHO0, LAM, INVBETA, KOVB, KC, THS, THSB, T3, T4, S5c, S6c, LIN8;
static int KPMODE = 2, MIX = 1, KIND = 0;
static double MARG = 0.0;

static I kpof(I c) {
    if (KPMODE == 2) return c;
    if (KPMODE == 1) return dv(scal(4, c), add(pt(1), scal(3, c)));
    return pt(1);
}

/* W(c) = r_Q(c) - 4 */
static I Wof(I c) {
    I c2 = sq(c);
    I A = sub(pt(12), scal(21, c2)), B = sub(pt(48), scal(30, c2));
    I disc = add(sq(B), mul(scal(36, c2), A));
    I r = dv(add(B, sqrtnn(disc)), scal(2, A));
    return sub(r, pt(4));
}
/* eta_max(c) = W (1+uB)/(4+W-ths/beta), uB = c^2 (4+W) */
static I etamaxof(I c, I W) {
    I uB = mul(sq(c), add(pt(4), W));
    return dv(mul(W, add(pt(1), uB)), sub(add(pt(4), W), THSB));
}

typedef struct { I a, u, up1, sig, CQ, KQ, den, p, r, Ybh2, A2m, om2h, eh, BL; } Com;

/* (icert7, unchanged except that KC is now 1+t3) */
static Com common(I c, I l, I x, I m, I yt, I th, I nuo) {
    Com o;
    I a = add(l, pt(1));
    I u = scal(4, sq(x));
    I up1 = add(add(u, pt(1)), nuo);   /* nu = nu_r + nuo */
    I sig = mul(RHO0, up1);
    I c2 = sq(c);
    I eps = sub(pt(1), c);
    I th2 = sq(th);
    I om2h = clamp0(scal(0.5, sub(pt(1), th2)));
    I omh = sqrtnn(om2h);
    I yt2 = sq(yt);
    I om2 = mul(yt2, om2h);
    I s = add(add(a, pt(1)), scal(3, m));
    I r2 = add(sq(s), om2);
    I r = sqrtnn(r2);
    I zT = add(add(scal(2, mul(a, m)), scal(2, sq(m))), sq(x));
    I eh = sub(scal(0.5, om2h), scal(0.25, th2));
    I zE = add(zT, mul(ONE3, mul(yt2, eh)));
    I B = scal(2, add(a, m));
    I hh = dv(mul(omh, sub(mul(B, sub(sq(s), om2)), scal(4, mul(zE, s)))), r2);
    I kh = dv(mul(mul(yt, om2h), sub(scal(4, zE), scal(2, mul(s, B)))), r2);
    I pM = dv(sub(add(scal(3, mul(zE, sq(s))), scal(2, mul(mul(B, s), om2))), mul(zE, om2)), r2);
    I A2m = scal(2, sub(a, m));
    I Y1 = add(add(scal(2, sq(hh)), mul(TWO3, sq(kh))), mul(sq(A2m), th2));
    Y1 = add(Y1, dv(mul(mul(mul(EIGHT3, A2m), mul(S23, th)), mul(mul(yt, om2h), absI(pM))), r2));
    I f1 = add(mul(S23, om2h), dv(th2, S6));
    I N2h = mul(yt, sqrtnn(add(mul(FOUR3, mul(th2, om2h)), sq(f1))));
    I Ybh = add(sqrtnn(clamp0(Y1)), N2h);
    I p = mul(mul(BETA, sub(pt(1), c2)), up1);
    I q0e = mul(KC, mul(mul(mul(mul(KK, mul(c2, c)), x), r), sq(eps)));
    I den = sub(p, q0e);
    I KQ = sub(sq(B), sq(x));
    I CQ = add(sub(pt(1), mul(sig, BETA)), dv(mul(mul(BETA, c2), KQ), up1));
    I BL = sub(sub(add(pt(2), l), INVBETA), dv(mul(c2, KQ), up1));
    o.a = a; o.u = u; o.up1 = up1; o.sig = sig; o.CQ = CQ; o.KQ = KQ; o.den = den; o.p = p; o.r = r;
    o.Ybh2 = sq(Ybh); o.A2m = A2m; o.om2h = om2h; o.eh = eh; o.BL = BL;
    return o;
}
static I cre_unit(I c, Com *o) {
    I c3 = mul(sq(c), c);
    return mul(KC, dv(mul(mul(mul(c3, o->r), o->Ybh2), o->p), mul(o->den, sq(o->up1))));
}
static I Hb2(I a, I x, I m, I yt, I th, I om2h, I eh) {
    I th2 = sq(th);
    I t1 = neg(mul(add(add(scal(20, mul(a, m)), scal(4, sq(m))), sq(x)), th2));
    I t2 = mul(sub(add(scal(8, mul(a, m)), scal(8, sq(m))), scal(6, sq(x))), om2h);
    I t3 = neg(mul(mul(add(scal(12, a), scal(4, m)), S23), mul(mul(th, yt), om2h)));
    I t4 = neg(dv(mul(scal(4, sub(a, m)), mul(mul(th2, th), yt)), S6));
    I t5 = mul(FOUR3, mul(sq(yt), sq(eh)));
    return add(add(add(add(t1, t2), t3), t4), t5);
}
