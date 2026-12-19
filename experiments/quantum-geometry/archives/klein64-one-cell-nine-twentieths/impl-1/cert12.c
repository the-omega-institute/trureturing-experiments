/* s12: interval-arithmetic certificate for the one-beat lemma of PROOF.md (single potential
 *   U = L + b(x) Q - st,   st = k c^2 x min(yt^2, ell^2 x^2),   b piecewise linear in x (constant beyond the last knot),
 * notation of J.5.23: x = x-breve, yt = y-tilde, th = theta_perp, w = 1 + L/4, nu = 1 + 4x^2, vp = w + 1 + 3m,
 * rho = |r|^2 = yt^2 (1 - th^2)/2, R = ||R_perp|| = th yt, p^2 = vp^2 + rho).
 * Requirement on every window point (W1)-(W5), x > 0, U > 0:  E = nu U' - g nu U >= 0, through
 *   E >= L AL + C Q + g nu st + dam,   dam >= max(D1, D2, D3)                                   (PROOF.md section 4)
 * Regions (J.5.23): R1 |m| <= x, yt <= ell x  (vars c, L, xh = x/c, s = m/x, psi = yt/x, th; scale c^2 x yt^2)
 *                   R2 yt >= ell x            (vars c, L, yh = yt/c, xi = x/yt, mh = m/c, th; scale yt^2)
 *                   R3 |m| > x, yt < ell x    (vars c, L, xh, mh, psi, th; scale yt^2)
 *                   START                     (vars c, L0)
 * Rounding: FE_UPWARD throughout, lower ends as -((-a) op b); sqrt widened by one ulp on each side.
 * Build: gcc -O2 -frounding-math -ffp-contract=off -o cert12 cert12.c -lm
 * Usage: ./cert12 R1|R2|R3|START design.txt clo_n clo_d chi_n chi_d [maxdepth [tlimit_s]]
 *        ./cert12 P<R1|R2|R3> design.txt      (point mode: reads c L x m yt th per line, prints the pieces)
 * design.txt: "k num den", "g num den", "ell num den", "knots n", then n lines "xnum xden bnum bden".
 * Env: CERT_PART="dim k n" (piece k of n of the initial box along dim), CERT_NU (u pieces of D3, default 12).
 */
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
static inline double ddn(double x, double y) { return -((-x) / y); }
static inline I mul(I a, I b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double q1 = mdn(a.lo, b.lo), q2 = mdn(a.lo, b.hi), q3 = mdn(a.hi, b.lo), q4 = mdn(a.hi, b.hi);
    if (isnan(p1) || isnan(p2) || isnan(p3) || isnan(p4) || isnan(q1) || isnan(q2) || isnan(q3) || isnan(q4))
        return mk(-INFINITY, INFINITY);
    return mk(fmin(fmin(q1, q2), fmin(q3, q4)), fmax(fmax(p1, p2), fmax(p3, p4)));
}
static inline I sq(I a) {
    if (a.lo >= 0) return mk(mdn(a.lo, a.lo), a.hi * a.hi);
    if (a.hi <= 0) return mk(mdn(a.hi, a.hi), a.lo * a.lo);
    double m = fmax(-a.lo, a.hi); return mk(0.0, m * m);
}
static inline I dv(I a, I b) {
    if (!(b.lo > 0 || b.hi < 0)) return mk(-INFINITY, INFINITY);
    double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
    double q1 = ddn(a.lo, b.lo), q2 = ddn(a.lo, b.hi), q3 = ddn(a.hi, b.lo), q4 = ddn(a.hi, b.hi);
    if (isnan(p1) || isnan(p2) || isnan(p3) || isnan(p4) || isnan(q1) || isnan(q2) || isnan(q3) || isnan(q4))
        return mk(-INFINITY, INFINITY);
    return mk(fmin(fmin(q1, q2), fmin(q3, q4)), fmax(fmax(p1, p2), fmax(p3, p4)));
}
/* lower bound of n/d where the true d is > 0 */
static inline double ratlo(I n, I d) {
    if (isnan(n.lo) || isnan(d.lo) || isnan(d.hi)) return -INFINITY;
    if (n.lo >= 0) { if (d.hi <= 0 || isinf(d.hi)) return 0.0; return ddn(n.lo, d.hi); }
    if (d.lo <= 0) return -INFINITY;
    return ddn(n.lo, d.lo);
}
static inline I sqrtnn(I a) {
    double lo = a.lo > 0 ? a.lo : 0.0;
    if (!(a.hi >= 0)) return mk(NAN, NAN);
    double s1 = sqrt(lo), s2 = sqrt(a.hi);
    double l = nextafter(s1, -INFINITY); if (l < 0) l = 0;
    return mk(lo == 0 ? 0.0 : l, nextafter(s2, INFINITY));
}
static inline I absI(I a) { if (a.lo >= 0) return a; if (a.hi <= 0) return neg(a); return mk(0.0, fmax(-a.lo, a.hi)); }
static inline I clamp0(I a) { return mk(a.lo > 0 ? a.lo : 0.0, a.hi > 0 ? a.hi : 0.0); }
static inline I scal(double k, I a) { return mul(pt(k), a); }
static inline I hull(I a, I b) { return mk(fmin(a.lo, b.lo), fmax(a.hi, b.hi)); }
static inline I meet(I a, I b) { return mk(fmax(a.lo, b.lo), fmin(a.hi, b.hi)); }
static I frac(long p, long q) { return dv(pt((double)p), pt((double)q)); }
static inline double lsum(double a, double b) { return -((-a) - b); }   /* lower bound of a + b */

static I S23, S6, S3, ONE3, TWO3, FOUR3, EIGHT3;
static I KK, GG, ELL, ELL2;
static int NK; static I XS[32], BS[32], SL[32];

/* b over an interval of x >= 0 (piecewise linear through the knots, constant bs[NK-1] beyond xs[NK-1]) */
static I bPL(I X) {
    if (isnan(X.lo) || isnan(X.hi)) return mk(-INFINITY, INFINITY);
    double xl = fmax(X.lo, 0.0), xh = X.hi;
    if (xh < xl) xh = xl;
    I r = mk(INFINITY, -INFINITY);
    for (int i = 0; i + 1 < NK; i++) {
        double a = fmax(xl, XS[i].lo), b = fmin(xh, XS[i + 1].hi);
        if (a > b) continue;
        I v = add(BS[i], mul(SL[i], sub(mk(a, b), XS[i])));
        r = hull(r, v);
    }
    if (xh >= XS[NK - 1].lo) r = hull(r, BS[NK - 1]);
    return r;
}

/* L_Q(c) = r_Q(c) - 4 */
static I Wof(I c) {
    I c2 = sq(c);
    I A = sub(pt(12), scal(21, c2)), B = sub(pt(48), scal(30, c2));
    I disc = add(sq(B), mul(scal(36, c2), A));
    return sub(dv(add(B, sqrtnn(disc)), scal(2, A)), pt(4));
}

/* admissible mu-hat set of an eigenvalue of R_perp/(sqrt(2/3) R) when the smallest one is >= ulo:
 * [ulo, gm] U [gp, 1], gm/gp = (-ulo -+ sqrt3 sqrt(1 - ulo^2))/2; returns 0 if no admissible spectrum (ulo > -1/2) */
static int admset(double ulo, double *a1, double *b1, double *a2, double *b2) {
    if (!(ulo > -1.0)) { *a1 = -1; *b1 = 1; *a2 = 1; *b2 = 1; return 1; }
    if (ulo > -0.5) return 0;
    I u = pt(ulo);
    I sr = mul(S3, sqrtnn(sub(pt(1), sq(u))));
    I gm = scal(0.5, sub(neg(u), sr)), gp = scal(0.5, add(neg(u), sr));
    *a1 = ulo; *b1 = gm.hi; *a2 = gp.lo; *b2 = 1.0;
    if (*b1 > *a2) { *b1 = 1.0; *a2 = 1.0; }
    return 1;
}
/* lower bound of min over the admissible u of A1 u + A2 u^2 + A3 (4u^3 - 3u) */
static double bracemin(I A1, I A2, I A3, double ulo) {
    double a1, b1, a2, b2;
    if (!admset(ulo, &a1, &b1, &a2, &b2)) return INFINITY;
    double best = INFINITY;
    double seg[2][2] = {{a1, b1}, {a2, b2}};
    for (int s = 0; s < 2; s++) {
        double lo = seg[s][0], hi = seg[s][1];
        if (hi < lo) continue;
        int n = 16;
        for (int k = 0; k < n; k++) {
            double e0 = k == 0 ? lo : lo + (hi - lo) * k / n, e1 = k + 1 == n ? hi : lo + (hi - lo) * (k + 1) / n;
            if (e1 < e0) e1 = e0;
            I C = mk(e0, e1);
            I v = add(add(mul(A1, C), mul(A2, sq(C))), mul(A3, sub(scal(4, mul(sq(C), C)), scal(3, C))));
            if (isnan(v.lo)) return -INFINITY;
            if (v.lo < best) best = v.lo;
        }
    }
    return best;
}

/* ------------------------------------------------------------------------------------------------------------- */
static int KIND;   /* 0 R1, 1 R2, 2 R3 */
static int VERB = 0;
static int NU = 12;
static long long PROG = 0;
static double HINTC[6]; static double HINTV;   /* split hint: smear of the worst centered form */
typedef struct {
    I c, L, w, x, m, y, th, Q, nu, vp, rho, R, p, p2, b, b1, x1, FQ, Pm, AL, C, aG, aY, den, st, a0, c2, eps, om2h, Y, Cap;
    I scl, ps;     /* scale; psi = yt/x (R1, R3) */
    double Qn;     /* lower bound of Q/yt^2 (R2, R3) */
    I v[6];        /* region variables of the box */
    double Klo_s;  /* lower bound of K / yt^2 (R2, R3) or K / (x yt^2) (R1) */
    double Klo_u;  /* lower bound of K (unscaled), for D2 */
} St;

/* vertex values (r along the eigenvector with eigenvalue mu) */
static void vertex(St *s, I mu, I *Kv, I *Z2, I *zv) {
    I w = s->w, x = s->x, m = s->m, r2 = s->rho, R2 = sq(s->R), vp = s->vp, p2 = s->p2;
    I trR3 = sub(scal(3, mul(sq(mu), mu)), mul(scal(1.5, R2), mu));
    I k1 = neg(mul(add(add(scal(20, mul(w, m)), scal(4, sq(m))), sq(x)), R2));
    I k2 = mul(sub(add(scal(8, mul(w, m)), scal(8, sq(m))), scal(6, sq(x))), r2);
    I k3 = mul(r2, add(mul(add(scal(12, w), scal(4, m)), mu), scal(4, sq(mu))));
    I k4 = mul(scal(4, sub(w, m)), trR3);
    I k5 = sq(sub(r2, scal(0.5, R2)));
    *Kv = add(add(add(k1, k2), add(k3, k4)), k5);
    *Z2 = add(add(add(mul(s->FQ, s->Q), s->Pm), *Kv), mul(scal(12, sq(x)), p2));
    I zh = add(add(add(scal(2, mul(w, m)), scal(2, sq(m))), sq(x)), mul(ONE3, sub(scal(0.5, r2), scal(0.25, R2))));
    I t1 = scal(3, mul(zh, sq(vp)));
    I t2 = mul(scal(2, mul(vp, add(add(scal(2, w), scal(2, m)), mu))), r2);
    I t3 = mul(r2, add(add(add(neg(zh), mul(scal(2, sub(w, m)), mu)), mul(TWO3, r2)), sub(sq(mu), mul(ONE3, R2))));
    *zv = dv(add(add(t1, t2), t3), p2);
}

/* min over t in simplex with sum t_i g_i <= a0 of sum t_i f_i (float, points); returns value, sets t */
static double lp3(const double *f, const double *g, double a0, double *t) {
    double best = INFINITY;
    for (int i = 0; i < 3; i++) {
        if (g[i] <= a0 && f[i] < best) { best = f[i]; t[0] = t[1] = t[2] = 0; t[i] = 1; }
        for (int j = 0; j < 3; j++) {
            if (i == j || !(g[i] < a0 && g[j] > a0) || !isfinite(g[j])) continue;
            double s = (g[j] - a0) / (g[j] - g[i]);
            double v = s * f[i] + (1 - s) * f[j];
            if (v < best) { best = v; t[0] = t[1] = t[2] = 0; t[i] = s; t[j] = 1 - s; }
        }
    }
    return best;
}
/* dual multiplier for the float LP solution (0 if the memory constraint is slack) */
static double lpdual(const double *f, const double *g, double a0, const double *t) {
    int nz = 0, ii[3];
    for (int i = 0; i < 3; i++) if (t[i] > 0) ii[nz++] = i;
    if (nz != 2) return 0.0;
    int i = ii[0], j = ii[1];
    if (g[i] == g[j]) return 0.0;
    double lam = (f[i] - f[j]) / (g[j] - g[i]);
    return lam > 0 ? lam : 0.0;
}

static double mid(I a) { return 0.5 * (a.lo + a.hi); }
/* ---------- first-order forms (forward differentiation with interval coefficients) for the centered form of D3 ---------- */
#define ND 6
typedef struct { I v; I g[ND]; } D;
static D Dc(I a) { D r; r.v = a; for (int j = 0; j < ND; j++) r.g[j] = pt(0); return r; }
static D Dvar(I a, int k) { D r = Dc(a); r.g[k] = pt(1); return r; }
static D Dadd(D a, D b) { D r; r.v = add(a.v, b.v); for (int j = 0; j < ND; j++) r.g[j] = add(a.g[j], b.g[j]); return r; }
static D Dsub(D a, D b) { D r; r.v = sub(a.v, b.v); for (int j = 0; j < ND; j++) r.g[j] = sub(a.g[j], b.g[j]); return r; }
static D Dneg(D a) { D r; r.v = neg(a.v); for (int j = 0; j < ND; j++) r.g[j] = neg(a.g[j]); return r; }
static D Dscal(double k, D a) { D r; r.v = scal(k, a.v); for (int j = 0; j < ND; j++) r.g[j] = scal(k, a.g[j]); return r; }
static D DscalI(I k, D a) { D r; r.v = mul(k, a.v); for (int j = 0; j < ND; j++) r.g[j] = mul(k, a.g[j]); return r; }
static D Dmul(D a, D b) { D r; r.v = mul(a.v, b.v); for (int j = 0; j < ND; j++) r.g[j] = add(mul(a.v, b.g[j]), mul(b.v, a.g[j])); return r; }
static D Dsq(D a) { D r; r.v = sq(a.v); I t = scal(2, a.v); for (int j = 0; j < ND; j++) r.g[j] = mul(t, a.g[j]); return r; }
static D Ddv(D a, D b) { D r; r.v = dv(a.v, b.v); for (int j = 0; j < ND; j++) r.g[j] = dv(sub(a.g[j], mul(r.v, b.g[j])), b.v); return r; }
static D Dsqrt(D a) { D r; r.v = sqrtnn(a.v); I t = scal(2, r.v); for (int j = 0; j < ND; j++) r.g[j] = dv(a.g[j], t); return r; }
static D Dadd1(double k, D a) { D r = a; r.v = add(pt(k), a.v); return r; }
/* b: value bPL, generalized derivative in the hull of the slopes of the pieces met (0 beyond the last knot) */
static D DbPL(D X) {
    D r; r.v = bPL(X.v);
    double xl = fmax(X.v.lo, 0.0), xh = fmax(X.v.hi, xl);
    I sl = mk(INFINITY, -INFINITY);
    for (int i = 0; i + 1 < NK; i++) { if (fmax(xl, XS[i].lo) <= fmin(xh, XS[i + 1].hi)) sl = hull(sl, SL[i]); }
    if (xh >= XS[NK - 1].lo) sl = hull(sl, pt(0.0));
    for (int j = 0; j < ND; j++) r.g[j] = mul(sl, X.g[j]);
    return r;
}
/* D3 pieces of one u piece as first-order forms: h_i = F0 + F1 mu_i + F2 mu_i^2 (Cre route, given z0) and
   hc_i = b1 c^2/nu (Kc + kq1 mu_i + kq2 mu_i^2) (Cap route, before - Cap); variables are the region variables */
static double LAMR = 0.0;   /* lam >= 0 of the rest term of D3 (set per box in evalbox) */
static void d3dual(const I *v, I U, double z0, int withgrad, D *h, D *hc, D *Cap, int *denok, D *rest) {
    D c, L, x, m, y, th;
    #define VAR(j) (withgrad ? Dvar(v[j], j) : Dc(v[j]))
    c = VAR(0); L = VAR(1); th = VAR(5);
    if (KIND == 0) { x = VAR(2); m = Dmul(VAR(3), x); y = Dmul(VAR(4), x); }
    else if (KIND == 1) { y = VAR(2); x = Dmul(VAR(3), y); m = VAR(4); }
    else { x = VAR(2); m = VAR(3); y = Dmul(VAR(4), x); }
    #undef VAR
    D w = Dadd1(1, Dscal(0.25, L)), c2 = Dsq(c), nu = Dadd1(1, Dscal(4, Dsq(x)));
    D th2 = Dsq(th), om2h = Dscal(0.5, Dadd1(1, Dneg(th2)));
    D r2 = Dmul(Dsq(y), om2h), R = Dmul(th, y), R2 = Dsq(R);
    D vp = Dadd(Dadd1(1, w), Dscal(3, m)), p2 = Dadd(Dsq(vp), r2), p = Dsqrt(p2);
    D wm = Dsub(w, m);
    D FQ = Dsub(Dsq(Dscal(2, Dadd(w, m))), Dsq(x));
    D Q = Dadd(Dscal(12, Dsub(Dsq(m), Dsq(x))), Dsq(y));
    D Pm = Dmul(Dscal(3, L), Dmul(Dsq(x), Dadd(Dadd1(1, Dscal(3, w)), Dscal(6, m))));
    D x1 = Ddv(Dmul(Dmul(c, x), p), nu);
    D b1 = DbPL(x1);
    D eps = Dadd1(1, Dneg(c));
    D aG = Dmul(Dmul(b1, Dadd1(1, Dneg(c2))), nu);
    D aY = DscalI(KK, Dmul(Dmul(Dmul(c2, c), x), p));
    D den = Dsub(aG, Dmul(aY, Dsq(eps)));
    *denok = den.v.lo > 0;
    D bc = Ddv(Dmul(b1, c2), nu);
    I Tu = mk(sub(scal(4, mul(sq(pt(U.lo)), pt(U.lo))), scal(3, pt(U.lo))).lo, sub(scal(4, mul(sq(pt(U.hi)), pt(U.hi))), scal(3, pt(U.hi))).hi);
    D k1 = Dneg(Dmul(Dadd(Dadd(Dscal(20, Dmul(w, m)), Dscal(4, Dsq(m))), Dsq(x)), R2));
    D k2 = Dmul(Dsub(Dadd(Dscal(8, Dmul(w, m)), Dscal(8, Dsq(m))), Dscal(6, Dsq(x))), r2);
    D k4 = DscalI(dv(Tu, S6), Dmul(Dscal(4, wm), Dmul(R2, R)));
    D k5 = Dsq(Dsub(r2, Dscal(0.5, R2)));
    D Kc = Dadd(Dadd(k1, k2), Dadd(k4, k5));
    D Zc = Dadd(Dadd(Dmul(FQ, Q), Pm), Dmul(Dscal(12, Dsq(x)), p2));
    D zh = Dadd(Dadd(Dadd(Dscal(2, Dmul(w, m)), Dscal(2, Dsq(m))), Dsq(x)), DscalI(ONE3, Dsub(Dscal(0.5, r2), Dscal(0.25, R2))));
    D zc = Ddv(Dadd(Dadd(Dscal(3, Dmul(zh, Dsq(vp))), Dmul(Dscal(4, Dmul(vp, Dadd(w, m))), r2)),
                    Dmul(r2, Dsub(Dsub(DscalI(TWO3, r2), zh), DscalI(ONE3, R2)))), p2);
    D kq1 = Dmul(r2, Dadd(Dscal(12, w), Dscal(4, m))), kq2 = Dscal(4, r2);
    D zq1 = Ddv(Dmul(r2, Dadd(Dscal(2, vp), Dscal(2, wm))), p2), zq2 = Ddv(r2, p2);
    I sr = mul(S3, sqrtnn(sub(pt(1), sq(U))));
    I sv[3] = {U, scal(0.5, sub(sr, U)), scal(0.5, neg(add(U, sr)))};
    D fR = DscalI(S23, R);
    for (int i = 0; i < 3; i++) {
        D mu = DscalI(sv[i], fR);
        hc[i] = Dmul(bc, Dadd(Kc, Dadd(Dmul(kq1, mu), Dmul(kq2, Dsq(mu)))));
        if (*denok) {
            D kap = Ddv(Dmul(Dmul(aY, aG), c2), Dmul(den, Dsq(nu)));
            D bk = Dsub(bc, kap);
            I Z0 = pt(z0);
            D F0 = Dadd(Dsub(Dmul(bk, Kc), Dmul(kap, Zc)), Dmul(DscalI(FOUR3, kap), Dadd(DscalI(scal(2, Z0), zc), Dc(neg(sq(Z0))))));
            D F1 = Dadd(Dmul(bk, kq1), Dmul(DscalI(mul(EIGHT3, Z0), kap), zq1));
            D F2 = Dadd(Dmul(bk, kq2), Dmul(DscalI(mul(EIGHT3, Z0), kap), zq2));
            h[i] = Dadd(F0, Dadd(Dmul(F1, mu), Dmul(F2, Dsq(mu))));
        }
    }
    *Cap = Ddv(DscalI(mul(KK, ELL2), Dmul(Dmul(Dsq(c2), c), Dmul(Dmul(Dsq(x), x), Dmul(p2, p)))), Dsq(nu));
    /* rest = L AL + C Q + g nu st */
    D b = DbPL(x);
    D gnu = DscalI(GG, nu);
    D AL = Dadd(Dsub(Dadd1(2, Dscal(0.25, L)), gnu), Dmul(Dscal(3, bc), Dmul(Dsq(x), Dadd(Dadd1(1, Dscal(3, w)), Dscal(6, m)))));
    D C = Dadd(Dadd1(1, Dneg(Dmul(gnu, b))), Dmul(bc, FQ));
    D st = KIND == 1 ? DscalI(mul(KK, ELL2), Dmul(c2, Dmul(Dsq(x), x))) : DscalI(KK, Dmul(Dmul(c2, x), Dsq(y)));
    /* L AL + C Q = (AL - lam) L + (C - lam b) Q + lam (L + b Q) and L + b Q > st (U > 0), for any lam >= 0 */
    D lamD = Dc(pt(LAMR));
    *rest = Dadd(Dadd(Dmul(L, Dsub(AL, lamD)), Dmul(Dsub(C, Dmul(lamD, b)), Q)), Dmul(Dadd(gnu, lamD), st));
}
static double XT[6];   /* expansion point of the centered forms (a point of the box), set in d3piece */
static void hint(D fb, const I *v, double val) {
    if (!(val < HINTV)) return;
    HINTV = val;
    for (int j = 0; j < ND; j++) {   /* loss of the j-th term of the centered form at the expansion point */
        double t = mul(fb.g[j], sub(v[j], pt(XT[j]))).lo;
        HINTC[j] = isnan(t) ? INFINITY : fmax(0.0, -t);
    }
}
/* lower end of the centered form of a first-order form: f(mid) + sum_j g_j(box) (box_j - mid_j), met with f(box) */
static double cflo(D fb, D fm, const I *v) {
    I r = fm.v;
    for (int j = 0; j < ND; j++) { double mj = XT[j]; r = add(r, mul(fb.g[j], sub(v[j], pt(mj)))); }
    double lo = r.lo; if (isnan(lo)) lo = -INFINITY;
    double lo2 = fb.v.lo; if (isnan(lo2)) lo2 = -INFINITY;
    return fmax(lo, lo2);
}
static double cfhi(D fb, D fm, const I *v) {
    I r = fm.v;
    for (int j = 0; j < ND; j++) { double mj = XT[j]; r = add(r, mul(fb.g[j], sub(v[j], pt(mj)))); }
    double hi = r.hi; if (isnan(hi)) hi = INFINITY;
    double hi2 = fb.v.hi; if (isnan(hi2)) hi2 = INFINITY;
    return fmin(hi, hi2);
}

/* lower end of s * t for s >= 0 */
static double scl_lo(I S, double tlo) { if (isnan(tlo)) return -INFINITY; return tlo >= 0 ? mdn(S.lo, tlo) : mdn(S.hi, tlo); }

/* D3 on one u piece: lower bound of max(Cre route, Cap route) over the piece; *ok = 0 if no admissible spectrum */
static double d3piece(St *s, St *sm, I U, int *ok) {
    I sr = mul(S3, sqrtnn(sub(pt(1), sq(U))));
    I sv[3] = {U, scal(0.5, sub(sr, U)), scal(0.5, neg(add(U, sr)))};
    I fR = mul(S23, s->R);
    I wm = sub(s->w, s->m);
    I d3 = add(wm, mul(fR, sv[2]));
    *ok = 1;
    if (d3.hi < 0) { *ok = 0; return INFINITY; }
    /* common parts: K_v = Kc + rho ((12w+4m) mu + 4 mu^2), Z2_v = Zc + K_v, z_v = zc + rho ((2 vp + 2w - 2m) mu + mu^2)/p^2,
       trR^3 = R^3 (4u^3 - 3u)/sqrt6 (the same for the three eigenvalues; 4u^3 - 3u is increasing on [1/2, 1]) */
    I w = s->w, x = s->x, m = s->m, r2 = s->rho, R2 = sq(s->R), vp = s->vp, p2 = s->p2;
    I Tu = mk(sub(scal(4, mul(sq(pt(U.lo)), pt(U.lo))), scal(3, pt(U.lo))).lo, sub(scal(4, mul(sq(pt(U.hi)), pt(U.hi))), scal(3, pt(U.hi))).hi);
    I k1 = neg(mul(add(add(scal(20, mul(w, m)), scal(4, sq(m))), sq(x)), R2));
    I k2 = mul(sub(add(scal(8, mul(w, m)), scal(8, sq(m))), scal(6, sq(x))), r2);
    I k4 = dv(mul(scal(4, wm), mul(mul(R2, s->R), Tu)), S6);
    I k5 = sq(sub(r2, scal(0.5, R2)));
    I Kc = add(add(k1, k2), add(k4, k5));
    I Zc = add(add(mul(s->FQ, s->Q), s->Pm), mul(scal(12, sq(x)), p2));
    I zh = add(add(add(scal(2, mul(w, m)), scal(2, sq(m))), sq(x)), mul(ONE3, sub(scal(0.5, r2), scal(0.25, R2))));
    I zc = dv(add(add(scal(3, mul(zh, sq(vp))), mul(scal(2, mul(vp, scal(2, add(w, m)))), r2)),
                  mul(r2, add(sub(mul(TWO3, r2), zh), neg(mul(ONE3, R2))))), p2);
    I kq1 = mul(r2, add(scal(12, w), scal(4, m))), kq2 = scal(4, r2);
    I zq1 = dv(mul(r2, add(scal(2, vp), scal(2, wm))), p2), zq2 = dv(r2, p2);
    I mus[3], gl[3];
    for (int i = 0; i < 3; i++) {
        mus[i] = mul(fR, sv[i]);
        I d = add(wm, mus[i]);
        if (s->rho.lo <= 0) gl[i] = pt(0.0);
        else if (d.hi <= 0) gl[i] = pt(INFINITY);
        else gl[i] = pt(ddn(s->rho.lo, d.hi));
    }
    /* float guidance at the box centre (sm) and the piece centre */
    double fK[3], fZ2[3], fz[3], fg[3], t[3];
    {
        I Uc = pt(mid(U));
        I src = mul(S3, sqrtnn(sub(pt(1), sq(Uc))));
        I svc[3] = {Uc, scal(0.5, sub(src, Uc)), scal(0.5, neg(add(Uc, src)))};
        I fRc = mul(S23, sm->R);
        for (int i = 0; i < 3; i++) {
            I a, b, c; vertex(sm, mul(fRc, svc[i]), &a, &b, &c);
            fK[i] = mid(a); fZ2[i] = mid(b); fz[i] = mid(c);
            double d = mid(add(sub(sm->w, sm->m), mul(fRc, svc[i])));
            fg[i] = mid(sm->rho) <= 0 ? 0.0 : (d > 0 ? mid(sm->rho) / d : INFINITY);
        }
    }
    double fa0 = mid(sm->a0);
    double fbc = mid(dv(mul(sm->b1, sm->c2), sm->nu));
    double lamcap, lamcre = 0.0, z0 = 0.0;
    {
        double f[3]; for (int i = 0; i < 3; i++) f[i] = fbc * fK[i];
        lp3(f, fg, fa0, t);
        lamcap = lpdual(f, fg, fa0, t);
    }
    int credo = s->den.lo > 0;
    if (credo) {
        double fkap = mid(dv(mul(mul(sm->aY, sm->aG), sm->c2), mul(sm->den, sq(sm->nu))));
        if (!(sm->den.lo > 0)) fkap = mid(dv(mul(mul(s->aY, s->aG), s->c2), mul(s->den, sq(s->nu))));
        double f[3];
        z0 = (fz[0] + fz[1] + fz[2]) / 3;
        for (int it = 0; it < 5; it++) {
            for (int i = 0; i < 3; i++) f[i] = fbc * fK[i] - fkap * (fZ2[i] - 4.0 / 3 * (2 * z0 * fz[i] - z0 * z0));
            lp3(f, fg, fa0, t);
            double nz = t[0] * fz[0] + t[1] * fz[1] + t[2] * fz[2];
            if (!isfinite(nz)) break;
            z0 = nz;
        }
        for (int i = 0; i < 3; i++) f[i] = fbc * fK[i] - fkap * (fZ2[i] - 4.0 / 3 * (2 * z0 * fz[i] - z0 * z0));
        lp3(f, fg, fa0, t);
        lamcre = lpdual(f, fg, fa0, t);
    }
    /* rigorous: first-order forms on the box and at its midpoint (with the u piece as an interval) */
    D hb[3], hcb[3], Capb, hm[3], hcm[3], Capm, rb, rm; int dok_b, dok_m;
    d3dual(s->v, U, z0, 1, hb, hcb, &Capb, &dok_b, &rb);
    for (int i = 0; i < 3; i++) { hcb[i] = Dsub(Dadd(hcb[i], rb), Capb); if (dok_b) hb[i] = Dadd(hb[i], rb); }
    /* expansion point of the centered forms: per variable, the lower (upper) end where every form used is
       nondecreasing (nonincreasing) in it on the box, else the midpoint; any point of the box is valid */
    I vm[6];
    for (int j = 0; j < 6; j++) {
        int inc = 1, dec = 1;
        for (int i = 0; i < 3; i++) {
            I gs[2] = {hcb[i].g[j], dok_b ? hb[i].g[j] : hcb[i].g[j]};
            for (int q = 0; q < 2; q++) { if (!(gs[q].lo >= 0)) inc = 0; if (!(gs[q].hi <= 0)) dec = 0; }
        }
        double xt = inc ? s->v[j].lo : dec ? s->v[j].hi : 0.5 * (s->v[j].lo + s->v[j].hi);
        if (j >= ND) xt = 0.5 * (s->v[j].lo + s->v[j].hi);
        XT[j] = xt; vm[j] = pt(xt);
    }
    d3dual(vm, U, z0, 0, hm, hcm, &Capm, &dok_m, &rm);
    /* whole lower bound of E per slot: rest + h_i (Cre route), rest + hc_i - Cap (Cap route) */
    for (int i = 0; i < 3; i++) {
        hcm[i] = Dsub(Dadd(hcm[i], rm), Capm);
        if (dok_b && dok_m) hm[i] = Dadd(hm[i], rm);
    }
    double caphi = 0.0;
    double vcap = -INFINITY;
    {
        double lams[2] = {0.0, lamcap};
        for (int q = 0; q < (lamcap > 0 ? 2 : 1); q++) {
            double mn = INFINITY;
            for (int i = 0; i < 3; i++) {
                double fi = cflo(hcb[i], hcm[i], s->v);
                if (!credo) hint(hcb[i], s->v, fi);
                double gi = gl[i].lo;
                double vv = isinf(gi) ? INFINITY : lsum(fi, mdn(lams[q], gi));
                if (isnan(vv)) vv = -INFINITY;
                if (vv < mn) mn = vv;
            }
            double vv = lsum(lsum(mn, -mul(pt(lams[q]), s->a0).hi), -caphi);
            if (isnan(vv)) vv = -INFINITY;
            if (vv > vcap) vcap = vv;
        }
    }
    double vcre = -INFINITY;
    if (credo && dok_b && dok_m) {
        double lams[2] = {0.0, lamcre};
        for (int q = 0; q < (lamcre > 0 ? 2 : 1); q++) {
            double mn = INFINITY;
            for (int i = 0; i < 3; i++) {
                double fi = cflo(hb[i], hm[i], s->v);
                hint(hb[i], s->v, fi);
                double gi = gl[i].lo;
                double vv = isinf(gi) ? INFINITY : lsum(fi, mdn(lams[q], gi));
                if (isnan(vv)) vv = -INFINITY;
                if (vv < mn) mn = vv;
            }
            double vv = lsum(mn, -mul(pt(lams[q]), s->a0).hi);
            if (isnan(vv)) vv = -INFINITY;
            if (vv > vcre) vcre = vv;
        }
    }
    return fmax(vcre, vcap);
}

/* D3 (unscaled): min over u pieces (adaptive), stops early if below thr */
static double d3bound(St *s, St *sm, double thr) {
    double best = INFINITY;
    typedef struct { double a, b; int d; } Pc;
    Pc stk[256]; int n = 0;
    for (int k = NU - 1; k >= 0; k--) {
        double a = k == 0 ? 0.5 : 0.5 + 0.5 * k / NU, b = k + 1 == NU ? 1.0 : 0.5 + 0.5 * (k + 1) / NU;
        stk[n].a = a; stk[n].b = b; stk[n].d = 0; n++;
    }
    while (n) {
        Pc P = stk[--n];
        int ok; double v = d3piece(s, sm, mk(P.a, P.b), &ok);
        if (!ok) continue;
        if (v < thr && P.d < 4 && n + 2 < 256) {
            double mi = 0.5 * (P.a + P.b);
            stk[n].a = P.a; stk[n].b = mi; stk[n].d = P.d + 1; n++;
            stk[n].a = mi; stk[n].b = P.b; stk[n].d = P.d + 1; n++;
            continue;
        }
        if (v < best) best = v;
        if (best < thr && !VERB) return best;   /* fail fast (the box fails anyway); diagnostics compute the full minimum */
    }
    return best;
}

/* fill the state from region variables; returns 0 if the box has no window point (fields are filled anyway) */
static int fill(I *v, St *s) {
    I c = v[0], L = v[1];
    int ok = 1;
    for (int j = 0; j < 6; j++) s->v[j] = v[j];
    s->c = c; s->L = L; s->w = add(pt(1), scal(0.25, L));
    I x, m, y;
    if (KIND == 0) { x = v[2]; m = mul(v[3], x); y = mul(v[4], x); s->ps = v[4]; }
    else if (KIND == 1) {
        y = v[2]; x = mul(v[3], y); m = v[4];
        I capx = mul(c, sqrtnn(s->w));                 /* (W2) */
        if (x.lo > capx.hi) { ok = 0; x.lo = capx.hi; }
        if (x.hi > capx.hi) x.hi = capx.hi;
        s->ps = mk(0, INFINITY);
    } else {
        x = v[2]; m = v[3]; y = mul(v[4], x); s->ps = v[4];
        if (sub(sq(v[3]), sq(v[2])).hi < 0) ok = 0;     /* region: |m| >= x */
    }
    s->x = x; s->m = m; s->y = y; s->th = v[5];
    s->c2 = sq(c); s->eps = sub(pt(1), c);
    I th2 = sq(v[5]);
    s->om2h = clamp0(scal(0.5, sub(pt(1), th2)));
    s->rho = mul(sq(y), s->om2h); s->R = mul(v[5], y);
    /* Q and a lower bound Qn of Q / yt^2 (R2, R3) */
    if (KIND == 0) {
        s->Q = mul(sq(x), add(scal(12, sub(sq(v[3]), pt(1))), sq(v[4])));
        s->Qn = 0.0;
    } else if (KIND == 1) {
        double mq = ratlo(scal(12, sq(v[4])), sq(v[2]));                 /* 12 m^2/yt^2 */
        if (isnan(mq) || mq < 0) mq = 0;
        s->Qn = lsum(fmax(sub(pt(1), scal(12, sq(v[3]))).lo, 0.0), mq);
        I Qd = add(scal(12, sub(sq(m), sq(x))), sq(y));
        s->Q = mk(fmax(Qd.lo, scl_lo(sq(y), s->Qn)), Qd.hi);
    } else {
        s->Q = add(scal(12, sub(sq(m), sq(x))), sq(y));
        s->Q.lo = fmax(s->Q.lo, sq(y).lo);
        I dm = clamp0(sub(sq(v[3]), sq(v[2])));
        double t = ratlo(scal(12, dm), sq(mul(v[4], v[2])));
        s->Qn = lsum(1.0, (isnan(t) || t < 0) ? 0.0 : t);
    }
    if (s->Q.lo > s->Q.hi) s->Q.lo = s->Q.hi;
    s->nu = add(pt(1), scal(4, sq(x)));
    I LQ = Wof(c);
    if (sub(LQ, L).hi < 0) ok = 0;                                       /* (W1) */
    if (KIND != 1 && sub(mul(s->c2, s->w), sq(x)).hi < 0) ok = 0;        /* (W2): x^2 <= c^2 w */
    s->a0 = sub(add(s->w, scal(3, m)), dv(scal(4, sq(x)), c));
    if (s->a0.hi < 0) ok = 0;                                            /* (W3) */
    I r4 = sub(sub(mul(LQ, s->nu), scal(2, L)), scal(0.25, sq(L)));
    if (s->Q.lo > r4.hi) ok = 0;                                         /* (W4) */
    if (s->Q.hi > r4.hi) s->Q.hi = fmax(r4.hi, s->Q.lo);
    if (KIND != 0 && sq(y).lo > 0) { double qh = dv(r4, sq(y)).hi; if (qh < s->Qn) ok = 0; }
    I wm = sub(s->w, m);
    if (mul(S6, wm).hi < s->R.lo) ok = 0;                                /* (W5): R <= sqrt6 (w - m) */
    if (s->rho.lo > mul(clamp0(s->a0), add(wm, mul(S23, s->R))).hi) ok = 0;   /* memory: rho <= a0 (w - m + mu_max) */
    s->vp = add(add(s->w, pt(1)), scal(3, m));
    s->p2 = add(sq(s->vp), s->rho); s->p = sqrtnn(s->p2);
    s->b = bPL(x);
    s->x1 = dv(mul(mul(c, x), s->p), s->nu);
    s->b1 = bPL(s->x1);
    s->FQ = sub(sq(scal(2, add(s->w, m))), sq(x));
    s->Pm = mul(scal(3, L), mul(sq(x), add(add(scal(3, s->w), pt(1)), scal(6, m))));
    s->AL = add(sub(add(pt(2), scal(0.25, L)), mul(GG, s->nu)),
                dv(mul(mul(scal(3, s->b1), s->c2), mul(sq(x), add(add(scal(3, s->w), pt(1)), scal(6, m)))), s->nu));
    s->C = add(sub(pt(1), mul(mul(GG, s->nu), s->b)), dv(mul(mul(s->b1, s->c2), s->FQ), s->nu));
    s->aG = mul(mul(s->b1, sub(pt(1), s->c2)), s->nu);
    s->aY = mul(mul(mul(KK, mul(s->c2, c)), x), s->p);
    s->den = sub(s->aG, mul(s->aY, sq(s->eps)));
    s->Cap = dv(mul(mul(mul(KK, ELL2), mul(sq(s->c2), c)), mul(mul(sq(x), x), mul(s->p2, s->p))), sq(s->nu));
    if (KIND == 1) s->st = mul(mul(mul(KK, s->c2), ELL2), mul(sq(x), x));   /* yt >= ell x */
    else s->st = mul(mul(mul(KK, s->c2), x), sq(y));                         /* yt <= ell x */
    I U = sub(add(L, mul(s->b, s->Q)), s->st);
    if (U.hi <= 0) ok = 0;                                               /* U > 0 */
    /* (y_+/yt)^2 (J.5.23 Lemma 3), in scaled form */
    {
        I w = s->w, ys = y, om2h = s->om2h, omh = sqrtnn(om2h), vp = s->vp, p2 = s->p2;
        I om2 = s->rho;
        I zT = add(add(scal(2, mul(w, m)), scal(2, sq(m))), sq(x));
        I eh = sub(scal(0.5, om2h), scal(0.25, th2));
        I zE = add(zT, mul(ONE3, mul(sq(ys), eh)));
        I B = scal(2, add(w, m));
        I hh = dv(mul(omh, sub(mul(B, sub(sq(vp), om2)), scal(4, mul(zE, vp)))), p2);
        I kh = dv(mul(mul(ys, om2h), sub(scal(4, zE), scal(2, mul(vp, B)))), p2);
        I pM = dv(sub(add(scal(3, mul(zE, sq(vp))), scal(2, mul(mul(B, vp), om2))), mul(zE, om2)), p2);
        I A2m = scal(2, sub(w, m));
        I Y1 = add(add(scal(2, sq(hh)), mul(TWO3, sq(kh))), mul(sq(A2m), th2));
        Y1 = add(Y1, dv(mul(mul(mul(EIGHT3, A2m), mul(S23, v[5])), mul(mul(ys, om2h), absI(pM))), p2));
        I f1 = add(mul(S23, om2h), dv(th2, S6));
        I N2h = mul(ys, sqrtnn(add(mul(FOUR3, mul(th2, om2h)), sq(f1))));
        s->Y = sq(add(sqrtnn(clamp0(Y1)), N2h));
    }
    /* K lower bound (J.5.23 Lemma 2' with the (W5) restriction of the admissible spectra), scaled */
    {
        double ulo = -INFINITY;
        I fR = mul(S23, s->R);
        if (fR.lo > 0) ulo = -dv(wm, fR).hi;            /* every eigenvalue mu_i >= -(w - m): mu_hat >= ulo */
        I th3 = mul(th2, v[5]);
        I t1, t2, A1, A2, A3, q;
        if (KIND == 0) {
            I sg = v[3], ps = v[4];
            t1 = neg(mul(add(add(scal(20, mul(s->w, sg)), scal(4, mul(sq(sg), x))), x), th2));
            t2 = mul(sub(add(scal(8, mul(s->w, sg)), scal(8, mul(sq(sg), x))), scal(6, x)), s->om2h);
            A1 = mul(mul(mul(s->om2h, add(scal(12, s->w), scal(4, m))), S23), mul(v[5], ps));
            A2 = mul(mul(s->om2h, EIGHT3), mul(mul(th2, sq(ps)), x));
            A3 = dv(mul(scal(4, sub(s->w, m)), mul(th3, ps)), S6);
            q = mul(mul(sq(ps), x), sq(sub(s->om2h, scal(0.5, th2))));
        } else {
            t1 = neg(mul(add(add(scal(20, mul(s->w, m)), scal(4, sq(m))), sq(x)), th2));
            t2 = mul(sub(add(scal(8, mul(s->w, m)), scal(8, sq(m))), scal(6, sq(x))), s->om2h);
            A1 = mul(mul(mul(s->om2h, add(scal(12, s->w), scal(4, m))), S23), mul(v[5], y));
            A2 = mul(mul(s->om2h, EIGHT3), mul(th2, sq(y)));
            A3 = dv(mul(scal(4, sub(s->w, m)), mul(th3, y)), S6);
            q = mul(sq(y), sq(sub(s->om2h, scal(0.5, th2))));
        }
        double cm = bracemin(A1, A2, A3, ulo);
        if (isinf(cm) && cm > 0) { ok = 0; cm = 0; }                       /* no admissible spectrum */
        s->Klo_s = lsum(add(add(t1, t2), q).lo, cm);
        I f = KIND == 0 ? mul(x, sq(y)) : sq(y);
        s->Klo_u = s->Klo_s >= 0 ? mdn(f.lo, s->Klo_s) : mdn(f.hi, s->Klo_s);
        if (isnan(s->Klo_u)) s->Klo_u = -INFINITY;
    }
    s->scl = KIND == 0 ? mul(mul(s->c2, x), sq(y)) : sq(y);
    return ok;
}


/* scaled dam lower bound from D1 and D2:  dam/scl >= b1 c^2 K_lo/(nu scl) - min(Cre, Cap)/scl */
static double dam12(St *s) {
    double kterm = KIND == 0 ? scl_lo(dv(s->b1, s->nu), s->Klo_s)                    /* b1 (K/(x yt^2))/nu */
                             : scl_lo(dv(mul(s->b1, s->c2), s->nu), s->Klo_s);       /* b1 c^2 (K/yt^2)/nu */
    double d1 = -INFINITY, d2;
    if (s->den.lo > 0) {
        I cre;
        if (KIND == 0) cre = dv(mul(mul(mul(KK, mul(s->c2, s->c)), s->p), mul(s->aG, s->Y)), mul(s->den, sq(s->nu)));
        else cre = dv(mul(mul(mul(KK, mul(sq(s->c2), s->c)), mul(s->x, s->p)), mul(s->aG, s->Y)), mul(s->den, sq(s->nu)));
        d1 = lsum(kterm, -cre.hi);
    }
    I capS;
    if (KIND == 0) capS = dv(mul(mul(KK, ELL2), mul(mul(s->c2, s->c), mul(s->p2, s->p))), mul(sq(s->nu), sq(s->ps)));
    else capS = dv(s->Cap, sq(s->y));
    d2 = lsum(kterm, -capS.hi);
    if (isnan(d1)) d1 = -INFINITY;
    if (isnan(d2)) d2 = -INFINITY;
    return fmax(d1, d2);
}

static double MARGIN = 0.0;
/* Evaluate requirements on a box.  Returns 1 pass, 0 not, 2 empty; *score = smallest lower end. */
static int evalbox(I *v0, double *score) {
    St s, sm;
    HINTV = INFINITY; for (int j = 0; j < 6; j++) HINTC[j] = 0;
    I v[6]; for (int j = 0; j < 6; j++) v[j] = v0[j];
    if (!fill(v, &s)) { *score = INFINITY; return 2; }
    /* U > 0 means L > st - b Q >= (st - b Q).lo over the box: the points with U > 0 lie in the box with L raised */
    for (int it = 0; it < 2; it++) {
        double Lmin = sub(s.st, mul(s.b, s.Q)).lo;
        if (isnan(Lmin) || !(Lmin > v[1].lo)) break;
        if (Lmin >= v[1].hi) { *score = INFINITY; return 2; }
        v[1].lo = Lmin;
        if (!fill(v, &s)) { *score = INFINITY; return 2; }
    }
    I vm[6]; for (int i = 0; i < 6; i++) vm[i] = pt(mid(v[i]));
    fill(vm, &sm);
    int midok = 1;
    double req = INFINITY; int pass = 1;
#define REQ(val) do { double _z = (val); if (isnan(_z)) _z = -INFINITY; if (_z < req) req = _z; if (!(_z >= MARGIN)) pass = 0; } while (0)
    REQ(sub(s.w, s.m).lo);                       /* w - m >= 0 (J.5.23 Lemma 3; follows from (W5) at true points) */
    double dsc = dam12(&s);
    I gnu = mul(GG, s.nu);
    /* st / scl */
    I stS;
    if (KIND == 0) stS = KK;
    else if (KIND == 1) stS = mul(mul(mul(KK, s.c2), ELL2), mul(s.x, sq(v[3])));
    else stS = mul(mul(KK, s.c2), s.x);
    int face = (KIND != 1) && v[4].lo <= 0;
    int have3 = 0; double E3 = -INFINITY;
    for (int br = 0; br < 2; br++) {          /* br 0: Q >= 0 part; br 1: Q < 0 part (R1 only) */
        I Qb;
        if (br == 0) { if (s.Q.hi < 0) continue; Qb = mk(fmax(s.Q.lo, 0.0), s.Q.hi); }
        else { if (s.Q.lo >= 0 || KIND != 0) continue; Qb = mk(s.Q.lo, fmin(s.Q.hi, 0.0)); }
        if (br == 1) {   /* U > 0 on this part */
            I U = sub(add(s.L, mul(s.b, Qb)), s.st);
            if (U.hi <= 0) continue;
        }
        double rest;     /* lower bound of (L AL + C Q + g nu st) / scl */
        I Cp = clamp0(s.C);
        if (br == 0) {
            double tL = ratlo(mul(s.L, s.AL), s.scl);
            double tQ;
            if (KIND == 0) {
                I qe = add(pt(1), dv(scal(12, sub(sq(v[3]), pt(1))), sq(v[4])));
                I Qn1 = mk(isnan(qe.lo) ? 0.0 : fmax(0.0, qe.lo), isnan(qe.hi) ? 1.0 : fmin(1.0, qe.hi));
                if (Qn1.lo > Qn1.hi) Qn1.lo = Qn1.hi;
                tQ = fmax(ratlo(mul(s.C, Qn1), mul(s.c2, s.x)), ratlo(mul(s.C, Qb), s.scl));
            } else {
                I Qn = dv(Qb, s.scl);
                double qlo = s.Qn;
                if (!isnan(Qn.lo) && Qn.lo > qlo) qlo = Qn.lo;
                double qhi = isnan(Qn.hi) ? INFINITY : Qn.hi;
                tQ = s.C.lo >= 0 ? mdn(s.C.lo, qlo) : (isinf(qhi) ? -INFINITY : mdn(s.C.lo, qhi));
            }
            double tS = mul(gnu, stS).lo;
            rest = lsum(lsum(tL, tQ), tS);
            /* U > 0 with L >= 0, Q >= 0: L AL + C Q >= lam (L + b Q) >= lam st for 0 <= lam <= min(AL, C/b) */
            double lam = fmin(s.AL.lo, dv(s.C, s.b).lo);
            if (lam > 0) {
                double ru = mul(stS, add(gnu, pt(lam))).lo;
                if (ru > rest) rest = ru;
            }
        } else {
            /* U > 0: b Q > st - L, C+ >= 0, so C Q >= C+ Q >= C+ (st - L)/b */
            I BLp = sub(s.AL, dv(Cp, s.b));
            double tL = ratlo(mul(s.L, BLp), s.scl);
            double tS = mul(stS, add(gnu, dv(Cp, s.b))).lo;
            rest = lsum(tL, tS);
            /* alternative: direct C Q */
            double tL2 = ratlo(mul(s.L, s.AL), s.scl), tQ2 = ratlo(mul(s.C, Qb), s.scl);
            double alt = lsum(lsum(tL2, tQ2), mul(gnu, stS).lo);
            if (alt > rest) rest = alt;
        }
        /* numerator first: (L AL + C Q)/scl, valid for either sign of Q */
        I numLQ = add(mul(s.L, s.AL), mul(s.C, Qb));
        {
            double alt3 = lsum(ratlo(numLQ, s.scl), mul(gnu, stS).lo);
            if (alt3 > rest) rest = alt3;
        }
        double d = dsc;
        double tot = lsum(rest, d);
        if (!(tot >= MARGIN) && midok && s.scl.lo > 0 && !isinf(rest)) {
            /* D3 route (joint vertex bound with the memory inequality): lower bound of E itself (unscaled, centered
               forms), valid on the whole box for either sign of Q; E >= MARGIN scl suffices */
            if (!have3) {
                double thr = MARGIN >= 0 ? MARGIN * s.scl.hi : MARGIN * s.scl.lo;
                double lm = fmin(s.AL.lo, dv(s.C, s.b).lo);
                if (isnan(lm) || !(lm > 0)) lm = 0.0;
                double Ulo = sub(add(s.L, mul(s.b, s.Q)), s.st).lo;
                /* two choices of lam (0 and lm); the second only if the first does not suffice */
                double l1 = Ulo > 0 ? 0.0 : lm, l2 = Ulo > 0 ? lm : 0.0;
                LAMR = l1; E3 = d3bound(&s, &sm, thr);
                if (!(E3 >= thr) && l2 != l1) { double xt[6]; double hv = HINTV, hc[6];
                    for (int j = 0; j < 6; j++) { xt[j] = XT[j]; hc[j] = HINTC[j]; }
                    LAMR = l2; HINTV = INFINITY; double e2 = d3bound(&s, &sm, thr);
                    if (e2 > E3) E3 = e2;
                    else { HINTV = hv; for (int j = 0; j < 6; j++) { XT[j] = xt[j]; HINTC[j] = hc[j]; } } }
                have3 = 1;
            }
            double t3 = isinf(E3) && E3 > 0 ? INFINITY : ratlo(mk(E3, E3), s.scl);
            if (VERB) { printf("  D3: E3 %.6g scl [%.4g,%.4g] t3 %.6g  hint val %.4g losses", E3, s.scl.lo, s.scl.hi, t3, HINTV);
                        for (int j = 0; j < 6; j++) printf(" %.3g", HINTC[j]); printf("  XT"); for (int j = 0; j < 6; j++) printf(" %.6g", XT[j]); printf("\n"); }
            if (t3 > tot) { tot = t3; d = tot - rest; }
        }
        if (VERB) printf("  br %d rest %.6g dam12 %.6g dam %.6g tot %.6g | AL [%.4g,%.4g] C [%.4g,%.4g] den %.4g b [%.4g,%.4g] b1 [%.4g,%.4g] Q [%.4g,%.4g]\n",
                         br, rest, dsc, d, tot, s.AL.lo, s.AL.hi, s.C.lo, s.C.hi, s.den.lo, s.b.lo, s.b.hi, s.b1.lo, s.b1.hi, s.Q.lo, s.Q.hi);
        REQ(tot);
        /* yt = 0 face (R1, R3): E >= L AL + C Q with den >= 0 */
        if (face) {
            REQ(s.den.lo);
            /* at yt = 0: E >= L AL + C Q (st = 0, damping >= 0 by den >= 0); either the coefficient signs
               (with Q = 0 on the R1 face, Q > -L/b from U > 0 on the Q < 0 side) or the value itself */
            double cf;
            if (br == 0) { cf = s.AL.lo; if (KIND == 2) cf = fmin(cf, s.C.lo); }
            else cf = sub(s.AL, dv(Cp, s.b)).lo;
            if (isnan(cf)) cf = -INFINITY;
            double nv = isnan(numLQ.lo) ? -INFINITY : numLQ.lo;
            REQ(fmax(cf, nv));
        }
    }
    *score = req;
    return pass;
}

/* start: b(c sqrt(w0)) (1 - c^2) - k c^3 eps^2 sqrt(w0) > 0 for w0 = 1 + L0/4, L0 in [0, L_Q(c)] */
static int start_box(I *v, double *score) {
    I c = v[0], L0 = v[1];
    if (sub(Wof(c), L0).hi < 0) { *score = INFINITY; return 2; }
    I sw = sqrtnn(add(pt(1), scal(0.25, L0)));
    I x0 = mul(c, sw);
    I val = sub(mul(bPL(x0), sub(pt(1), sq(c))), mul(mul(KK, mul(sq(c), c)), mul(sq(sub(pt(1), c)), sw)));
    *score = val.lo;
    return val.lo > MARGIN;
}

static int read_design(const char *fn) {
    FILE *f = fopen(fn, "r"); if (!f) return 0;
    char key[32]; long a, b, c2, d;
    while (fscanf(f, "%31s", key) == 1) {
        if (!strcmp(key, "k")) { fscanf(f, "%ld %ld", &a, &b); KK = frac(a, b); }
        else if (!strcmp(key, "g")) { fscanf(f, "%ld %ld", &a, &b); GG = frac(a, b); }
        else if (!strcmp(key, "ell")) { fscanf(f, "%ld %ld", &a, &b); ELL = frac(a, b); ELL2 = sq(ELL); }
        else if (!strcmp(key, "knots")) {
            fscanf(f, "%d", &NK);
            for (int i = 0; i < NK; i++) { fscanf(f, "%ld %ld %ld %ld", &a, &b, &c2, &d); XS[i] = frac(a, b); BS[i] = frac(c2, d); }
        }
    }
    fclose(f);
    for (int i = 0; i + 1 < NK; i++) SL[i] = dv(sub(BS[i + 1], BS[i]), sub(XS[i + 1], XS[i]));
    return NK >= 2;
}

typedef struct { I v[6]; int d; } Box;

static int TRIAL = 2, TRIALMAX = 1000;
int main(int argc, char **argv) {
    fesetround(FE_UPWARD);
    S23 = sqrtnn(frac(2, 3)); S6 = sqrtnn(pt(6)); S3 = sqrtnn(pt(3));
    ONE3 = frac(1, 3); TWO3 = frac(2, 3); FOUR3 = frac(4, 3); EIGHT3 = frac(8, 3);
    if (getenv("CERT_NU")) NU = atoi(getenv("CERT_NU"));
    if (getenv("CERT_MARGIN")) MARGIN = atof(getenv("CERT_MARGIN"));
    if (getenv("CERT_PROG")) PROG = atoll(getenv("CERT_PROG"));
    if (argc < 3) { fprintf(stderr, "usage\n"); return 2; }
    if (!read_design(argv[2])) { fprintf(stderr, "bad design\n"); return 2; }
    if (argv[1][0] == 'B') {   /* box mode (diagnostics): reads 12 numbers = lo hi of the 6 region variables */
        const char *k = argv[1] + 1;
        KIND = !strcmp(k, "R1") ? 0 : !strcmp(k, "R2") ? 1 : 2;
        VERB = 1;
        double z[12];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6], &z[7], &z[8], &z[9], &z[10], &z[11]) == 12) {
            I v[6]; for (int i = 0; i < 6; i++) v[i] = mk(z[2 * i], z[2 * i + 1]);
            double s; int ps = evalbox(v, &s);
            printf("score %.10g pass %d\n", s, ps);
        }
        return 0;
    }
    if (argv[1][0] == 'P') {   /* point mode: c L x m yt th per line (natural variables) */
        const char *k = argv[1] + 1;
        KIND = !strcmp(k, "R1") ? 0 : !strcmp(k, "R2") ? 1 : 2;
        VERB = 1;
        double z[6];
        while (scanf("%lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5]) == 6) {
            I v[6]; v[0] = pt(z[0]); v[1] = pt(z[1]); v[5] = pt(z[5]);
            I c = v[0], x = pt(z[2]), m = pt(z[3]), y = pt(z[4]);
            if (KIND == 0) { v[2] = x; v[3] = dv(m, x); v[4] = dv(y, x); }
            else if (KIND == 1) { v[2] = y; v[3] = dv(x, y); v[4] = m; }
            else { v[2] = x; v[3] = m; v[4] = dv(y, x); }
            double s; int ps = evalbox(v, &s);
            St st; int ok = fill(v, &st);
            if (ok) printf("point: U %.12g scl %.6g C %.10g AL %.10g den %.10g b %.10g b1 %.10g Klo_s %.10g\n",
                           mid(sub(add(st.L, mul(st.b, st.Q)), st.st)), mid(st.scl), mid(st.C), mid(st.AL), mid(st.den), mid(st.b), mid(st.b1), st.Klo_s);
            printf("score %.12g pass %d\n", s, ps);
        }
        return 0;
    }
    if (argc < 7) { fprintf(stderr, "usage\n"); return 2; }
    int start = !strcmp(argv[1], "START");
    KIND = !strcmp(argv[1], "R1") ? 0 : !strcmp(argv[1], "R2") ? 1 : 2;
    long cn = atol(argv[3]), cd = atol(argv[4]), hn = atol(argv[5]), hd = atol(argv[6]);
    int maxdepth = argc > 7 ? atoi(argv[7]) : 60;
    long tlimit = argc > 8 ? atol(argv[8]) : 560;
    I C = mk(frac(cn, cd).lo, frac(hn, hd).hi);
    I Chi = pt(C.hi), Clo = pt(C.lo);
    /* side conditions: ell^2 >= 12, 48 - 138 chi^2 > 0, chi^2 < 4/7, b >= 1/2 on [0, inf) (knot values), g > 1 */
    double bmin = INFINITY; for (int i = 0; i < NK; i++) bmin = fmin(bmin, BS[i].lo);
    if (ELL2.lo < 12 || sub(pt(48), scal(138, sq(Chi))).lo <= 0 || sub(frac(4, 7), sq(Chi)).lo <= 0 || bmin < 0.5 || GG.lo <= 1 || XS[0].lo != 0 || XS[0].hi != 0) {
        fprintf(stderr, "side condition fails\n"); return 2; }
    I lmax = Wof(Chi);                               /* L <= L_Q(c) <= L_Q(chi) (J.5.23 Fact 3 (i)) */
    I wmax = add(pt(1), scal(0.25, pt(lmax.hi)));
    I xhmax = sqrtnn(wmax);                          /* (W2): x/c <= sqrt(w) */
    I numax = add(pt(1), mul(scal(4, sq(Chi)), wmax));
    I q12 = add(mul(pt(lmax.hi), numax), scal(12, mul(sq(Chi), wmax)));   /* 12 m^2, yt^2 <= L_Q nu + 12 x^2 */
    I mmax = sqrtnn(dv(q12, pt(12))), ymax = sqrtnn(q12);
    I mlo = neg(dv(wmax, pt(3)));                    /* (W3): m >= -w/3 */
    I invL = dv(pt(1), ELL);
    Box b0; b0.d = 0; int ndim = 6;
    b0.v[0] = C; b0.v[1] = mk(0, lmax.hi);
    I xmax = mul(Chi, xhmax);                        /* (W2): x <= c sqrt(w) <= chi sqrt(w_max) */
    if (start) { ndim = 2; for (int i = 2; i < 6; i++) b0.v[i] = pt(0); }
    else if (KIND == 0) { b0.v[2] = mk(0, xmax.hi); b0.v[3] = mk(-1, 1); b0.v[4] = mk(0, ELL.hi); b0.v[5] = mk(0, 1); }
    else if (KIND == 1) { b0.v[2] = mk(0, ymax.hi); b0.v[3] = mk(0, invL.hi); b0.v[4] = mk(mlo.lo, mmax.hi); b0.v[5] = mk(0, 1); }
    else { b0.v[2] = mk(0, xmax.hi); b0.v[3] = mk(mlo.lo, mmax.hi); b0.v[4] = mk(0, ELL.hi); b0.v[5] = mk(0, 1); }
    double w0[6]; for (int i = 0; i < 6; i++) w0[i] = b0.v[i].hi - b0.v[i].lo;
    if (w0[0] <= 0) w0[0] = 1e-3;
    if (getenv("CERT_PART")) {
        /* one or more triples "dim k n": piece k of n along dim, applied in order */
        const char *p = getenv("CERT_PART"); int pd, pk, pn, used;
        while (sscanf(p, "%d %d %d%n", &pd, &pk, &pn, &used) == 3) {
            if (pd < 0 || pd >= ndim || pk < 0 || pk >= pn) { fprintf(stderr, "bad CERT_PART\n"); return 2; }
            double lo = b0.v[pd].lo, hi = b0.v[pd].hi;
            double e0 = pk == 0 ? lo : lo + (hi - lo) * pk / pn, e1 = pk + 1 == pn ? hi : lo + (hi - lo) * (pk + 1) / pn;
            b0.v[pd] = mk(e0, e1);
            printf("  piece dim %d  %d/%d: [%.17g,%.17g]\n", pd, pk, pn, e0, e1);
            p += used;
        }
    }
    if (getenv("CERT_TRIAL")) TRIAL = atoi(getenv("CERT_TRIAL"));
    if (getenv("CERT_TRIALMAX")) TRIALMAX = atoi(getenv("CERT_TRIALMAX"));
    printf("%s design=%s c in [%ld/%ld,%ld/%ld] k=[%.10g] g=[%.10g] ell=[%g] knots %d NU %d\n", argv[1], argv[2], cn, cd, hn, hd, KK.lo, GG.lo, ELL.lo, NK, NU);
    printf("  initial box:"); for (int i = 0; i < ndim; i++) printf(" [%.17g,%.17g]", b0.v[i].lo, b0.v[i].hi); printf("\n");
    fflush(stdout);
    size_t cap = 1 << 20, n = 0; Box *stk = malloc(cap * sizeof(Box)); stk[n++] = b0;
    long long nev = 0, nok = 0, nemp = 0, nfail = 0; int maxd = 0;
    double minleaf = INFINITY; Box minbox = b0; double vdone = 0.0;
    time_t t0 = time(NULL); int timeout = 0;
    long long iter = 0;
    while (n) {
        if ((++iter & 255) == 0 && time(NULL) - t0 > tlimit) { timeout = 1; break; }
        Box B = stk[--n];
        if (B.d > maxd) maxd = B.d;
        int pass; double sc;
        if (start) pass = start_box(B.v, &sc); else pass = evalbox(B.v, &sc);
        nev++;
        if (PROG && (iter % PROG) == 0) { printf("  .. it %lld depth %d pass %d score %.4g box:", iter, B.d, pass, sc); for (int i = 0; i < ndim; i++) printf(" [%.6g,%.6g]", B.v[i].lo, B.v[i].hi); printf("\n"); fflush(stdout); }
        if (pass == 2) { nemp++; vdone += ldexp(1.0, -B.d); continue; }
        if (pass == 1) { nok++; vdone += ldexp(1.0, -B.d); if (sc < minleaf) { minleaf = sc; minbox = B; } continue; }
        if (B.d >= maxdepth) {
            nfail++;
            if (nfail <= 5) { printf("  FAIL box (score %.3g):", sc); for (int i = 0; i < ndim; i++) printf(" [%.10g,%.10g]", B.v[i].lo, B.v[i].hi); printf("\n"); }
            if (nfail >= 20) break;
            continue;
        }
        int k = 0; double bw = -1;
        for (int j = 0; j < ndim; j++) { double rw = (B.v[j].hi - B.v[j].lo) / w0[j]; if (rw > bw) { bw = rw; k = j; } }
        int k0 = k;
        int usehint = 0;
        if (!start && HINTV < INFINITY) {
            /* the hint of this box (set by its evaluation above; no other evaluation in between) */
            double bh = -1; int kh = -1;
            double tl = 0;
            for (int j = 0; j < ndim; j++) { tl += HINTC[j]; if (HINTC[j] > bh && B.v[j].hi > B.v[j].lo) { bh = HINTC[j]; kh = j; } }
            /* only when the losses of the centered form explain the deficit */
            /* ... and not on a variable already much narrower (relative) than the widest one */
            if (kh >= 0 && bh > 0 && tl > -HINTV && (B.v[kh].hi - B.v[kh].lo) / w0[kh] >= bw / 32) { k = kh; usehint = 1; }
        }
        if (!start && !usehint && TRIAL > 0 && B.d % TRIAL == 0 && B.d <= TRIALMAX) {
            double best = -INFINITY;
            for (int j = 0; j < ndim; j++) {
                if (B.v[j].hi - B.v[j].lo <= 0) continue;
                double mi = 0.5 * (B.v[j].lo + B.v[j].hi);
                Box b1 = B, b2 = B; b1.v[j].hi = mi; b2.v[j].lo = mi;
                double s1, s2;
                evalbox(b1.v, &s1); evalbox(b2.v, &s2);
                nev += 2;
                double mn = fmin(s1, s2) + 1e-12 * (B.v[j].hi - B.v[j].lo) / w0[j];
                if (mn > best) { best = mn; k = j; }
            }
            if (!(best > sc + 1e-9 + 1e-6 * fabs(sc))) k = k0;
        }
        double mi = 0.5 * (B.v[k].lo + B.v[k].hi);
        if (!(mi > B.v[k].lo && mi < B.v[k].hi)) { nfail++; continue; }
        Box b1 = B, b2 = B; b1.v[k].hi = mi; b2.v[k].lo = mi; b1.d = b2.d = B.d + 1;
        if (n + 2 > cap) { cap *= 2; stk = realloc(stk, cap * sizeof(Box)); }
        stk[n++] = b1; stk[n++] = b2;
    }
    printf("  min certified leaf score %.6g at box:", minleaf);
    for (int i = 0; i < ndim; i++) printf(" [%.8g,%.8g]", minbox.v[i].lo, minbox.v[i].hi); printf("\n");
    printf("  boxes evaluated %lld, leaves verified %lld, leaves empty %lld, max depth %d, failed %lld, open %zu, volume done %.6f, %lds -> %s\n",
           nev, nok, nemp, maxd, nfail, n, vdone, (long)(time(NULL) - t0), timeout ? "TIMEOUT" : nfail ? "FAIL" : "PASS");
    if (timeout && n) { printf("  open boxes (first 8):\n"); for (size_t i = 0; i < n && i < 8; i++) { printf("   d%d", stk[i].d); for (int j = 0; j < ndim; j++) printf(" [%.6g,%.6g]", stk[i].v[j].lo, stk[i].v[j].hi); printf("\n"); } }
    return timeout ? 3 : nfail ? 1 : 0;
}
