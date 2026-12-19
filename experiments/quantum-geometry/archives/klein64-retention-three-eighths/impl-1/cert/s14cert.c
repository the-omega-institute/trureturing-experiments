/* s14cert = s13cert (with the review patch of the code-8 test, upper end) plus the s14 changes:
 *   speed (results unchanged): fast paths in interval mul/div for nonnegative finite operands; the variant-independent
 *     part of the coefficients computed once per (h4,h5); the two children of the chosen trial cut are not evaluated again.
 *   proof changes (all valid tightenings, see s14 PROOF.md):
 *     QT   Q_beta also evaluated in each region's own variables, with the sign known in regions 1 and 3
 *     UCY  (W12) U-cap: (3b - b_s) s < L + b Q_beta - 3 b nu_o - k c^2 x yt^2, discard code 10
 *     GAP  (W13) u_perp <= 4 c^2 (w - xh^2), so s <= 4 c^2 (w - xh^2) - nu_o
 *     nit=4 (four rounds of the I6 iteration instead of two); h4 in {1/4, 1/2} chosen per box (default list)
 *   options: part=V:K:i (exact partition of the initial box), mode "one" (diagnostic evaluation of given boxes).
 * s13cert: box certificate for the one-beat lemma of J.5.24 (full 8-dim model), with the new bounds of s13 PROOF.md:
 *   I1  tau <= tau_b, tau <= kth * s                       (s = breve s, tau = 1 - lambda_1(D))
 *   I2  sin^2 theta <= (tau'_u - s'/2) / sqrt(1 - 2 s'^+)
 *   I3  |beta'| <= 2 x_p + c m_perp sin theta              (no 2 c x tau / nu in the length factor)
 *   I4  sin theta_p <= rho                                  (in the 16 m_p^2 term)
 *   I6  two-beat window: L' >= L'_lo, alpha' >= alpha'_lo, L'' <= L_Q  ->  sharper s^+, alpha'^+, s'^+, discard code 8/9
 *   I7  routing of the ytilde_p^2 term into the main term (variants "route", "routeL"), cost mu * Cre'(x_p + mu_max)
 *   PM  region 1: the term b c^2 P_m / nu (dropped in J.5.24) is kept in the L coefficient
 *   JT  region 1: the L term and the coupling term (-nu_o) CS_min are added before division by c^2 x ytilde^2
 *   WB  region 1: the second writing (L coefficient BL_-, s coefficient CS_-) is allowed on every box with C_Q >= 0,
 *       whatever the sign of Q_beta; each box keeps the writing that passes
 *   LIN the linear part CS s + CN s' is minimised over (-nu_o)_+ <= s <= s^+, 0 <= s' <= s'^+ (no sign requirement)
 *   CLIP regions 1 and 3: (W2) xh^2 <= w is used to shrink the xh interval before evaluation
 * Diagnostics only (never in a proof run): OLDML, ONLYA, ONLYB, choice=, vN=lo:hi.
 * Variables, regions, bracket of E_beta, discard tests (W1)-(W4),(W9) and coupling: as in J.5.24 section 7.
 * Provenance: interval primitives, W(c), common(), cre_unit(), Hb2() and the three region brackets are copied verbatim
 * from r12cert.c (round126/r12, the second implementation of the J.5.24 second constant group).  Everything else is
 * written for s13 from s13 PROOF.md.
 * Rounding: FE_UPWARD throughout; lower ends computed as -((-a) op b); sqrt widened by one ulp each side.
 * Build: gcc -O2 -frounding-math -ffp-contract=off -o s14cert s14cert.c -lm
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
    /* s14 fast path (bit-identical to the general case): both factors nonnegative and finite */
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
    /* s14 fast path (bit-identical to the general case): a >= 0 finite, b > 0 finite */
    if (a.lo >= 0 && b.lo > 0 && a.hi < INFINITY && b.hi < INFINITY) return mk(-((-a.lo) / b.hi), a.hi / b.lo);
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
static long REVIEW_NDIFF = 0;
static inline double up(I a) { return isnan(a.hi) ? INFINITY : a.hi; }
static inline double lw(I a) { return isnan(a.lo) ? -INFINITY : a.lo; }

/* constants (intervals, from exact fractions) */
static I S23, S6, ONE3, TWO3, FOUR3, EIGHT3, R6, C422, S3H, F34;
static I BETA, KK, RHO0, LAM, INVBETA, KOVB, KC, THS, THSB, T3, S5c, LIN8;
#define MAXG 8
static I H4G[MAXG], H5G[MAXG]; static int NH4 = 1, NH5 = 1;
static int KIND = 0;
/* switches (all 1 for the proof; 0 only for the mutation tests) */
static int U1 = 1, U2 = 1, U3 = 1, U4 = 1, U6 = 1, U7 = 1, UPM = 1, UJT = 1, MIX = 1, NIT = 2, OLDML = 0, UWB = 1, ONLYA = 0, ONLYB = 0, ULIN = 1, UCLIP = 1;
/* s14: QT = Q_beta also evaluated in a per-region form with less dependency (intersected with the generic form);
        UCY / UCN = the U-cap (W12): from U > 0 with Q = Q_beta - 3 u_perp and u_perp = nu_o + s,
        (3b - b_s) s < L + b Q_beta - 3 b nu_o - K,  K = k c^2 x yt^2 (UCY) or K = 0 (UCN, lemma 7 hypothesis only);
        discard code 10 when L + b Q_beta - K - b_s nu_o < 0 on the whole box (no s >= -nu_o is left). */
static int UQT = 1, UCAP = 2;

/* W(c) = r_Q(c) - 4 = L_Q(c)   (verbatim r12) */
static I Wof(I c) {
    I c2 = sq(c);
    I A = sub(pt(12), scal(21, c2)), B = sub(pt(48), scal(30, c2));
    I disc = add(sq(B), mul(scal(36, c2), A));
    I r = dv(add(B, sqrtnn(disc)), scal(2, A));
    return sub(r, pt(4));
}
/* s_max(c) = W (1+uB)/(4+W-bs/b), uB = c^2 (4+W)   (verbatim r12, eta_max) */
static I etamaxof(I c, I W) {
    I uB = mul(sq(c), add(pt(4), W));
    return dv(mul(W, add(pt(1), uB)), sub(add(pt(4), W), THSB));
}

typedef struct { I a, u, up1, sig, CQ, KQ, den, p, r, Ybh2, A2m, om2h, eh, BL; } Com;

/* (verbatim r12; KC = h_12 = 1 + h_2) */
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

/* ---------------- window bounds: (W9) and I1, I6 ---------------- */
typedef struct {
    int empty;
    double sp, tb, kth, upm, ubp, rhs, alo, Llo, Lhi, alphab, etapb;
} Win;

static void tbk(double sp, double *tb, double *kth) {          /* I1: tau_b, kappa_theta (upper ends) */
    if (!U1 || !(sp < 0.5)) { *tb = sp; *kth = 1.0; return; }
    I q = sqrtnn(sub(pt(1), scal(2, pt(sp))));
    *tb = up(scal(0.5, sub(pt(1), q)));
    *kth = up(dv(pt(1), add(pt(1), q)));
    if (*tb > sp) *tb = sp;                                    /* tau <= s always (J.5.22 fact 4 (a)) */
    if (*kth > 1) *kth = 1;
}

/* s14 (W13): from (M1) u <= c^2 z = 4 c^2 w and u = 4 x^2 + u_perp (published (W2), (W9)):
   u_perp <= G := 4 (c^2 w - x^2) = 4 c^2 (w - xh^2), hence s = u_perp - nu_o <= G - nu_o.  gap = an enclosure of G. */
static int UGAP = 1, DEBUGC = 0;
static void window(I c, I l, I x, I m, I yt, I nuo, Com *o, I lamA, I Qb, I gap, Win *w) {
    memset(w, 0, sizeof(*w));
    I a = o->a, nu = o->up1, r = o->r, c2 = sq(c), W = Wof(c);
    I c2z = mul(c2, scal(4, a));
    I x2 = sq(x);
    /* (W9) */
    double sp = up(etamaxof(c, W));
    I num = sub(mul(W, add(pt(1), scal(4, x2))), mul(LIN8, l));
    I den = sub(sub(add(pt(4), W), THSB), mul(W, c2z));
    if (den.lo > 0) { double e2 = up(dv(num, den)); if (e2 < sp) sp = e2; }
    if (UCAP) {                                                 /* s14 (W12), the U-cap */
        I K = UCAP == 2 ? mul(mul(KK, c2), mul(x, sq(yt))) : pt(0);
        I LbQ = sub(add(scal(4, l), mul(BETA, Qb)), K);
        if (up(sub(LbQ, mul(THS, nuo))) < 0) { w->empty = 10; return; }
        double su = up(dv(sub(LbQ, scal(3, mul(BETA, nuo))), sub(scal(3, BETA), THS)));
        if (su < sp) sp = su;
    }
    if (UGAP) {                                                 /* s14 (W13) */
        if (up(gap) < 0) { w->empty = 2; return; }              /* this is (W2) */
        double sg = up(sub(gap, nuo));
        if (sg < sp) sp = sg;
    }
    if (sp < 0 || up(add(nuo, pt(sp))) < 0) { w->empty = 5; return; }
    I uB = mul(c2, add(pt(4), W));
    I alphamax = add(mul(W, add(pt(1), uB)), scal(3, uB));
    I zmax = add(pt(4), W);
    I base8 = add(add(scal(8, l), scal(4, sq(l))), Qb);       /* 2L + L^2/4 + Q_beta */
    I om2 = mul(sq(yt), o->om2h);
    I zb = sub(add(add(add(scal(24, mul(a, m)), scal(24, sq(m))), scal(12, x2)), scal(4, om2)), sq(yt));
    double mnu = -nuo.hi; if (mnu < 0) mnu = 0;                /* lower end of (-nu_o)_+ */
    double tb, kth, upm, ubp, rhs, alo, Llo, Lhi;
    for (int it = 0; ; it++) {
        tbk(sp, &tb, &kth);
        upm = fmin(up(mul(c2z, pt(tb))), up(add(pt(sp), nuo)));
        if (UGAP && up(gap) < upm) upm = up(gap);                  /* s14 (W13) */
        if (upm < 0) upm = 0;
        I lamT = add(lamA, pt(tb));
        ubp = up(dv(mul(c2, add(mul(scal(4, x2), sq(r)), mul(sq(lamT), pt(upm)))), sq(nu))); if (ubp < 0) ubp = 0;
        rhs = up(add(W, mul(add(W, pt(3)), pt(ubp))));
        alo = 0; Llo = 0; Lhi = up(W);
        if (!U6) break;
        double z1 = lw(sub(zb, pt(upm))), z2 = lw(sub(neg(zb), scal(3, pt(upm))));
        double zabs = fmax(fmax(z1, z2), 0.0);
        alo = lw(dv(mul(c2, sq(pt(zabs))), scal(12, sq(nu)))); if (!(alo > 0)) alo = 0;
        I fac = sub(pt(4), scal(3, mul(c2z, pt(kth))));
        if (fac.lo > 0) {
            I numL = add(base8, mul(fac, pt(mnu)));
            double nl = lw(numL);
            Llo = nl >= 0 ? ddn(nl, nu.hi) : ddn(nl, nu.lo);
            if (!(Llo > 0)) Llo = 0;
        }
        double slack = up(sub(sub(sub(pt(rhs), pt(alo)), scal(2, pt(Llo))), scal(0.25, sq(pt(Llo)))));   /* review patch: upper end */
        { double slo = lw(sub(sub(sub(pt(rhs), pt(alo)), scal(2, pt(Llo))), scal(0.25, sq(pt(Llo))))); if (slo < 0 && !(slack < 0)) REVIEW_NDIFF++; }
        if (slack < 0) { w->empty = 8; return; }                 /* alpha' + (4+W) s' + 2L' + L'^2/4 <= rhs impossible */
        if (Llo > up(W)) { w->empty = 9; return; }               /* L' <= L_Q impossible */
        double R = up(sub(pt(rhs), pt(alo)));
        Lhi = fmin(up(W), up(sub(scal(2, sqrtnn(add(pt(4), pt(R)))), pt(4))));
        if (it >= NIT) break;
        if (fac.lo > 0) {
            double sn = up(dv(sub(mul(nu, pt(Lhi)), base8), pt(fac.lo)));
            if (sn < 0) { w->empty = 8; return; }
            if (sn < sp) sp = sn;
            if (up(add(nuo, pt(sp))) < 0) { w->empty = 8; return; }
        }
    }
    double ab = fmin(up(alphamax), rhs);
    double ep = fmin(up(dv(alphamax, zmax)), up(dv(pt(rhs), zmax)));
    if (U6) {
        double t1 = up(sub(sub(pt(rhs), scal(2, pt(Llo))), scal(0.25, sq(pt(Llo)))));
        if (t1 < ab) ab = t1;
        double t2 = up(dv(sub(sub(sub(pt(rhs), pt(alo)), scal(2, pt(Llo))), scal(0.25, sq(pt(Llo)))), zmax));
        if (t2 < ep) ep = t2;
    }
    if (ab < 0) ab = 0; if (ep < 0) ep = 0;
    w->sp = sp; w->tb = tb; w->kth = kth; w->upm = upm; w->ubp = ubp; w->rhs = rhs; w->alo = alo; w->Llo = Llo; w->Lhi = Lhi;
    w->alphab = ab; w->etapb = ep;
}

/* ---------------- coefficients of s and s' (lemma 8' with I1-I4, I7) ---------------- */
typedef struct { double CSp, CSm, CN, gd; int nb; } Coef;   /* minima over the branches of the chosen variant */

/* variant: 0 = max (two branches), 1 = route (one), 2 = routeL (one branch, max of the two constants) */
/* s14: the variant-independent part is computed once; out[var] for var = 0..nvar-1 is bit-identical to the s13 coef1(var) */
static void coefv(I c, I x, I m, I yt, Com *o, I lamA, I Zbar, Win *w, int nvar, I h4, I h5, Coef *out) {
    I a = o->a, nu = o->up1, r = o->r;
    I c2 = sq(c), eps = sub(pt(1), c), x2 = sq(x);
    I c2z = mul(c2, scal(4, a));
    I tbI = mk(0, w->tb), tbp = pt(w->tb), ep = pt(w->etapb), upm = pt(w->upm);
    double g2 = U2 ? lw(sqrtnn(sub(pt(1), scal(2, ep)))) : lw(sub(pt(1), scal(2, ep)));
    for (int vv = 0; vv < nvar; vv++) { out[vv].gd = nz(g2); out[vv].CSp = out[vv].CSm = out[vv].CN = -INFINITY; out[vv].nb = 0; }
    if (!(g2 > 0)) return;
    I gdI = mk(g2, 1.0);
    I nuh3 = mul(nu, S5c);
    I Us = dv(mul(eps, add(pt(1), dv(pt(1), nuh3))), sub(pt(1), c2));
    I omb = dv(add(tbp, c2z), nu);
    I n2 = mul(scal(4, x2), c2z);
    I n1 = mul(scal(2, x), sqrtnn(upm));
    I br = add(add(pt(1), dv(pt(2), nuh3)), dv(scal(2, n1), nu));
    I Ut = add(mul(c, omb), mul(eps, add(mul(omb, br), mul(n2, add(dv(C422, sq(nu)), dv(S5c, nu))))));
    I Ts = dv(sub(Us, pt(0.5)), gdI);
    I Tt = dv(Ut, gdI);
    I lamT = add(lamA, tbI);
    I cm = dv(mul(c, lamT), scal(2, nu));
    I Ms = mul(mul(cm, h4), Ts);
    I Mt = mul(cm, add(mul(h4, Tt), dv(c2z, h4)));
    I omr = dv(mul(yt, sqrtnn(o->om2h)), r);                       /* |r|/p */
    I twocx = dv(mul(scal(2, c), x), nu);
    I Pt = add(Mt, mul(twocx, omr));
    I Dt = U3 ? Mt : add(Mt, twocx);
    I xbar = dv(mul(mul(c, x), r), nu);
    I Mdm = add(mul(Ms, ep), mul(Mt, tbp)), Pdm = add(mul(Ms, ep), mul(Pt, tbp));
    double rho = 1.0;
    if (U4) {
        double smax = up(add(mul(Ts, ep), mul(Tt, tbp))); if (smax > 1) smax = 1;
        I cphi = sqrtnn(sub(pt(1), pt(smax)));
        I s_ = add(add(a, pt(1)), scal(3, m));
        I fl = sub(pt(1), dv(mul(tbp, s_), sq(r)));
        double blo = lw(sub(mul(mul(cphi, scal(2, xbar)), fl), pt(up(Mdm))));
        if (blo > 0 && s_.lo > 0) { rho = up(dv(pt(up(Pdm)), pt(blo))); if (rho > 1) rho = 1; }
    }
    I Brho = add(dv(R6, h5), mul(FOUR3, pt(rho)));
    I Rh5 = mul(R6, h5);
    I kna = mul(mul(mul(KK, c2), nu), pt(w->alphab));
    I c5 = mul(sq(c2), c);
    I WV = dv(mul(mul(mul(mul(mul(KK, add(pt(1), dv(pt(1), T3))), c5), x), r), mul(upm, c2z)), sq(nu));
    I base = sub(pt(4), mul(o->sig, THS));
    I Cperp = add(scal(3, sub(pt(1), mul(o->sig, BETA))), dv(mul(mul(BETA, c2), add(scal(2, Zbar), scal(3, sq(lamT)))), nu));
    I Fperp = sub(sub(scal(3, o->KQ), scal(2, Zbar)), scal(3, sq(lamT)));
    I apm = imax0(add(a, scal(3, m)));
    I Gt = dv(mul(mul(mul(scal(12, BETA), c2), x2), sub(add(scal(2, apm), pt(2)), tbp)), nu);
    double Gtlo = Gt.lo > 0 ? Gt.lo : 0.0;
    double cpp = Cperp.hi > 0 ? Cperp.hi : 0.0;
    double mFp = -Fperp.lo > 0 ? -Fperp.lo : 0.0;
    double CQp = o->CQ.hi > 0 ? o->CQ.hi : 0.0;
    double kth = w->kth;
    I Tbp = sub(mul(pt(cpp), c2z), pt(Gtlo));
    I Tbm = sub(dv(mul(mul(c2z, mul(BETA, c2)), pt(mFp)), nu), pt(Gtlo));
    I baseM = sub(base, mul(pt(CQp), THSB));
    for (int variant = 0; variant < nvar; variant++) {
    Coef *co = &out[variant];
    I dt[2], ds[2]; int nb = 0;
    if (variant == 0) {
        dt[0] = add(mul(kna, add(scal(0.5, Dt), mul(Rh5, Pt))), WV); ds[0] = mul(mul(kna, add(pt(0.5), Rh5)), Ms);
        dt[1] = add(mul(kna, mul(Brho, Pt)), WV);                     ds[1] = mul(mul(kna, Brho), Ms);
        nb = 2;
    } else {
        I mumax = variant == 1 ? add(scal(0.5, Mdm), mul(Rh5, Pdm)) : scal(0.5, Mdm);
        mumax = pt(up(mumax));
        I A_ = mul(BETA, sub(pt(1), c2)), kk = mul(mul(KK, c2), KC);
        I denX = sub(A_, mul(mul(kk, sq(eps)), add(xbar, mumax)));
        if (!(denX.lo > 0)) continue;
        I Y2 = mul(sq(yt), o->Ybh2);
        I Gp = dv(mul(mul(mul(sq(A_), kk), c2), Y2), mul(nu, sq(denX)));
        I P0x = dv(mul(mul(mul(mul(mul(KK, c2), add(pt(1), dv(pt(1), T3))), c2), mumax), mul(upm, c2z)), nu);
        if (variant == 1) {
            dt[0] = add(add(add(mul(kna, mul(Brho, Pt)), mul(Gp, add(scal(0.5, Mt), mul(Rh5, Pt)))), WV), P0x);
            ds[0] = add(mul(mul(kna, Brho), Ms), mul(mul(Gp, add(pt(0.5), Rh5)), Ms));
        } else {
            I kmax = mk(fmax(Rh5.lo, Brho.lo), fmax(Rh5.hi, Brho.hi));
            dt[0] = add(add(add(mul(kna, mul(kmax, Pt)), mul(Gp, scal(0.5, Mt))), WV), P0x);
            ds[0] = add(mul(mul(kna, kmax), Ms), mul(mul(Gp, pt(0.5)), Ms));
        }
        nb = 1;
    }
    double csp = INFINITY, csm = INFINITY, cn = INFINITY;
    if (DEBUGC) fprintf(stderr, "var %d: base=%.4g baseM=%.4g kth=%.4g Tbp=%.4g Tbm=%.4g kna=%.4g Ts=%.4g Tt=%.4g Ms=%.4g Mt=%.4g Pt=%.4g rho=%.4g WV=%.4g Gt=%.4g cpp=%.4g mFp=%.4g dt0=%.4g dt1=%.4g ds0=%.4g ds1=%.4g Us=%.4g Ut=%.4g gd=%.4g\n",
        variant, base.lo, baseM.lo, kth, Tbp.hi, Tbm.hi, kna.hi, Ts.hi, Tt.hi, Ms.hi, Mt.hi, Pt.hi, rho, WV.hi, Gtlo, cpp, mFp, dt[0].hi, nb > 1 ? dt[1].hi : 0.0, ds[0].hi, nb > 1 ? ds[1].hi : 0.0, Us.hi, Ut.hi, g2);
    for (int i = 0; i < nb; i++) {
        double tp = up(add(Tbp, dt[i])); tp = tp > 0 ? tp : 0.0;
        double tm = up(add(Tbm, dt[i])); tm = tm > 0 ? tm : 0.0;
        double v1 = nz(lw(sub(base, mul(pt(kth), pt(tp)))));
        double v2 = nz(lw(sub(baseM, mul(pt(kth), pt(tm)))));
        double v3 = nz(lw(sub(mul(THS, nu), ds[i])));
        if (v1 < csp) csp = v1; if (v2 < csm) csm = v2; if (v3 < cn) cn = v3;
    }
    co->CSp = csp; co->CSm = csm; co->CN = cn; co->nb = nb;
    }
}

/* ---- evaluation of a box ---- */
typedef struct {
    int empty, pass, choice;
    double score;
    double bracket, bracket0, CQ, A2m, den, mL, S2, CSp, CSm, CN, gd, N2, V0; int needP, needM, wr;
    Win w;
} Out;

static int CHOICE = -1;    /* -1: best of all (variant, h4, h5); otherwise the fixed index */

static void evalbox(I *v, Out *R) {
    memset(R, 0, sizeof(*R));
    I c = v[0], l = v[1], th = v[5], nuo = v[6];
    I a = add(l, pt(1));
    I W = Wof(c);
    I x, m, yt, xh;
    I c2 = sq(c);
    if (KIND != 1 && UCLIP) {                       /* (W2): xh^2 <= w, so only xh <= sqrt(w) matters */
        I cap = sqrtnn(a);
        if (v[2].lo > cap.hi) { R->empty = 2; return; }
        if (v[2].hi > cap.hi) { v[2].hi = cap.hi; }
    }
    if (KIND == 0) { xh = v[2]; x = mul(c, xh); m = mul(v[3], x); yt = mul(v[4], x); }
    else if (KIND == 1) {
        I yh = v[2], xi = v[3];
        xh = mul(xi, yh);
        I cap = sqrtnn(a);
        if (xh.lo > cap.hi) { R->empty = 2; return; }
        if (xh.hi > cap.hi) xh.hi = cap.hi;
        x = mul(c, xh); m = mul(c, v[4]); yt = mul(c, yh);
    } else {
        xh = v[2]; x = mul(c, xh); m = mul(c, v[3]); yt = mul(v[4], x);
        if (sub(sq(v[3]), sq(xh)).hi < 0) { R->empty = 7; return; }
    }
    I Qb = add(scal(12, sub(sq(m), sq(x))), sq(yt));
    if (UQT) {                                       /* s14: the same Q_beta = 12(m^2 - x^2) + yt^2 in the region's own variables */
        I QT;
        if (KIND == 0) QT = mul(sq(x), add(scal(12, sub(sq(v[3]), pt(1))), sq(v[4])));              /* x^2 (12(sig^2-1) + psi^2) */
        else if (KIND == 1) QT = mul(c2, add(scal(12, sq(v[4])), mul(sq(v[2]), sub(pt(1), scal(12, sq(v[3]))))));  /* c^2 (12 mh^2 + yh^2 (1-12 xi^2)) */
        else QT = mul(c2, add(scal(12, sq(v[3])), mul(sq(xh), sub(sq(v[4]), pt(12)))));        /* c^2 (12 mh^2 + xh^2 (psi^2-12)) */
        if (QT.lo > Qb.lo) Qb.lo = QT.lo;
        if (QT.hi < Qb.hi) Qb.hi = QT.hi;
        /* region 3 has |m| >= x (so Q_beta >= yt^2); region 1 has |m| <= x (so Q_beta <= yt^2) */
        I yt2 = sq(yt);
        if (KIND == 2 && yt2.lo > Qb.lo) Qb.lo = yt2.lo;
        if (KIND == 0 && yt2.hi < Qb.hi) Qb.hi = yt2.hi;
        if (Qb.lo > Qb.hi) { R->empty = 11; return; }                                   /* cannot happen for real points */
    }
    if (sub(W, scal(4, l)).hi < 0) { R->empty = 1; return; }                          /* (W1) */
    if (sub(a, sq(xh)).hi < 0) { R->empty = 2; return; }                              /* (W2) */
    if (sub(add(a, scal(3, m)), scal(4, mul(c, sq(xh)))).hi < 0) { R->empty = 3; return; }   /* (W3) */
    I nur = add(pt(1), scal(4, sq(x)));
    I r4 = sub(sub(sub(add(mul(W, nur), mul(add(W, pt(3)), nuo)), scal(8, l)), scal(4, sq(l))), Qb);
    if (r4.hi < 0) { R->empty = 4; return; }                                           /* (W4) */
    Com o = common(c, l, x, m, yt, th, nuo);
    I alpha = add(scal(12, sq(m)), sq(yt));
    I lamA = add(a, sqrtnn(mul(F34, alpha)));                                         /* Lambda_A^+ */
    I Zbar = add(scal(2, mul(a, sqrtnn(alpha))), mul(S3H, add(alpha, scal(4, sq(x))))); /* Lambda_Z^+ */
    I gap = scal(4, mul(c2, sub(a, sq(xh))));                                          /* s14 (W13): 4 c^2 (w - xh^2) */
    window(c, l, x, m, yt, nuo, &o, lamA, Qb, gap, &R->w);
    if (R->w.empty) { R->empty = R->w.empty; return; }
    /* Writing A (first writing): C_Q Q_beta - C_perp u_perp, L coefficient 2 - g nu + L/4 (+ Phat), s coefficient CS_+;
       needs Q_beta >= 0 on the box for the C_Q phi term.
       Writing B (second writing): C_Q Q + (b c^2 F_perp / nu) u_perp, with C_Q Q >= (C_Q/b)(k c^2 x yt^2 - L - b_s s)
       from U > 0 and C_Q >= 0; L coefficient BL_- (+ Phat), s coefficient CS_-.  It needs only C_Q >= 0 (any sign of Q_beta). */
    I VA = mk(-INFINITY, INFINITY), VB = mk(-INFINITY, INFINITY), Nn;
    double mLA = INFINITY, mLB = INFINITY;
    int availA = 1, availB = 0, oldBoth = 0;
    int isG1 = (KIND == 0);
    I s2 = add(sub(pt(2), o.sig), l);
    if (KIND == 0) {
        I rho = v[3], psi = v[4], th2 = sq(th);
        I t1 = neg(mul(add(add(scal(20, mul(a, rho)), scal(4, mul(sq(rho), x))), x), th2));
        I t2 = mul(sub(add(scal(8, mul(a, rho)), scal(8, mul(sq(rho), x))), scal(6, x)), o.om2h);
        I t3 = neg(mul(mul(add(scal(12, a), scal(4, m)), S23), mul(mul(th, psi), o.om2h)));
        I t4 = neg(dv(mul(scal(4, sub(a, m)), mul(mul(th2, th), psi)), S6));
        I t5 = mul(FOUR3, mul(mul(sq(psi), x), sq(o.eh)));
        I Hb1 = add(add(add(add(t1, t2), t3), t4), t5);
        I val = add(mul(dv(BETA, o.up1), Hb1), sub(mul(o.sig, KK), mul(KK, cre_unit(c, &o))));
        I Qh = add(scal(12, sub(sq(rho), pt(1))), sq(psi));
        I dd = mul(mul(sq(psi), xh), mul(c2, c));
        double ratlo = 0.0;
        if (Qh.lo > 0 && dd.hi > 0) ratlo = -((-Qh.lo) / dd.hi);
        if (dd.hi == 0 && Qh.lo > 0) ratlo = INFINITY;
        double cq = o.CQ.lo;
        I Phat = pt(0);
        if (UPM) {
            I t = add(add(scal(3, a), pt(1)), scal(6, m));
            double tl = fmax(t.lo, add(a, pt(1)).lo);                  /* 3w+1+6m >= w+1 by (W3) */
            Phat = dv(mul(mul(scal(3, mul(BETA, c2)), sq(x)), mk(tl, t.hi)), o.up1);
        }
        Nn = mul(mul(sq(psi), mul(sq(xh), xh)), mul(sq(c2), c));        /* c^2 x yt^2 = c^5 psi^2 xh^3 */
        if (UWB) {
            availA = (Qh.lo >= 0) && !ONLYB; availB = (cq >= 0) && !ONLYA;      /* ONLYA/ONLYB: for numerical checks only */
            if (availA) {
                double philo = fmin(KOVB.lo, ratlo);
                I cqphi = (cq >= 0 && philo >= 0) ? mk(mdn(cq, philo), INFINITY) : mk(-INFINITY, INFINITY);
                VA = add(val, cqphi); mLA = lw(add(s2, Phat));
            }
            if (availB) { VB = add(val, mk(mdn(cq, KOVB.lo), INFINITY)); mLB = lw(add(o.BL, Phat)); }
        } else {
            /* J.5.24 rule: the writing is fixed by the sign of Q_beta; a box on which the sign changes needs both */
            double philo = fmin(KOVB.lo, ratlo);
            if (Qh.hi < 0) philo = KOVB.lo;
            I cqphi = (cq >= 0 && philo >= 0) ? mk(mdn(cq, philo), INFINITY) : mk(-INFINITY, INFINITY);
            VA = add(val, cqphi);
            int nP = !(Qh.hi < 0), nM = !(Qh.lo >= 0);
            double mL = INFINITY;
            if (nP) mL = fmin(mL, lw(add(s2, Phat)));
            if (nM) mL = fmin(mL, lw(add(o.BL, Phat)));
            if (OLDML) mL = fmin(o.BL.lo, s2.lo);          /* regression only: the J.5.24 certificate's rule */
            mLA = mL; availA = 1; availB = 0; oldBoth = (nP ? 1 : 0) | (nM ? 2 : 0);
        }
    } else {
        I kap = mul(KK, c2);
        I H = add(mul(dv(mul(BETA, c2), o.up1), Hb2(o.a, x, m, yt, th, o.om2h, o.eh)),
                  mul(mul(kap, x), sub(o.sig, cre_unit(c, &o))));
        if (KIND == 1) {
            I yh = v[2], xi = v[3], mh = v[4];
            double mr = 0.0;
            I mh2 = sq(mh), yh2 = sq(yh);
            if (mh2.lo > 0 && yh2.hi > 0) mr = -((-12.0 * mh2.lo) / yh2.hi);
            if (mr < 0) mr = 0;
            I Qn = sub(pt(1), scal(12, sq(xi)));
            Qn.lo = -((-Qn.lo) - mr);
            if (Qn.lo < 0) Qn.lo = 0;
            Qn.hi = INFINITY;
            double cq = o.CQ.lo;
            I cqQ = (cq >= 0) ? mk(mdn(cq, Qn.lo), INFINITY) : mk(-INFINITY, INFINITY);
            VA = add(cqQ, H);
        } else VA = add(o.CQ, H);
        availA = 1; availB = 0; oldBoth = 1;
        Nn = sq(yt);
    }
    R->S2 = nz(s2.lo);
    /* coefficients for every (variant, h4, h5) */
    int nvar = U7 ? 3 : 1, ntot = nvar * NH4 * NH5;
    Coef cos_[64];
    for (int k = 0; k < ntot && k < 64; k += nvar) {
        int i4 = (k / nvar) % NH4, i5 = k / (nvar * NH4);
        coefv(c, x, m, yt, &o, lamA, Zbar, &R->w, nvar, H4G[i4], H5G[i5], &cos_[k]);
    }
    if (CHOICE >= 0) for (int k = 0; k < ntot && k < 64; k++) if (k != CHOICE) { cos_[k].CSp = cos_[k].CSm = cos_[k].CN = cos_[k].gd = -INFINITY; }
    double mnu = -nuo.hi; if (mnu < 0) mnu = 0;
    R->CQ = nz(o.CQ.lo); R->A2m = nz(o.A2m.lo); R->den = nz(o.den.lo);
    int common_ok = (R->CQ >= 0) && (R->A2m >= 0) && (R->den > 0) && (R->S2 >= 0);
    double cs_common = fmin(fmin(R->CQ, R->A2m), fmin(R->den, R->S2));
    /* options: 0 = writing A, 1 = writing B */
    double bestscore = -INFINITY; int bestw = -1;
    for (int wr = 0; wr < 2; wr++) {
        if (wr == 0 && !availA) continue;
        if (wr == 1 && !availB) continue;
        int useP = (wr == 0) ? (oldBoth ? (oldBoth & 1) : 1) : 0;
        int useM = (wr == 1) ? 1 : (oldBoth & 2) ? 1 : 0;
        if (oldBoth == 2) useP = 0;                       /* J.5.24 rule, box with Q_beta < 0 throughout */
        double mL = (wr == 0) ? mLA : mLB;
        I V = (wr == 0) ? VA : VB;
        if (ULIN && UJT) {
            /* E >= Nn V + L mL + CS s + CN s'  with  s in [(-nu_o)_+, s^+], s' in [0, s'^+]: minimise the linear part */
            double NL = 0.0;
            if (isG1) NL = mL >= 0 ? mdn(4.0 * l.lo, mL) : mdn(4.0 * l.hi, mL);
            double V0 = nz(V.lo);
            double bbest = -INFINITY; int kb = -1; double N2b = -INFINITY;
            for (int k = 0; k < ntot && k < 64; k++) {
                if (CHOICE >= 0 && k != CHOICE) continue;
                if (!(cos_[k].gd > 0)) continue;
                double cs = INFINITY;
                if (useP) cs = fmin(cs, cos_[k].CSp);
                if (useM) cs = fmin(cs, cos_[k].CSm);
                double cn = cos_[k].CN;
                double ls = (cs >= 0) ? (MIX ? mdn(mnu, cs) : 0.0) : mdn(cs, R->w.sp);
                double ln = (cn >= 0) ? 0.0 : mdn(cn, R->w.etapb);
                double N2 = -((-(-((-NL) - ls))) - ln);
                double tq;
                if (N2 >= 0) tq = (Nn.hi > 0 && Nn.hi < INFINITY) ? ddn(N2, Nn.hi) : (Nn.hi == 0 ? INFINITY : 0.0);
                else tq = (Nn.lo > 0) ? ddn(N2, Nn.lo) : -INFINITY;
                double bl = -((-V0) - tq);
                if (kb < 0 || bl > bbest) { bbest = bl; kb = k; N2b = N2; }
            }
            int pass = common_ok && kb >= 0 && (bbest >= 0);
            double s = fmin(bbest, cs_common);
            double key = pass ? INFINITY : s;
            if (bestw < 0 || key > bestscore || (pass && !R->pass)) {
                bestscore = key; bestw = wr;
                R->pass = pass; R->score = s; R->bracket = bbest; R->bracket0 = V0; R->N2 = N2b; R->mL = mL;
                if (kb >= 0) { R->CSp = cos_[kb].CSp; R->CSm = cos_[kb].CSm; R->CN = cos_[kb].CN; R->gd = cos_[kb].gd; }
                else { R->CSp = R->CSm = R->CN = R->gd = -INFINITY; }
                R->choice = kb; R->V0 = V0; R->needP = useP; R->needM = useM; R->wr = wr;
            }
            continue;
        }
        /* best coefficient choice for this option */
        Coef best; best.CSp = best.CSm = best.CN = best.gd = -INFINITY; double bsc = -INFINITY; int bi = -1;
        for (int k = 0; k < ntot && k < 64; k++) {
            if (CHOICE >= 0 && k != CHOICE) continue;
            double sc = cos_[k].CN;
            if (useP && cos_[k].CSp < sc) sc = cos_[k].CSp;
            if (useM && cos_[k].CSm < sc) sc = cos_[k].CSm;
            if (bi < 0 || sc > bsc) { bsc = sc; best = cos_[k]; bi = k; }
        }
        double cmin = INFINITY;
        if (useP) cmin = fmin(cmin, best.CSp);
        if (useM) cmin = fmin(cmin, best.CSm);
        double V0 = nz(V.lo);
        double b0 = V0;
        if (isG1) {
            double Lt;
            if (mL >= 0) Lt = (Nn.hi > 0) ? ddn(mdn(4.0 * l.lo, mL), Nn.hi) : 0.0;
            else Lt = -INFINITY;
            b0 = -((-b0) - Lt);
        }
        double bl, N2 = 0;
        int coup = MIX && cmin >= 0 && mnu > 0;
        if (isG1 && UJT) {
            N2 = mL >= 0 ? mdn(4.0 * l.lo, mL) : mdn(4.0 * l.hi, mL);
            if (coup) N2 = -((-N2) - mdn(mnu, cmin));
            double t;
            if (N2 >= 0) t = (Nn.hi > 0 && Nn.hi < INFINITY) ? ddn(N2, Nn.hi) : (Nn.hi == 0 ? INFINITY : 0.0);
            else t = (Nn.lo > 0) ? ddn(N2, Nn.lo) : -INFINITY;
            bl = -((-V0) - t);
        } else {
            bl = b0;
            if (coup && Nn.hi > 0 && Nn.hi < INFINITY && bl > -INFINITY) {
                double addv = ddn(mdn(mnu, cmin), Nn.hi);
                bl = -((-bl) - addv);
            }
            if (isG1 && mL < 0) bl = -INFINITY;     /* J.5.24 rule: region 1 needs a nonnegative L coefficient */
        }
        int pass = common_ok && (bl >= 0) && (best.gd > 0) && (best.CN >= 0) && (!useP || best.CSp >= 0) && (!useM || best.CSm >= 0);
        double s = fmin(bl, cs_common);
        if (useP && best.CSp < s) s = best.CSp;
        if (useM && best.CSm < s) s = best.CSm;
        if (best.CN < s) s = best.CN;
        if (best.gd < s) s = best.gd;
        double key = pass ? INFINITY : s;
        if (bestw < 0 || key > bestscore || (pass && !R->pass)) {
            bestscore = key; bestw = wr;
            R->pass = pass; R->score = s; R->bracket = bl; R->bracket0 = b0; R->N2 = N2; R->mL = mL;
            R->CSp = best.CSp; R->CSm = best.CSm; R->CN = best.CN; R->gd = best.gd; R->choice = bi; R->V0 = V0;
            R->needP = useP; R->needM = useM; R->wr = wr;
        }
    }
    if (bestw < 0) { R->pass = 0; R->score = -INFINITY; R->bracket = R->bracket0 = -INFINITY; R->wr = -1; }
}

typedef struct { I v[7]; int d; int pre; Out R; } Box;   /* s14: pre = 1 if R already holds evalbox(v) (trial split reuse) */

static int parsefrac(const char *s, long *p, long *q) {
    char *e; *p = strtol(s, &e, 10); *q = 1;
    if (*e == '/') *q = strtol(e + 1, &e, 10);
    return *q > 0;
}
static I fracs(const char *s) { long p, q; parsefrac(s, &p, &q); return frac(p, q); }

static void setconst(const char *b, const char *k, const char *g, const char *lam, const char *bs, const char *h2, const char *h3,
                     const char *h4list, const char *h5list) {
    BETA = fracs(b); KK = fracs(k); RHO0 = fracs(g); LAM = fracs(lam); THS = fracs(bs);
    T3 = fracs(h2); S5c = fracs(h3);
    char buf[256]; strncpy(buf, h4list, 255); buf[255] = 0; NH4 = 0;
    for (char *tk = strtok(buf, ","); tk && NH4 < MAXG; tk = strtok(NULL, ",")) H4G[NH4++] = fracs(tk);
    strncpy(buf, h5list, 255); buf[255] = 0; NH5 = 0;
    for (char *tk = strtok(buf, ","); tk && NH5 < MAXG; tk = strtok(NULL, ",")) H5G[NH5++] = fracs(tk);
    S23 = sqrtnn(frac(2, 3)); S6 = sqrtnn(pt(6)); ONE3 = frac(1, 3); TWO3 = frac(2, 3); FOUR3 = frac(4, 3); EIGHT3 = frac(8, 3);
    R6 = dv(sqrtnn(pt(6)), pt(3));
    C422 = add(pt(4), scal(2, sqrtnn(pt(2))));
    S3H = scal(0.5, sqrtnn(pt(3)));
    F34 = frac(3, 4);
    INVBETA = dv(pt(1), BETA); KOVB = dv(KK, BETA); THSB = dv(THS, BETA);
    LIN8 = sub(pt(8), scal(4, INVBETA));
    KC = add(pt(1), T3);
}

static const char *opt(int argc, char **argv, const char *key, const char *def) {
    size_t n = strlen(key);
    for (int i = 1; i < argc; i++) if (!strncmp(argv[i], key, n) && argv[i][n] == '=') return argv[i] + n + 1;
    return def;
}

int main(int argc, char **argv) {
    fesetround(FE_UPWARD);
    if (argc < 3) {
        fprintf(stderr, "usage: s13cert box|point G1|G2a|G2b c=lo:hi b= k= g= lam= bs= h2= h3= h4=list h5=list depth= tl= flags=I1,I2,I3,I4,I6,I7,PM,JT,MIX,WB,LIN,CLIP nit= choice=\n");
        return 2;
    }
    int point = !strcmp(argv[1], "point");
    KIND = !strcmp(argv[2], "G1") ? 0 : !strcmp(argv[2], "G2a") ? 1 : 2;
    setconst(opt(argc, argv, "b", "11/16"), opt(argc, argv, "k", "19"), opt(argc, argv, "g", "33/32"), opt(argc, argv, "lam", "4"),
             opt(argc, argv, "bs", "5/16"), opt(argc, argv, "h2", "1/8"), opt(argc, argv, "h3", "4"), opt(argc, argv, "h4", "1/4,1/2"),
             opt(argc, argv, "h5", "25/16"));
    const char *fl = opt(argc, argv, "flags", "I1,I2,I3,I4,I6,I7,PM,JT,MIX,WB,LIN,CLIP,QT,UCY,GAP");
    U1 = !!strstr(fl, "I1"); U2 = !!strstr(fl, "I2"); U3 = !!strstr(fl, "I3"); U4 = !!strstr(fl, "I4"); U6 = !!strstr(fl, "I6");
    U7 = !!strstr(fl, "I7"); UPM = !!strstr(fl, "PM"); UJT = !!strstr(fl, "JT"); MIX = !!strstr(fl, "MIX"); OLDML = !!strstr(fl, "OLDML"); UWB = !!strstr(fl, "WB"); ONLYA = !!strstr(fl, "ONLYA"); ONLYB = !!strstr(fl, "ONLYB"); ULIN = !!strstr(fl, "LIN"); UCLIP = !!strstr(fl, "CLIP");
    UQT = !!strstr(fl, "QT"); UGAP = !!strstr(fl, "GAP"); UCAP = strstr(fl, "UCY") ? 2 : strstr(fl, "UCN") ? 1 : 0;
    NIT = atoi(opt(argc, argv, "nit", "4"));
    CHOICE = atoi(opt(argc, argv, "choice", "-1"));
    DEBUGC = !!getenv("S14DEBUG");
    if (!strcmp(argv[1], "one")) {
        /* s14 diagnostics: stdin lines of 14 doubles (lo hi for the 7 variables); prints the box evaluation */
        double z[14];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6],
                     &z[7], &z[8], &z[9], &z[10], &z[11], &z[12], &z[13]) == 14) {
            I v[7]; for (int i = 0; i < 7; i++) v[i] = mk(z[2 * i], z[2 * i + 1]);
            Out R; evalbox(v, &R);
            printf("empty=%d pass=%d wr=%d choice=%d bracket=%.6g V0=%.6g N2=%.6g CQ=%.4g den=%.4g mL=%.5g A2m=%.4g S2=%.4g CS+=%.5g CS-=%.5g CN=%.5g gd=%.4g"
                   " | sp=%.5g tb=%.5g kth=%.5g upm=%.5g ubp=%.5g rhs=%.5g alo=%.5g Llo=%.5g Lhi=%.5g ab=%.5g ep=%.5g\n",
                   R.empty, R.pass, R.wr, R.choice, R.bracket, R.V0, R.N2, R.CQ, R.den, R.mL, R.A2m, R.S2, R.CSp, R.CSm, R.CN, R.gd,
                   R.w.sp, R.w.tb, R.w.kth, R.w.upm, R.w.ubp, R.w.rhs, R.w.alo, R.w.Llo, R.w.Lhi, R.w.alphab, R.w.etapb);
        }
        return 0;
    }
    if (point) {
        /* stdin: lines of 7 doubles; prints the requirement lower bounds and the window quantities */
        double z[7];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6]) == 7) {
            I v[7]; for (int i = 0; i < 7; i++) v[i] = pt(z[i]);
            Out R; evalbox(v, &R);
            printf("%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d %d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d %d\n",
                   R.empty, R.bracket0, R.bracket, R.CQ, R.den, R.mL, R.A2m, R.S2, R.CSp, R.CSm, R.CN, R.gd, R.needP, R.needM, R.choice,
                   R.w.sp, R.w.tb, R.w.kth, R.w.upm, R.w.ubp, R.w.rhs, R.w.alo, R.w.Llo, R.w.Lhi, R.w.alphab, R.w.etapb, R.N2, R.V0, R.wr, R.pass);
        }
        return 0;
    }
    const char *cs = opt(argc, argv, "c", "38/125:1/3");
    char cbuf[128]; strncpy(cbuf, cs, 127); cbuf[127] = 0; char *colon = strchr(cbuf, ':'); if (!colon) { fprintf(stderr, "c=lo:hi\n"); return 2; }
    *colon = 0;
    I clo = fracs(cbuf), chi = fracs(colon + 1);
    int maxdepth = atoi(opt(argc, argv, "depth", "60")); int tlim = atoi(opt(argc, argv, "tl", "540"));
    I C = mk(clo.lo, chi.hi);
    I Chi = pt(C.hi);
    if (sq(LAM).lo < 12 || sub(pt(48), scal(138, sq(Chi))).lo <= 0 || sub(pt(12), scal(21, sq(Chi))).lo <= 0) { fprintf(stderr, "side fail\n"); return 2; }
    /* initial box (as r12): W and s_max increasing in c, values at the right end bound the segment */
    I Wh = Wof(Chi);
    I lmax = scal(0.25, Wh);
    I amax = add(pt(1), pt(lmax.hi));
    I xhmax = sqrtnn(amax);
    double ETAMAX = etamaxof(Chi, Wh).hi;
    I w2 = dv(pt(225), sub(pt(48), scal(138, sq(Chi))));
    I U = add(pt(1), mul(scal(4, sq(Chi)), amax));
    I mhmax = sqrtnn(add(dv(mul(w2, U), pt(12)), amax));
    I yhmax = sqrtnn(add(mul(w2, U), scal(12, amax)));
    I invL = dv(pt(1), LAM);
    Box b0; b0.d = 0;
    b0.v[0] = C; b0.v[1] = mk(0, lmax.hi);
    if (KIND == 0) { b0.v[2] = mk(0, xhmax.hi); b0.v[3] = mk(-1, 1); b0.v[4] = mk(0, LAM.hi); b0.v[5] = mk(0, 1); }
    else if (KIND == 1) { b0.v[2] = mk(0, yhmax.hi); b0.v[3] = mk(0, invL.hi); b0.v[4] = mk(-mhmax.hi, mhmax.hi); b0.v[5] = mk(0, 1); }
    else { b0.v[2] = mk(0, xhmax.hi); b0.v[3] = mk(-mhmax.hi, mhmax.hi); b0.v[4] = mk(0, LAM.hi); b0.v[5] = mk(0, 1); }
    b0.v[6] = mk(-ETAMAX, 0);
    /* optional narrowing of the initial box (diagnostics only; a proof run uses the full box) */
    for (int i = 1; i < 7; i++) {
        char key[8]; snprintf(key, sizeof key, "v%d", i);
        const char *s = opt(argc, argv, key, NULL);
        if (s) { double lo, hi; if (sscanf(s, "%lf:%lf", &lo, &hi) == 2) { b0.v[i] = mk(fmax(lo, b0.v[i].lo), fmin(hi, b0.v[i].hi)); printf("  DIAGNOSTIC: initial box narrowed in v%d\n", i); } }
    }
    double w0[7]; for (int i = 0; i < 7; i++) w0[i] = b0.v[i].hi - b0.v[i].lo;
    /* s14: part=V:K:i[/V:K:i...] runs one piece of an exact partition of the initial box (proof runs: the pieces of all
       runs must cover the box; adjacent pieces share the same endpoint double, the outer endpoints are those of the box).
       The relative widths w0 used by the bisection rule are those of the full initial box. */
    {
        const char *ps = opt(argc, argv, "part", NULL);
        if (ps) {
            char pb[256]; strncpy(pb, ps, 255); pb[255] = 0;
            for (char *tk = strtok(pb, "/"); tk; tk = strtok(NULL, "/")) {
                int V, K, ii;
                if (sscanf(tk, "%d:%d:%d", &V, &K, &ii) != 3 || V < 0 || V > 6 || K < 1 || ii < 0 || ii >= K) { fprintf(stderr, "bad part\n"); return 2; }
                double lo = b0.v[V].lo, hi = b0.v[V].hi;
                double e0 = ii == 0 ? lo : lo + (hi - lo) * (double)ii / (double)K;
                double e1 = ii + 1 == K ? hi : lo + (hi - lo) * (double)(ii + 1) / (double)K;
                if (!(e0 < e1)) { fprintf(stderr, "empty part\n"); return 2; }
                b0.v[V] = mk(e0, e1);
                printf("  PIECE v%d %d/%d [%.17g,%.17g]\n", V, ii, K, e0, e1);
            }
        }
    }
    printf("%s c=[%s] b=%s k=%s g=%s lam=%s bs=%s h2=%s h3=%s h4=%s h5=%s flags=%s nit=%d choice=%d\n", argv[2], cs,
           opt(argc, argv, "b", "11/16"), opt(argc, argv, "k", "19"), opt(argc, argv, "g", "33/32"), opt(argc, argv, "lam", "4"),
           opt(argc, argv, "bs", "5/16"), opt(argc, argv, "h2", "1/8"), opt(argc, argv, "h3", "4"), opt(argc, argv, "h4", "1/4,1/2"),
           opt(argc, argv, "h5", "25/16"), fl, NIT, CHOICE);
    printf("  s_max(chi)<=%.17g W(chi)<=%.17g\n", ETAMAX, Wh.hi);
    printf("  initial box:"); for (int i = 0; i < 7; i++) printf(" [%.17g,%.17g]", b0.v[i].lo, b0.v[i].hi); printf("\n");
    fflush(stdout);
    b0.pre = 0;
    size_t cap = 1 << 10, n = 0; Box *st = malloc(cap * sizeof(Box)); st[n++] = b0; long long nnode = 0;
    long long nev = 0, nok = 0, nemp = 0, nfail = 0; int maxd = 0;
    long long empc[16] = {0}, choicec[64] = {0}, wrc[2] = {0};
    double mn[12]; for (int i = 0; i < 12; i++) mn[i] = INFINITY;
    Box argb = b0; int argwr = -1, argch = -1; Box deepb = b0; int deepwr = -1; long long hist[64] = {0};
    time_t t0 = time(NULL); int timedout = 0; long long iter = 0;
    while (n) {
        if ((++iter & 0x3FFFF) == 0 && time(NULL) - t0 > tlim) { timedout = 1; break; }
        Box B = st[--n]; nnode++;
        if (B.d > maxd) maxd = B.d;
        Out R; if (B.pre) R = B.R; else { evalbox(B.v, &R); nev++; }
        if (R.empty) { nemp++; if (R.empty < 16) empc[R.empty]++; continue; }
        if (R.pass) {
            nok++; if (R.choice < 64) choicec[R.choice]++; if (R.wr >= 0 && R.wr < 2) wrc[R.wr]++;
            double vals[12] = { R.bracket, R.CQ, R.A2m, R.den, R.mL, R.S2, R.needP ? R.CSp : INFINITY, R.needM ? R.CSm : INFINITY,
                                R.CN, R.gd, R.bracket0, R.w.sp };
            if (vals[0] < mn[0]) { argb = B; argwr = R.wr; argch = R.choice; }
            if (B.d > deepb.d || deepwr < 0) { deepb = B; deepwr = R.wr; }
            hist[B.d < 63 ? B.d : 63]++;
            for (int i = 0; i < 11; i++) if (vals[i] < mn[i]) mn[i] = vals[i];
            if (-vals[11] < mn[11]) mn[11] = -vals[11];
            continue;
        }
        if (B.d >= maxdepth) {
            nfail++;
            if (nfail <= 5) {
                printf("  FAIL box (score %.3g):", R.score); for (int i = 0; i < 7; i++) printf(" [%.10g,%.10g]", B.v[i].lo, B.v[i].hi); printf("\n");
                printf("    reqs: bracket=%.3g (no coupling %.3g) N2=%.3g C_Q=%.3g 2(w-m)=%.3g den=%.3g mL=%.3g S2=%.3g CS+=%.3g CS-=%.3g CN=%.3g gd=%.3g choice=%d sp=%.4g\n",
                       R.bracket, R.bracket0, R.N2, R.CQ, R.A2m, R.den, R.mL, R.S2, R.needP ? R.CSp : INFINITY, R.needM ? R.CSm : INFINITY, R.CN, R.gd, R.choice, R.w.sp);
            }
            if (nfail >= 20) break;
            continue;
        }
        int k = 0; double best = -INFINITY, bw = -1;
        for (int j = 0; j < 7; j++) { double rw = (B.v[j].hi - B.v[j].lo) / w0[j]; if (rw > bw) { bw = rw; k = j; } }
        int havetrial = 0; Box tb1 = B, tb2 = B;
        if (B.d % 2 == 0) {
            for (int j = 0; j < 7; j++) {
                if (B.v[j].hi - B.v[j].lo <= 0) continue;
                double mid = 0.5 * (B.v[j].lo + B.v[j].hi);
                Box b1 = B, b2 = B; b1.v[j].hi = mid; b2.v[j].lo = mid;
                Out R1, R2; evalbox(b1.v, &R1); evalbox(b2.v, &R2);
                double s1 = R1.empty ? INFINITY : R1.score, s2 = R2.empty ? INFINITY : R2.score;
                nev += 2;
                double mnv = fmin(s1, s2) + 1e-12 * (B.v[j].hi - B.v[j].lo) / w0[j];
                if (mnv > best) { best = mnv; k = j; havetrial = 1; tb1 = b1; tb2 = b2; tb1.R = R1; tb2.R = R2; }
            }
        }
        double mid = 0.5 * (B.v[k].lo + B.v[k].hi);
        if (!(mid > B.v[k].lo && mid < B.v[k].hi)) { nfail++; continue; }
        Box b1 = B, b2 = B; b1.v[k].hi = mid; b2.v[k].lo = mid; b1.pre = b2.pre = 0;
        if (havetrial) { b1 = tb1; b2 = tb2; b1.pre = b2.pre = 1; }   /* the trial children of the chosen cut, already evaluated */
        b1.d = b2.d = B.d + 1;
        if (n + 2 > cap) { cap *= 2; st = realloc(st, cap * sizeof(Box)); }
        st[n++] = b1; st[n++] = b2;
    }
    const char *st_s = timedout ? "TIMEOUT" : (nfail ? "FAIL" : "PASS");
    printf("  review: boxes where the original lower-end slack test would discard but the upper-end test does not: %ld\n", REVIEW_NDIFF);
    printf("  tree nodes %lld, box evaluations %lld, leaves verified %lld, leaves empty %lld, max depth %d, failed %lld, %lds -> %s\n",
           nnode, nev, nok, nemp, maxd, nfail, (long)(time(NULL) - t0), st_s);
    printf("  empty by code:"); for (int i = 1; i < 16; i++) if (empc[i]) printf(" %d:%lld", i, empc[i]); printf("\n");
    printf("  passed by writing: A %lld, B %lld\n", wrc[0], wrc[1]);
    printf("  passed by choice:"); for (int i = 0; i < 64; i++) if (choicec[i]) printf(" %d:%lld", i, choicec[i]); printf("\n");
    printf("  min over verified leaves: bracket=%.4g C_Q=%.4g 2(w-m)=%.4g den=%.4g mL=%.4g S2=%.4g CS+=%.4g CS-=%.4g CN=%.4g gd=%.4g bracket(no coupling)=%.4g max s^+=%.4g\n",
           mn[0], mn[1], mn[2], mn[3], mn[4], mn[5], mn[6], mn[7], mn[8], mn[9], mn[10], -mn[11]);
    if (nok) { printf("  leaf with smallest bracket (writing %s, choice %d, depth %d):", argwr == 1 ? "B" : "A", argch, argb.d); for (int i = 0; i < 7; i++) printf(" [%.6g,%.6g]", argb.v[i].lo, argb.v[i].hi); printf("\n");
               printf("  deepest verified leaf (writing %s, depth %d):", deepwr == 1 ? "B" : "A", deepb.d); for (int i = 0; i < 7; i++) printf(" [%.6g,%.6g]", deepb.v[i].lo, deepb.v[i].hi); printf("\n");
               printf("  verified leaves by depth:"); for (int i = 0; i < 64; i++) if (hist[i]) printf(" %d:%lld", i, hist[i]); printf("\n"); }
    return timedout ? 3 : (nfail ? 1 : 0);
}
