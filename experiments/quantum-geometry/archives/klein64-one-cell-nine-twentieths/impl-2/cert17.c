/* r17: independent interval certificate for the reduced model, potential
     U = L + b(x) Q - k c^2 x min(y^2, l^2 x^2),  E = nu U' - g nu U,
   written from the text of round128/s12/PROOF.md (sections 1-9) and J.5.23 only.
   Build: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o cert17 cert17.c -lm
   Usage: cert17 REGION(1|2|3|S) DESIGN(1|2) cn cd hn hd [opts]
     opts: piece K N      split [cn/cd,hn/hd] into N equal rational pieces, run piece K (0-based)
           split J K N    additionally split initial-box variable J into N equal double pieces, run piece K
           depth D        depth limit (default 60)
           time T         time limit in seconds (default 570)
           mut NAME       k125 | khalf | b045 | noU | g43
           nod3           disable the D3 path
           verbose
   Output: one summary line; failing boxes are printed. */
#include "ia.h"

/* ---------------- constants and design ---------------- */
static I KK, GG, ELL, ELL2, S23, S6, S3, ONE3, TWO3, FOUR3, EIGHT3, R6INV, HALF;
static int NK; static I KX[8], KV[8], KS[8];
static int LOSSBIS = 0; static double CWID = 0.05; static int MUT_NOU = 0, USE_D3 = 1, VERB = 0, BOXMODE = 0, TRIAL = 0, PROF = 0; static long SCAN = 0;
static const char *MUTNAME = "none";

static void set_design(int d, const char *mut) {
    static const long D1[7][4] = {{0,1,3741,4000},{1,10,97189,100000},{1,5,47129,50000},{3,10,10977,10000},
                                  {2,5,93213,100000},{23,50,89923,100000},{3,5,53869,50000}};
    static const long D2[7][4] = {{0,1,23209,25000},{1,10,51639,50000},{1,5,48239,50000},{3,10,44499,50000},
                                  {2,5,86893,100000},{23,50,85787,100000},{3,5,102643,100000}};
    const long (*T)[4] = d == 1 ? D1 : D2;
    NK = 7;
    for (int j = 0; j < NK; j++) { KX[j] = frac(T[j][0], T[j][1]); KV[j] = frac(T[j][2], T[j][3]); }
    KK = d == 1 ? frac(14241, 625) : frac(200259, 10000);
    GG = frac(513, 512);
    ELL = pt(4.0);
    if (mut && !strcmp(mut, "k125")) KK = mul(KK, frac(5, 4));
    if (mut && !strcmp(mut, "khalf")) KK = mul(KK, frac(1, 2));
    if (mut && !strcmp(mut, "b045")) KV[0] = frac(4, 5);
    if (mut && !strcmp(mut, "g43")) GG = frac(4, 3);
    if (mut && !strcmp(mut, "noU")) MUT_NOU = 1;
    ELL2 = sq(ELL);
    for (int j = 0; j + 1 < NK; j++) KS[j] = dv(sub(KV[j + 1], KV[j]), sub(KX[j + 1], KX[j]));
    S23 = sqrtnn(frac(2, 3)); S6 = sqrtnn(pt(6)); S3 = sqrtnn(pt(3));
    ONE3 = frac(1, 3); TWO3 = frac(2, 3); FOUR3 = frac(4, 3); EIGHT3 = frac(8, 3); R6INV = dv(pt(1), S6); HALF = pt(0.5);
}
/* startup checks of PROOF section 9 (and the ones the argument needs) */
static int startup_checks(I cbar) {
    int ok = 1;
    if (!(ELL2.lo >= 12)) { printf("startup: l^2 < 12\n"); ok = 0; }
    if (!(GG.lo > 1)) { printf("startup: g <= 1\n"); ok = 0; }
    if (!(sub(frac(4, 7), sq(cbar)).lo > 0)) { printf("startup: c^2 >= 4/7\n"); ok = 0; }
    for (int j = 0; j < NK; j++) if (!(KV[j].lo > 0.5)) { printf("startup: knot %d value <= 1/2\n", j); ok = 0; }
    if (!(KX[0].lo == 0 && KX[0].hi == 0)) { printf("startup: first knot not 0\n"); ok = 0; }
    return ok;
}
/* range of the piecewise-linear b over an interval of x >= 0 */
static I brange(I x) {
    double lo = x.lo > 0 ? x.lo : 0.0, hi = x.hi;
    if (isnan(lo) || isnan(hi)) return mk(-INFINITY, INFINITY);
    I res = mk(INFINITY, -INFINITY);
    for (int j = 0; j + 1 < NK; j++) {
        double a = fmax(lo, KX[j].lo), bb = fmin(hi, KX[j + 1].hi);
        if (a > bb) continue;
        I f = add(KV[j], mul(KS[j], sub(mk(a, bb), KX[j])));
        res = hull(res, f);
    }
    if (hi >= KX[NK - 1].lo) res = hull(res, KV[NK - 1]);
    return res;
}
static I LQof(I c) {
    I c2 = sq(c);
    I A = sub(pt(12), scal(21, c2)), B = sub(pt(48), scal(30, c2));
    I disc = add(sq(B), mul(scal(36, c2), A));
    I r = dv(add(B, sqrtnn(disc)), scal(2, A));
    return sub(r, pt(4));
}

/* ---------------- derived quantities ---------------- */
typedef struct {
    I c, c2, c3, eps2, L, w, x, x2, m, y, y2, th, th2, h, rho, R, nu, vp, p2, p, xp, b, b1,
      FQ, T3, AL, C, aG, aY, den, a0, wm, LQ, W4b, Q, st, U, qh;
} D;
static void derive(D *d, I c, I L, I x, I m, I y, I th, I LQ) {
    d->c = c; d->c2 = sq(c); d->c3 = mul(d->c2, c); d->eps2 = sq(sub(pt(1), c));
    d->L = L; d->w = add(pt(1), scal(0.25, L));
    d->x = x; d->x2 = sq(x); d->m = m; d->y = y; d->y2 = sq(y); d->th = th; d->th2 = sq(th);
    d->h = clamp0(scal(0.5, sub(pt(1), d->th2)));
    d->rho = mul(d->y2, d->h); d->R = mul(th, y);
    d->nu = add(pt(1), scal(4, d->x2));
    d->vp = add(add(d->w, pt(1)), scal(3, m));
    d->p2 = add(sq(d->vp), d->rho); d->p = sqrtnn(d->p2);
    d->xp = dv(mul(mul(c, x), d->p), d->nu);
    d->b = brange(x); d->b1 = brange(d->xp);
    d->FQ = sub(sq(scal(2, add(d->w, m))), d->x2);
    d->T3 = add(add(scal(3, d->w), pt(1)), scal(6, m));
    d->AL = add(sub(add(pt(2), scal(0.25, L)), mul(GG, d->nu)),
                dv(scal(3, mul(mul(d->b1, d->c2), mul(d->x2, d->T3))), d->nu));
    d->C = add(sub(pt(1), mul(mul(GG, d->nu), d->b)), dv(mul(mul(d->b1, d->c2), d->FQ), d->nu));
    d->aG = mul(mul(d->b1, sub(pt(1), d->c2)), d->nu);
    d->aY = mul(mul(mul(KK, d->c3), x), d->p);
    d->den = sub(d->aG, mul(d->aY, d->eps2));
    d->a0 = sub(add(d->w, scal(3, m)), dv(scal(4, d->x2), c));
    d->wm = sub(d->w, m);
    d->LQ = LQ;
    d->W4b = sub(sub(mul(LQ, d->nu), scal(2, L)), scal(0.25, sq(L)));
}
/* window discards common to all regions (Q, st, U already set): returns 1 if the box is empty */
static int discard(D *d) {
    if (d->L.lo > d->LQ.hi) return 1;                                   /* W1 */
    if (sub(d->x2, mul(d->c2, d->w)).lo > 0) return 1;                  /* W2 */
    if (d->a0.hi < 0) return 1;                                          /* W3 */
    if (sub(d->Q, d->W4b).lo > 0) return 1;                             /* W4 */
    if (sub(d->R, mul(S6, d->wm)).lo > 0) return 1;                     /* W5 (also w-m>=0) */
    if (d->wm.hi < 0) return 1;                                          /* Lemma W (1) */
    if (sub(d->rho, mul(d->a0, add(d->wm, mul(S23, d->R)))).lo > 0) return 1;  /* (M) */
    if (!MUT_NOU && d->U.hi <= 0) return 1;                              /* U > 0 */
    return 0;
}

/* ---------------- K_W lower bound (Lemma W corollary + Lemma 2') ---------------- */
static int NSUB = 16;
/* T(s) = 4 s^3 - 3 s over an interval inside [-1,1] (monotone pieces split at -1/2, 1/2) */
static I Tpt(double s) { I S = pt(s); return sub(scal(4, cube(S)), scal(3, S)); }
static I Tcheb(I S) {
    I r = hull(Tpt(S.lo), Tpt(S.hi));
    if (S.lo <= 0.5 && S.hi >= 0.5) r.lo = fmin(r.lo, -1.0);
    if (S.lo <= -0.5 && S.hi >= -0.5) r.hi = fmax(r.hi, 1.0);
    return r;
}
/* min over feasible normalized eigenvalue s of A0 + A1 s + A2 s^2 + A3 T(s); uR = sqrt(2/3) R.
   returns +INF and sets *nofeas if no spectrum is possible on the box. */
static double kw_lb(I A0, I A1, I A2, I A3, I wm, I uR, int *nofeas) {
    double sa[2], sb[2]; int ns;
    double ulo = -INFINITY;
    *nofeas = 0;
    if (uR.lo > 0 && wm.hi >= 0) { ulo = -(wm.hi / uR.lo); if (isnan(ulo)) ulo = -INFINITY; }
    if (ulo > -0.5) { *nofeas = 1; return INFINITY; }
    if (ulo <= -1) { sa[0] = -1; sb[0] = 1; ns = 1; }
    else {
        I u = pt(ulo);
        I sr = mul(S3, sqrtnn(sub(pt(1), sq(u))));
        I gm = scal(0.5, sub(neg(u), sr)), gp = scal(0.5, add(neg(u), sr));
        if (gm.hi >= gp.lo) { sa[0] = ulo; sb[0] = 1; ns = 1; }
        else { sa[0] = ulo; sb[0] = fmax(gm.hi, ulo); sa[1] = fmin(gp.lo, 1.0); sb[1] = 1; ns = 2; }
    }
    double mn = INFINITY;
    for (int s = 0; s < ns; s++) {
        double a = sa[s], b = sb[s];
        double t0 = a;
        for (int i = 1; i <= NSUB; i++) {
            double t1 = (i == NSUB) ? b : a + (b - a) * ((double)i / NSUB);
            if (t1 < t0) t1 = t0;
            I S = mk(t0, t1);
            I v = add(add(A0, mul(A1, S)), add(mul(A2, sq(S)), mul(A3, Tcheb(S))));
            if (nz(v.lo) < mn) mn = nz(v.lo);
            t0 = t1;
        }
    }
    return mn;
}
/* y_+ / y  (generic) together with J1 = j1/y, J2 = j2/y and j0 */
typedef struct { I J1, J2, j0, Yp; } YJ;
static YJ yj(D *d) {
    YJ o;
    I zeta = add(add(scal(2, mul(d->w, d->m)), scal(2, sq(d->m))), d->x2);
    I hmt = sub(HALF, d->th2);                        /* h - th^2/2 = 1/2 - th^2 */
    I dd = scal(0.5, mul(d->y2, hmt));                /* d = rho/2 - R^2/4 */
    I zh = add(zeta, mul(ONE3, dd));
    I B2 = scal(2, add(d->w, d->m));
    I vp2 = sq(d->vp);
    o.J1 = dv(mul(sqrtnn(d->h), sub(mul(B2, sub(vp2, d->rho)), scal(4, mul(zh, d->vp)))), d->p2);
    o.J2 = dv(mul(mul(d->y, d->h), sub(scal(4, zh), scal(2, mul(d->vp, B2)))), d->p2);
    o.j0 = dv(sub(add(scal(3, mul(zh, vp2)), scal(2, mul(mul(B2, d->vp), d->rho))), mul(zh, d->rho)), d->p2);
    I A2m = scal(2, d->wm);
    I Y1 = add(add(scal(2, sq(o.J1)), mul(TWO3, sq(o.J2))), mul(sq(A2m), d->th2));
    Y1 = add(Y1, dv(mul(mul(mul(EIGHT3, A2m), S23), mul(mul(d->th, d->y), mul(d->h, absI(o.j0)))), d->p2));
    I f = add(mul(S23, d->h), mul(d->th2, R6INV));
    I Y2 = mul(d->y, sqrtnn(add(mul(FOUR3, mul(d->th2, d->h)), sq(f))));
    o.Yp = add(sqrtnn(clamp0(Y1)), Y2);
    return o;
}
/* K coefficients divided by y^2 (generic, R2/R3) */
static void kcoef_y(D *d, I *A0, I *A1, I *A2, I *A3) {
    I wmm = mul(d->w, d->m), m2 = sq(d->m);
    I hmt = sub(HALF, d->th2);
    *A0 = add(add(neg(mul(add(add(scal(20, wmm), scal(4, m2)), d->x2), d->th2)),
                  mul(sub(add(scal(8, wmm), scal(8, m2)), scal(6, d->x2)), d->h)),
              mul(d->y2, sq(hmt)));
    I th3y = mul(cube(d->th), d->y);
    I c4 = scal(4, d->wm);
    *A1 = mul(mul(mul(d->h, add(scal(12, d->w), scal(4, d->m))), S23), mul(d->th, d->y));
    *A2 = mul(EIGHT3, mul(mul(d->h, d->th2), d->y2));
    *A3 = mul(mul(c4, th3y), R6INV);
}
/* K coefficients divided by x y^2 (region 1; m = sg x, y = ps x) */
static void kcoef_xy(D *d, I sg, I ps, I *A0, I *A1, I *A2, I *A3) {
    I hmt = sub(HALF, d->th2);
    I t1 = add(add(scal(20, mul(d->w, sg)), scal(4, mul(sg, d->m))), d->x);
    I t2 = sub(add(scal(8, mul(d->w, sg)), scal(8, mul(sg, d->m))), scal(6, d->x));
    I ps2 = sq(ps);
    *A0 = add(add(neg(mul(t1, d->th2)), mul(t2, d->h)), mul(mul(ps2, d->x), sq(hmt)));
    I th3p = mul(cube(d->th), ps);
    I c4 = scal(4, d->wm);
    *A1 = mul(mul(mul(d->h, add(scal(12, d->w), scal(4, d->m))), S23), mul(d->th, ps));
    *A2 = mul(EIGHT3, mul(mul(d->h, d->th2), mul(ps2, d->x)));
    *A3 = mul(mul(c4, th3p), R6INV);
}

/* ---------------- D3 path (Lemma D (D3)) ---------------- */
/* Per-vertex quantities for u in a slice. All "scaled" by sc_K (the factor that makes b1 c2 K/nu scaled)
   and sc_y (the factor y^2 / Sc for Z^2 terms). Implemented generically on natural quantities with
   region-specific scale factors passed in:
     Kfac   : scaled value of b1 c2 / nu * K  = Kfac * Kv(mu)/ (y^2 * xs)  where xs = x for R1 else 1
   To keep cancellation, we compute Kv/(y^2 xs) via the cubic coefficients and the per-vertex s.        */
typedef struct { I A0, A1, A2, A3; } KC;

/* ---------------- region evaluation ---------------- */
typedef struct { long nbox, npass, nempty, nfail; int maxdepth; double minscore; } Stat;
static int REG, DES;
static double FAILBOX[6][2]; static int HAVEFAIL = 0;
static const char *why = "";

/* rest lower bound (scaled) from Lemma P / direct intervals.
   qpos: 1 if Q >= 0 on this part, 0 if Q < 0 on this part.  Sc: scale (>0, lo may be 0),
   Ls = L/Sc, Qs = Q/Sc (with any known lower bound already applied), sts = st/Sc. */
static double rest_lb(D *d, I Sc, I Ls, I Qs, I sts, int qpos) {
    I gnu = mul(GG, d->nu);
    double best = -INFINITY, v;
    /* (a) numerator */
    I N = add(mul(d->L, d->AL), mul(d->C, d->Q));
    v = add(divpos(N, Sc), mul(gnu, sts)).lo; if (nz(v) > best) best = nz(v);
    /* (b) termwise */
    v = add(add(mul(Ls, d->AL), mul(d->C, Qs)), mul(gnu, sts)).lo; if (nz(v) > best) best = nz(v);
    if (qpos) {
        /* AL >= 0: L*AL >= 0 dropped (no use of U) */
        if (d->AL.lo >= 0) { v = add(mul(d->C, Qs), mul(gnu, sts)).lo; if (nz(v) > best) best = nz(v); }
        if (!MUT_NOU) { /* Lemma P (2) with the (C - lam b) Q >= 0 part kept */
            double lam = fmin(d->AL.lo, dv(d->C, d->b).lo);
            if (lam >= 0) {
                I r = mul(add(pt(lam), gnu), sts);
                double e = mul(sub(d->C, scal(lam, d->b)), Qs).lo;
                if (e > 0) r = add(r, pt(e));
                v = r.lo; if (nz(v) > best) best = nz(v);
            }
        }
    } else if (!MUT_NOU) { /* Lemma P (3) */
        I Cp = imax0(d->C);
        I Cb = dv(Cp, d->b);
        I X = sub(d->AL, Cb);
        I r = mul(sts, add(gnu, Cb));
        if (X.lo >= 0) { double e = mdn(X.lo, Ls.lo); if (!(e >= 0)) e = 0; r = add(r, pt(e)); }
        else r = add(r, mul(Ls, X));
        v = r.lo; if (nz(v) > best) best = nz(v);
    }
    return best;
}

/* D3 path (Lemma D third bound), scaled by Sc.  Per u-slice of [1/2,1]:
     s1 = u, s2,3 = (-u +- sqrt3 sqrt(1-u^2))/2, mu_i = sqrt(2/3) R s_i, Tr R^3 = R^3 T(u)/sqrt6,
     k_i  = Kmul * Kv(mu_i)/(y^2 xs)            (scaled b1 c2 K_i / nu)
     V_i  = Z_i^2 - 4/3 z_i^2  in the cancellation-free form (checked in chk/sym_vertex.py), divided by y^2
     gh_i = h / (w - m + mu_i)  (lower bound; constraint sum t_i gh_i <= a0 / y^2, Lemma W (3))
   term1 = min_i (k_i + L1 gh_i) - L1 a0/y^2 - Cap/Sc
   term2 = min_i (k_i - kap (V_i + 4/3 (z_i - z0)^2 / y^2) + L2 gh_i) - L2 a0/y^2     (den > 0)
   with kap = kappa * y^2 / Sc.  z0, L1, L2 >= 0 are chosen at the box centre (any choice is valid). */
static int NU = 12; static int NUS = 1;
static I sv2(double u) { I U = pt(u); return scal(0.5, add(neg(U), mul(S3, sqrtnn(sub(pt(1), sq(U)))))); }
static I sv3(double u) { I U = pt(u); return scal(0.5, sub(neg(U), mul(S3, sqrtnn(sub(pt(1), sq(U)))))); }
typedef struct { I k[3], V[3], z[3], gh[3]; int ex[3]; int infeas; } VX;
static void vertices(D *d, I Kmul, I A0, I A1, I A2, I A3, YJ *Y, double ua, double ub, VX *o) {
    I sl[3];
    sl[0] = mk(ua, ub); sl[1] = hull(sv2(ua), sv2(ub)); sl[2] = hull(sv3(ua), sv3(ub));
    I TU = hull(Tpt(ua), Tpt(ub));
    o->infeas = 0;
    I B2 = scal(2, add(d->w, d->m)), A2m = scal(2, d->wm);
    I thy = mul(d->th, d->y);
    I hS = mul(d->h, S23);
    I y3 = mul(d->y2, d->y);
    I hmt = sub(HALF, d->th2);
    for (int i = 0; i < 3; i++) {
        I s = sl[i], s2 = sq(s);
        o->k[i] = mul(Kmul, add(add(A0, mul(A1, s)), add(mul(A2, s2), mul(A3, TU))));
        I wmu = add(d->wm, mul(mul(S23, thy), s));
        o->ex[i] = 0;
        if (wmu.hi < 0) { o->infeas = 1; return; }
        if (wmu.hi <= 0) { o->ex[i] = 1; continue; }     /* w-m+mu_i = 0: alpha_i = 0, t_i = 0 */
        o->gh[i] = pt(-((-d->h.lo) / wmu.hi));           /* lower bound h_lo / wmu_hi (rounded down) */
        if (o->gh[i].lo < 0) o->gh[i] = pt(0);
        I EW = dv(add(mul(mul(add(A2m, scal(2, d->vp)), hS), mul(d->th, s)),
                      mul(mul(d->y, d->h), add(mul(TWO3, d->h), sub(mul(TWO3, mul(d->th2, s2)), mul(ONE3, d->th2))))), d->p2);
        I V = add(scal(2, sq(Y->J1)), mul(TWO3, sq(Y->J2)));
        V = add(V, mul(sq(A2m), d->th2));
        V = add(V, mul(EIGHT3, mul(mul(d->h, d->th2), mul(d->y2, s2))));
        V = add(V, mul(TWO3, mul(d->y2, sq(hmt))));
        V = add(V, scal(2, mul(mul(A2m, thy), add(mul(hS, s), mul(mul(d->th2, TU), R6INV)))));
        V = sub(V, mul(FOUR3, mul(sq(d->y2), sq(EW))));
        V = add(V, scal(4, mul(mul(B2, hS), mul(thy, s))));
        V = sub(V, mul(EIGHT3, mul(mul(Y->j0, d->y), EW)));
        o->V[i] = V;
        o->z[i] = add(Y->j0, mul(y3, EW));
    }
}
static double d3_lb(D *d, I Kmul, I A0, I A1, I A2, I A3, YJ *Y, I kap, I capS, double rest, int *allinfeas) {
    *allinfeas = 1;
    /* box centre */
    D dc = *d;
    I cc = pt(0.5 * (d->c.lo + d->c.hi)), Lc = pt(0.5 * (d->L.lo + d->L.hi)), xc = pt(0.5 * (d->x.lo + d->x.hi)),
      mc = pt(0.5 * (d->m.lo + d->m.hi)), yc = pt(0.5 * (d->y.lo + d->y.hi)), tc = pt(0.5 * (d->th.lo + d->th.hi));
    if (!isfinite(xc.lo) || !isfinite(yc.lo)) return -INFINITY;
    derive(&dc, cc, Lc, xc, mc, yc, tc, d->LQ);
    YJ Yc = yj(&dc);
    I a0y = divpos(d->a0, d->y2);
    I a0yc = divpos(dc.a0, dc.y2);
    I y2inv = divpos(pt(1), d->y2);
    double worst = INFINITY;
    for (int q = 0; q < NU; q++) {
        double ua = 0.5 + 0.5 * q / NU, ub = (q + 1 == NU) ? 1.0 : 0.5 + 0.5 * (q + 1) / NU;
        VX v, vc;
        vertices(d, Kmul, A0, A1, A2, A3, Y, ua, ub, &v);
        if (v.infeas) continue;
        *allinfeas = 0;
        double um = 0.5 * (ua + ub);
        /* centre values (Kmul, A's are box values; use their midpoints as centre proxies) */
        vertices(&dc, Kmul, A0, A1, A2, A3, &Yc, um, um, &vc);
        double kc[3], gc[3], ac[3], zc[3]; int ok[3];
        for (int i = 0; i < 3; i++) {
            ok[i] = !v.ex[i] && !vc.infeas && !vc.ex[i];
            kc[i] = 0.5 * (v.k[i].lo + v.k[i].hi);
            if (!isfinite(kc[i])) kc[i] = v.k[i].lo;
            if (ok[i]) { gc[i] = vc.gh[i].lo; zc[i] = 0.5 * (vc.z[i].lo + vc.z[i].hi); ac[i] = kc[i] - (isfinite(kap.lo) ? 0.5 * (kap.lo + kap.hi) : 0) * 0.5 * (vc.V[i].lo + vc.V[i].hi); }
        }
        double a0c = 0.5 * (a0yc.lo + a0yc.hi);
        /* term1: choose L1 among 0 and pairwise crossing points (centre values) */
        double best1 = -INFINITY;
        {
            double cand[8]; int nc = 0; cand[nc++] = 0;
            for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++)
                if (ok[i] && ok[j] && gc[i] != gc[j]) { double l = (kc[j] - kc[i]) / (gc[i] - gc[j]); if (l > 0 && isfinite(l)) cand[nc++] = l; }
            double bl = 0, bv = -INFINITY;
            for (int c = 0; c < nc; c++) {
                double l = cand[c], mn = INFINITY;
                for (int i = 0; i < 3; i++) if (!v.ex[i]) mn = fmin(mn, kc[i] + l * (ok[i] ? gc[i] : 0));
                double val = mn - l * a0c;
                if (val > bv) { bv = val; bl = l; }
            }
            double mn = INFINITY;
            for (int i = 0; i < 3; i++) if (!v.ex[i]) mn = fmin(mn, nz(add(v.k[i], scal(bl, v.gh[i])).lo));
            best1 = mn + nz(neg(scal(bl, a0y)).lo) + nz(neg(capS).lo);
            if (bl == 0) best1 = mn + nz(neg(capS).lo);
        }
        double best2 = -INFINITY;
        if (d->den.lo > 0 && isfinite(kap.hi)) {
            double kapc = 0.5 * (kap.lo + kap.hi);
            double alpha = 4.0 / 3.0 * kapc / (0.5 * (dc.y2.lo + dc.y2.hi));
            double lams[10]; int nl = 0; lams[nl++] = 0;
            double gmax = 0; for (int i = 0; i < 3; i++) if (ok[i]) gmax = fmax(gmax, gc[i]);
            double spread = 0; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (ok[i] && ok[j]) spread = fmax(spread, ac[i] - ac[j]);
            if (gmax > 0 && spread > 0) { double l0 = spread / gmax; for (int t = -3; t <= 3; t++) lams[nl++] = l0 * pow(2.0, t); }
            double bz = zc[0], bl = 0, bv = -INFINITY;
            for (int c = 0; c < nl; c++) {
                double l = lams[c];
                double ai[3]; for (int i = 0; i < 3; i++) ai[i] = ok[i] ? ac[i] + l * gc[i] : INFINITY;
                double zcand[9]; int nz0 = 0;
                for (int i = 0; i < 3; i++) if (ok[i]) zcand[nz0++] = zc[i];
                for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++)
                    if (ok[i] && ok[j] && zc[i] != zc[j] && alpha > 0) zcand[nz0++] = 0.5 * (zc[i] + zc[j]) - (ai[i] - ai[j]) / (2 * alpha * (zc[i] - zc[j]));
                for (int t = 0; t < nz0; t++) {
                    double z0 = zcand[t], mn = INFINITY;
                    for (int i = 0; i < 3; i++) if (ok[i]) mn = fmin(mn, ai[i] - alpha * (zc[i] - z0) * (zc[i] - z0));
                    double val = mn - l * a0c;
                    if (val > bv && isfinite(z0)) { bv = val; bz = z0; bl = l; }
                }
            }
            double mn = INFINITY;
            for (int i = 0; i < 3; i++) if (!v.ex[i]) {
                I zz = sub(v.z[i], pt(bz));
                I t = add(v.V[i], mul(FOUR3, mul(sq(zz), y2inv)));
                I f = sub(v.k[i], mul(kap, t));
                if (bl > 0) f = add(f, scal(bl, v.gh[i]));
                mn = fmin(mn, nz(f.lo));
            }
            best2 = mn + (bl > 0 ? nz(neg(scal(bl, a0y)).lo) : 0);
        }
        double sl = fmax(best1, best2);
        if (VERB) printf("     slice %d [%.4f,%.4f]: term1 %.6g term2 %.6g\n", q, ua, ub, best1, best2);
        if (sl < worst) worst = sl;
    }
    if (*allinfeas) return INFINITY;
    return rest + worst;
}

#include "mv.h"
static int USE_MV = 1; static double CUR_LO[6], CUR_HI[6];
static int eval_part(D *d, int part, I sg, I ps, I xi, double *score);

/* Evaluate one box. returns 1 pass, 0 empty, -1 undecided */
static int evalbox(const double *lo, const double *hi, double *score) {
    I c = mk(lo[0], hi[0]);
    I LQ = LQof(c);
    I L = mk(lo[1], fmin(hi[1], LQ.hi));
    if (L.lo > L.hi) return 0;
    *score = INFINITY;
    int anyp = 0;
    memcpy(CUR_LO, lo, sizeof CUR_LO); memcpy(CUR_HI, hi, sizeof CUR_HI);
    if (REG == 1) {
        I x = mk(lo[2], hi[2]), sg = mk(lo[3], hi[3]), ps = mk(lo[4], hi[4]), th = mk(lo[5], hi[5]);
        I m = mul(sg, x), y = mul(ps, x);
        I qhat = add(scal(12, sub(sq(sg), pt(1))), sq(ps));
        for (int part = 0; part < 2; part++) {
            I qh = qhat;
            if (part == 0) { if (qhat.hi < 0) continue; qh.lo = fmax(qh.lo, 0.0); }
            else { if (qhat.lo >= 0) continue; qh.hi = fmin(qh.hi, 0.0); }
            D d; I Lc = L;
            I x2 = sq(x), Q = mul(x2, qh);
            I st = mul(mul(KK, sq(c)), mul(x, sq(y)));
            I b = brange(x);
            for (int it = 0; it < 2; it++) {
                I nu = add(pt(1), scal(4, x2));
                I W4 = sub(sub(mul(LQ, nu), scal(2, Lc)), scal(0.25, sq(Lc)));
                if (W4.hi < Q.hi) Q.hi = W4.hi;
                if (Q.lo > Q.hi) goto empty1;
                if (!MUT_NOU) { double r = sub(st, mul(b, Q)).lo; if (r > Lc.lo) Lc.lo = r; }
                if (Lc.lo > Lc.hi) goto empty1;
            }
            derive(&d, c, Lc, x, m, y, th, LQ);
            d.Q = Q; d.st = st; d.U = sub(add(Lc, mul(d.b, Q)), st); d.qh = qh;
            if (discard(&d)) goto empty1;
            {
                double sc; CUR_LO[1] = Lc.lo; CUR_HI[1] = Lc.hi; int r = eval_part(&d, part, sg, ps, pt(0), &sc);
                if (r < 0) { *score = fmin(*score, sc); return -1; }
                if (r == 1) { anyp = 1; *score = fmin(*score, sc); }
            }
            continue;
        empty1:;
        }
        /* face psi = 0 */
        if (ps.lo == 0) {
            I y0 = pt(0), x2 = sq(x);
            I qh = scal(12, sub(sq(sg), pt(1)));
            if (qh.hi > 0) qh.hi = 0;           /* |sg| <= 1 */
            I Q = mul(x2, qh);
            I b = brange(x); I Lc = L;
            if (!MUT_NOU) { double r = neg(mul(b, Q)).lo; if (r > Lc.lo) Lc.lo = r; }
            if (Lc.lo <= Lc.hi) {
                D d; derive(&d, c, Lc, x, m, y0, th, LQ);
                d.Q = Q; d.st = pt(0); d.U = add(Lc, mul(d.b, Q));
                if (!discard(&d)) {
                    if (!(d.den.lo >= 0)) { why = "face den"; *score = fmin(*score, d.den.lo); return -1; }
                    double v = add(mul(d.L, d.AL), mul(d.C, d.Q)).lo;
                    if (!MUT_NOU) { I X = sub(d.AL, dv(imax0(d.C), d.b)); if (X.lo >= 0) v = fmax(v, 0.0); }
                    if (!(v >= 0)) { why = "face R1"; *score = fmin(*score, nz(v)); return -1; }
                    anyp = 1;
                }
            }
        }
    } else if (REG == 2) {
        I y = mk(lo[2], hi[2]), xi = mk(lo[3], hi[3]), m = mk(lo[4], hi[4]), th = mk(lo[5], hi[5]);
        I x = mul(xi, y);
        I x2 = sq(x), y2 = sq(y);
        I Q = add(sub(scal(12, sq(m)), scal(12, x2)), y2);
        I qlb = mul(sub(pt(1), scal(12, sq(xi))), y2);
        if (Q.lo < qlb.lo) Q.lo = qlb.lo;
        if (Q.lo < 0) Q.lo = 0;
        I st = mul(mul(mul(KK, sq(c)), ELL2), mul(x2, x));
        I b = brange(x); I Lc = L;
        for (int it = 0; it < 2; it++) {
            I nu = add(pt(1), scal(4, x2));
            I W4 = sub(sub(mul(LQ, nu), scal(2, Lc)), scal(0.25, sq(Lc)));
            if (W4.hi < Q.hi) Q.hi = W4.hi;
            if (Q.lo > Q.hi) return 0;
            if (!MUT_NOU) { double r = sub(st, mul(b, Q)).lo; if (r > Lc.lo) Lc.lo = r; }
            if (Lc.lo > Lc.hi) return 0;
        }
        D d; derive(&d, c, Lc, x, m, y, th, LQ);
        d.Q = Q; d.st = st; d.U = sub(add(Lc, mul(d.b, Q)), st);
        if (discard(&d)) return 0;
        double sc; CUR_LO[1] = Lc.lo; CUR_HI[1] = Lc.hi; int r = eval_part(&d, 0, pt(0), pt(0), xi, &sc);
        *score = sc;
        if (r < 0) return -1;
        if (r == 1) anyp = 1;
    } else {
        I x = mk(lo[2], hi[2]), m = mk(lo[3], hi[3]), ps = mk(lo[4], hi[4]), th = mk(lo[5], hi[5]);
        if (absI(m).hi < x.lo) return 0;                 /* only |m| >= x is asserted */
        I y = mul(ps, x), x2 = sq(x), y2 = sq(y);
        I mx = clamp0(sub(sq(m), x2));
        I Q = add(scal(12, mx), y2);
        I st = mul(mul(KK, sq(c)), mul(x, y2));
        I b = brange(x); I Lc = L;
        for (int it = 0; it < 2; it++) {
            I nu = add(pt(1), scal(4, x2));
            I W4 = sub(sub(mul(LQ, nu), scal(2, Lc)), scal(0.25, sq(Lc)));
            if (W4.hi < Q.hi) Q.hi = W4.hi;
            if (Q.lo > Q.hi) return 0;
            if (!MUT_NOU) { double r = sub(st, mul(b, Q)).lo; if (r > Lc.lo) Lc.lo = r; }
            if (Lc.lo > Lc.hi) return 0;
        }
        D d; derive(&d, c, Lc, x, m, y, th, LQ);
        d.Q = Q; d.st = st; d.U = sub(add(Lc, mul(d.b, Q)), st);
        if (!discard(&d)) {
            double sc; CUR_LO[1] = Lc.lo; CUR_HI[1] = Lc.hi; int r = eval_part(&d, 0, pt(0), ps, pt(0), &sc);
            *score = sc;
            if (r < 0) return -1;
            if (r == 1) anyp = 1;
        }
        if (ps.lo == 0) {   /* face psi = 0 */
            I Q0 = scal(12, mx);
            I Lf = L;
            if (!MUT_NOU) { double rr = neg(mul(b, Q0)).lo; if (rr > Lf.lo) Lf.lo = rr; }
            if (Lf.lo <= Lf.hi) {
                D e; derive(&e, c, Lf, x, m, pt(0), th, LQ);
                e.Q = Q0; e.st = pt(0); e.U = add(Lf, mul(e.b, Q0));
                if (!discard(&e)) {
                    if (!(e.den.lo >= 0)) { why = "face den"; *score = fmin(*score, e.den.lo); return -1; }
                    double v = add(mul(e.L, e.AL), mul(e.C, e.Q)).lo;
                    if (fmin(e.AL.lo, e.C.lo) >= 0) v = fmax(v, 0.0);
                    if (!(v >= 0)) { why = "face R3"; *score = fmin(*score, nz(v)); return -1; }
                    anyp = 1;
                }
            }
        }
    }
    return anyp ? 1 : 0;
}

/* main requirement on one Q-sign part (y > 0 points) */
static int eval_part(D *d, int part, I sg, I ps, I xi, double *score) {
    I Sc, Ls, Qs, sts, Kmul, A0, A1, A2, A3, D2cap;
    int qpos = (part == 0);
    if (REG == 1) {
        I ps2 = sq(ps);
        Sc = mul(mul(d->c2, ps2), mul(d->x2, d->x));
        Ls = divpos(d->L, Sc);
        I qh = divpos(d->qh, ps2);          /* Q / y^2 = qhat / ps^2 */
        if (qpos) { if (qh.hi > 1) qh.hi = 1; if (qh.lo < 0) qh.lo = 0; }
        Qs = divpos(qh, mul(d->c2, d->x));
        sts = KK;
        Kmul = dv(d->b1, d->nu);
        kcoef_xy(d, sg, ps, &A0, &A1, &A2, &A3);
        D2cap = divpos(mul(mul(KK, ELL2), mul(d->c3, cube(d->p))), mul(sq(d->nu), ps2));
    } else if (REG == 2) {
        Sc = d->y2;
        Ls = divpos(d->L, Sc);
        I q1 = add(sub(scal(12, divpos(sq(d->m), d->y2)), scal(12, sq(xi))), pt(1));
        I q2 = divpos(d->Q, d->y2);
        Qs = mk(fmax(q1.lo, q2.lo), fmin(q1.hi, q2.hi));
        double qlb = sub(pt(1), scal(12, sq(xi))).lo; if (Qs.lo < qlb) Qs.lo = qlb;
        sts = mul(mul(mul(KK, d->c2), ELL2), mul(cube(xi), d->y));
        Kmul = dv(mul(d->b1, d->c2), d->nu);
        kcoef_y(d, &A0, &A1, &A2, &A3);
        D2cap = dv(mul(mul(mul(KK, ELL2), mul(sq(d->c2), d->c)), mul(mul(cube(xi), d->y), cube(d->p))), sq(d->nu));
    } else {
        I ps2 = sq(ps);
        Sc = mul(ps2, d->x2);
        Ls = divpos(d->L, Sc);
        I mx = clamp0(sub(sq(d->m), d->x2));
        Qs = add(scal(12, divpos(mx, Sc)), pt(1));
        I q2 = divpos(d->Q, Sc); if (q2.hi < Qs.hi) Qs.hi = q2.hi;
        if (Qs.lo < 1) Qs.lo = 1;
        sts = mul(mul(KK, d->c2), d->x);
        Kmul = dv(mul(d->b1, d->c2), d->nu);
        kcoef_y(d, &A0, &A1, &A2, &A3);
        D2cap = divpos(mul(mul(mul(KK, ELL2), mul(sq(d->c2), d->c)), mul(d->x, cube(d->p))), mul(sq(d->nu), ps2));
    }
    double rest = rest_lb(d, Sc, Ls, Qs, sts, qpos);
    YJ Y = yj(d);
    int nofeas = 0;
    double kw = kw_lb(A0, A1, A2, A3, d->wm, mul(S23, d->R), &nofeas);
    if (nofeas) return 0;
    I KWs = mul(Kmul, pt(kw));    /* Kmul > 0 */
    if (!(Kmul.lo > 0)) KWs = mk(-INFINITY, INFINITY);
    else KWs = mk(kw >= 0 ? mdn(Kmul.lo, kw) : -((Kmul.hi) * (-kw)), INFINITY);
    double dam = -INFINITY;
    /* D2 */
    { double v = sub(KWs, D2cap).lo; if (nz(v) > dam) dam = nz(v); }
    /* D1 */
    if (d->den.lo > 0) {
        I Yp = Y.Yp;
        I cre;
        if (REG == 1) cre = dv(mul(mul(mul(KK, d->c3), d->p), mul(d->aG, sq(Yp))), mul(d->den, sq(d->nu)));
        else cre = dv(mul(mul(d->aY, d->aG), mul(d->c2, sq(Yp))), mul(d->den, sq(d->nu)));
        double v = sub(KWs, cre).lo; if (nz(v) > dam) dam = nz(v);
    }
    double tot = rest + dam;
    if (isnan(tot)) tot = -INFINITY;
    if (VERB) {
        printf("   part %d: rest %.6g dam %.6g kw %.6g Kmul [%.4g,%.4g] D2cap [%.4g,%.4g] den [%.4g,%.4g]\n", part, rest, dam, kw, Kmul.lo, Kmul.hi, D2cap.lo, D2cap.hi, d->den.lo, d->den.hi);
        printf("     L [%.4g,%.4g] AL [%.4g,%.4g] C [%.4g,%.4g] b [%.4g,%.4g] b1 [%.4g,%.4g] Qs [%.4g,%.4g] Ls [%.4g,%.4g] sts [%.4g,%.4g] xp [%.4g,%.4g]\n",
          d->L.lo,d->L.hi,d->AL.lo,d->AL.hi,d->C.lo,d->C.hi,d->b.lo,d->b.hi,d->b1.lo,d->b1.hi,Qs.lo,Qs.hi,Ls.lo,Ls.hi,sts.lo,sts.hi,d->xp.lo,d->xp.hi);
        printf("     A0 [%.4g,%.4g] A1 [%.4g,%.4g] A2 [%.4g,%.4g] A3 [%.4g,%.4g]\n",A0.lo,A0.hi,A1.lo,A1.hi,A2.lo,A2.hi,A3.lo,A3.hi);
    }
    if (USE_MV && (tot < 0 || VERB > 1)) {
        double vm = mv_bound(REG, part, CUR_LO, CUR_HI);
        if (VERB) { printf("   MV total %.6g loss", vm); for (int j = 0; j < 6; j++) printf(" %.3g", MVLOSS[j]); printf("\n"); }
        if (vm > tot) tot = vm;
    }
    if (USE_D3 && (!USE_MV || VERB > 1) && (tot < 0 || VERB > 1)) {
        I kap = mk(INFINITY, INFINITY);
        if (d->den.lo > 0) {
            if (REG == 1) kap = dv(mul(mul(mul(KK, d->c3), d->p), d->aG), mul(d->den, sq(d->nu)));
            else kap = dv(mul(mul(d->aY, d->aG), d->c2), mul(d->den, sq(d->nu)));
        }
        int allinf = 0;
        double v3 = d3_lb(d, Kmul, A0, A1, A2, A3, &Y, kap, D2cap, rest, &allinf);
        if (allinf) return 0;
        if (VERB) printf("   D3 total %.6g (rest %.6g)\n", v3, rest);
        if (v3 > tot) tot = v3;
    }
    *score = tot;
    if (tot >= 0) return 1;
    why = qpos ? "main Q>=0" : "main Q<0";
    return -1;
}

/* ---------------- START ---------------- */
static int evalstart(const double *lo, const double *hi, double *score) {
    I c = mk(lo[0], hi[0]);
    I LQ = LQof(c);
    I L0 = mk(lo[1], fmin(hi[1], LQ.hi));
    if (L0.lo > L0.hi) return 0;
    I w0 = add(pt(1), scal(0.25, L0));
    I sw = sqrtnn(w0);
    I b0 = brange(mul(c, sw));
    I eps = sub(pt(1), c);
    I br = sub(mul(b0, sub(pt(1), sq(c))), mul(mul(KK, mul(sq(c), c)), mul(sq(eps), sw)));
    *score = br.lo;
    return br.lo > 0 ? 1 : -1;
}

/* ---------------- driver ---------------- */
int main(int argc, char **argv) {
    fesetround(FE_UPWARD);
    if (argc < 7) { fprintf(stderr, "usage\n"); return 2; }
    const char *rs = argv[1];
    REG = (rs[0] == 'S') ? 0 : atoi(rs);
    DES = atoi(argv[2]);
    long cn = atol(argv[3]), cd = atol(argv[4]), hn = atol(argv[5]), hd = atol(argv[6]);
    long pk = 0, pn = 1; int sj = -1; long sk = 0, sn = 1; int maxd = 60; double tlim = 570;
    const char *mut = NULL;
    for (int i = 7; i < argc; i++) {
        if (!strcmp(argv[i], "piece")) { pk = atol(argv[i + 1]); pn = atol(argv[i + 2]); i += 2; }
        else if (!strcmp(argv[i], "split")) { sj = atoi(argv[i + 1]); sk = atol(argv[i + 2]); sn = atol(argv[i + 3]); i += 3; }
        else if (!strcmp(argv[i], "depth")) { maxd = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "time")) { tlim = atof(argv[++i]); }
        else if (!strcmp(argv[i], "mut")) { mut = argv[++i]; MUTNAME = mut; }
        else if (!strcmp(argv[i], "nod3")) USE_D3 = 0;
        else if (!strcmp(argv[i], "nomv")) USE_MV = 0;
        else if (!strcmp(argv[i], "noloss")) LOSSBIS = 0;
        else if (!strcmp(argv[i], "loss")) LOSSBIS = 1;
        else if (!strcmp(argv[i], "cw")) CWID = atof(argv[++i]);
        else if (!strcmp(argv[i], "slmax")) SLMAX = atoi(argv[++i]);
        else if (!strcmp(argv[i], "refth")) REFTH = atof(argv[++i]);
        else if (!strcmp(argv[i], "noearly")) EARLY = 0;
        else if (!strcmp(argv[i], "nu")) NU = atoi(argv[++i]);
        else if (!strcmp(argv[i], "nsub")) NSUB = atoi(argv[++i]);
        else if (!strcmp(argv[i], "trial")) TRIAL = atoi(argv[++i]);
        else if (!strcmp(argv[i], "prof")) PROF = 1;
        else if (!strcmp(argv[i], "scan")) SCAN = atol(argv[++i]);
        else if (!strcmp(argv[i], "verbose")) VERB = 1;
        else if (!strcmp(argv[i], "box")) { BOXMODE = i + 1; break; }
    }
    set_design(DES, mut);
    /* exact rational piece endpoints: c_k = (cn*hd*(pn-k) + hn*cd*k) / (cd*hd*pn) */
    long den = cd * hd * pn;
    long n0 = cn * hd * (pn - pk) + hn * cd * pk, n1 = cn * hd * (pn - pk - 1) + hn * cd * (pk + 1);
    I c0 = frac(n0, den), c1 = frac(n1, den);
    I cI = mk(c0.lo, c1.hi);
    I cbar = c1;
    if (!startup_checks(mk(cbar.hi, cbar.hi))) { printf("REFUSED\n"); return 2; }
    I LQb = LQof(mk(cbar.hi, cbar.hi));
    double lmax = LQb.hi;
    I wmax = add(pt(1), scal(0.25, pt(lmax)));
    I cb = pt(cbar.hi);
    I numax = add(pt(1), scal(4, mul(sq(cb), wmax)));
    I q12 = add(mul(pt(lmax), numax), scal(12, mul(sq(cb), wmax)));
    double xmax = mul(cb, sqrtnn(wmax)).hi;
    double ymax = sqrtnn(q12).hi;
    double mmax = sqrtnn(dv(q12, pt(12))).hi;
    double mmin = neg(dv(wmax, pt(3))).lo;
    int nd = (REG == 0) ? 2 : 6;
    double lo0[6], hi0[6];
    lo0[0] = cI.lo; hi0[0] = cI.hi; lo0[1] = 0; hi0[1] = lmax;
    if (REG == 1) { lo0[2] = 0; hi0[2] = xmax; lo0[3] = -1; hi0[3] = 1; lo0[4] = 0; hi0[4] = ELL.hi; lo0[5] = 0; hi0[5] = 1; }
    if (REG == 2) { lo0[2] = 0; hi0[2] = ymax; lo0[3] = 0; hi0[3] = dv(pt(1), ELL).hi; lo0[4] = mmin; hi0[4] = mmax; lo0[5] = 0; hi0[5] = 1; }
    if (REG == 3) { lo0[2] = 0; hi0[2] = xmax; lo0[3] = mmin; hi0[3] = mmax; lo0[4] = 0; hi0[4] = ELL.hi; lo0[5] = 0; hi0[5] = 1; }
    double w0[6]; for (int j = 0; j < nd; j++) w0[j] = hi0[j] - lo0[j];
    double wref[6]; memcpy(wref, w0, sizeof wref);
    if (REG != 0) wref[0] = CWID;   /* reference width of c for the bisection rule only */
    if (SCAN) {
        srand48(12345); double best = INFINITY, bp[6]; long nin = 0;
        for (long it = 0; it < SCAN; it++) {
            double p[6];
            for (int j = 0; j < nd; j++) { double u = drand48(); if (j >= 3 && drand48() < 0.2) u = (drand48() < 0.5) ? pow(u, 4) : 1 - pow(u, 4); p[j] = lo0[j] + u * w0[j]; }
            double sc; int r = (REG == 0) ? evalstart(p, p, &sc) : evalbox(p, p, &sc);
            if (r == 0) continue; nin++;
            /* local descent */
            double step = 0.05;
            for (int k = 0; k < 200; k++) {
                int imp = 0;
                for (int j = 0; j < nd; j++) for (int sgn = -1; sgn <= 1; sgn += 2) {
                    double q[6]; memcpy(q, p, sizeof q); q[j] += sgn * step * w0[j];
                    if (q[j] < lo0[j] || q[j] > lo0[j] + w0[j]) continue;
                    double s2; int r2 = (REG == 0) ? evalstart(q, q, &s2) : evalbox(q, q, &s2);
                    if (r2 == 0) continue;
                    if (s2 < sc) { sc = s2; memcpy(p, q, sizeof q); imp = 1; }
                }
                if (!imp) { step *= 0.5; if (step < 1e-6) break; }
            }
            if (sc < best) { best = sc; memcpy(bp, p, sizeof bp); }
        }
        printf("scan: %ld in-window starts, min point score %.6g at", nin, best);
        for (int j = 0; j < nd; j++) printf(" %.6g", bp[j]);
        printf("\n");
        return 0;
    }
    if (BOXMODE) {
        double bl[6], bh[6];
        for (int j = 0; j < nd; j++) { bl[j] = atof(argv[BOXMODE + 2 * j]); bh[j] = atof(argv[BOXMODE + 2 * j + 1]); }
        double sc; VERB = 1;
        int r = (REG == 0) ? evalstart(bl, bh, &sc) : evalbox(bl, bh, &sc);
        printf("box result %d score %.6g why %s\n", r, sc, why);
        return 0;
    }
    if (sj >= 0) {
        double a = lo0[sj], b = hi0[sj];
        double e0 = (sk == 0) ? a : a + (b - a) * ((double)sk / sn);
        double e1 = (sk + 1 == sn) ? b : a + (b - a) * ((double)(sk + 1) / sn);
        lo0[sj] = e0; hi0[sj] = e1;
    }
    printf("R%s design=d%d mut=%s c in [%ld/%ld,%ld/%ld] piece %ld/%ld (c=[%.17g,%.17g])", rs, DES, MUTNAME, cn, cd, hn, hd, pk, pn, cI.lo, cI.hi);
    if (sj >= 0) printf(" split var %d %ld/%ld", sj, sk, sn);
    printf(" k=[%.10g,%.10g] g=%.10g nsub=%d d3=%d trial=%d depthlim=%d\n  initial box:", KK.lo, KK.hi, GG.lo, NSUB, USE_D3, TRIAL, maxd);
    for (int j = 0; j < nd; j++) printf(" [%.17g,%.17g]", lo0[j], hi0[j]);
    printf("\n");
    fflush(stdout);
    /* DFS */
    typedef struct { double lo[6], hi[6]; int depth; } Box;
    Box *stk = malloc(sizeof(Box) * 4096); int sp = 0;
    memcpy(stk[0].lo, lo0, sizeof lo0); memcpy(stk[0].hi, hi0, sizeof hi0); stk[0].depth = 0; sp = 1;
    long nbox = 0, npass = 0, nempty = 0, nfail = 0; int maxdep = 0; double minsc = INFINITY;
    static long hist[6][8];
    clock_t t0 = clock(); int timeout = 0; double volume = 0; long npop = 0;
    while (sp > 0) {
        Box B = stk[--sp];
        nbox++; npop++;
        if ((npop & 1023) == 0) {
            double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
            if (el > tlim) { timeout = 1; break; }
        }
        double score = -INFINITY;
        why = ""; MVLOSS_OK = 0;
        int r = (REG == 0) ? evalstart(B.lo, B.hi, &score) : evalbox(B.lo, B.hi, &score);
        if (B.depth > maxdep) maxdep = B.depth;
        if (r == 0 || r == 1) volume += ldexp(1.0, -B.depth);
        if (r == 0) { nempty++; continue; }
        if (r == 1) { npass++; if (score < minsc) minsc = score;
            if (PROF) for (int j = 0; j < nd; j++) { int k = (int)(8 * (0.5 * (B.lo[j] + B.hi[j]) - lo0[j]) / w0[j]); if (k < 0) k = 0; if (k > 7) k = 7; hist[j][k]++; }
            continue; }
        if (B.depth >= maxd) {
            nfail++;
            if (nfail <= 20) {
                printf("  FAIL (%s, score %.3e) depth %d box:", why, score, B.depth);
                for (int j = 0; j < nd; j++) printf(" [%.10g,%.10g]", B.lo[j], B.hi[j]);
                printf("\n");
            }
            if (nfail >= 200) break;
            continue;
        }
        /* bisect: on trial depths try every variable and keep the one whose worse half scores best;
           otherwise the largest width relative to the initial width.  The choice does not affect validity. */
        int bj = 0; double bw = -1;
        for (int j = 0; j < nd; j++) {
            double rw = (B.hi[j] - B.lo[j]) / wref[j];
            if (rw > bw) { bw = rw; bj = j; }
        }
        int usedloss = 0;
        if (LOSSBIS && MVLOSS_OK && REG != 0) {
            double bl = 0; int bjj = -1;
            for (int j = 0; j < nd; j++) {
                double rw = (B.hi[j] - B.lo[j]) / wref[j];
                if (rw < bw / 32) continue;
                if (MVLOSS[j] > bl) { bl = MVLOSS[j]; bjj = j; }
            }
            if (bjj >= 0) { bj = bjj; usedloss = 1; }
        }
        if (!usedloss && ((TRIAL && (B.depth % TRIAL) == 0) || (LOSSBIS && REG != 0))) {
            double best = -INFINITY; int bjj = bj;
            for (int j = 0; j < nd; j++) {
                double rw = (B.hi[j] - B.lo[j]) / wref[j];
                if (rw < bw / 64) continue;
                double md = 0.5 * (B.lo[j] + B.hi[j]);
                if (!(md > B.lo[j] && md < B.hi[j])) continue;
                double l1[6], h1[6], l2[6], h2[6], s1 = INFINITY, s2 = INFINITY;
                memcpy(l1, B.lo, sizeof l1); memcpy(h1, B.hi, sizeof h1); memcpy(l2, B.lo, sizeof l2); memcpy(h2, B.hi, sizeof h2);
                h1[j] = md; l2[j] = md;
                int r1 = (REG == 0) ? evalstart(l1, h1, &s1) : evalbox(l1, h1, &s1);
                int r2 = (REG == 0) ? evalstart(l2, h2, &s2) : evalbox(l2, h2, &s2);
                nbox += 2;
                if (r1 == 0) s1 = INFINITY;
                if (r2 == 0) s2 = INFINITY;
                if (r1 == 1 && !(s1 > 0)) s1 = 0;
                if (r2 == 1 && !(s2 > 0)) s2 = 0;
                double sc = fmin(nz(s1), nz(s2));
                if (sc > best) { best = sc; bjj = j; }
            }
            bj = bjj;
        }
        double mid = 0.5 * (B.lo[bj] + B.hi[bj]);
        if (!(mid > B.lo[bj] && mid < B.hi[bj])) { nfail++; printf("  FAIL cannot split\n"); continue; }
        if (sp + 2 >= 4096) { printf("stack overflow\n"); return 3; }
        Box a = B, b = B; a.hi[bj] = mid; b.lo[bj] = mid; a.depth = b.depth = B.depth + 1;
        stk[sp++] = b; stk[sp++] = a;
    }
    double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
    const char *res = timeout ? "TIMEOUT" : (nfail ? "FAIL" : "PASS");
    if (PROF) for (int j = 0; j < nd; j++) { printf("  hist var %d:", j); for (int k = 0; k < 8; k++) printf(" %ld", hist[j][k]); printf("\n"); }
    printf("  mv calls %ld, volume done %.4f%%\n", MVCALLS, 100 * volume);
    printf("  boxes evaluated %ld, leaves verified %ld, leaves empty %ld, failed %ld, open %d, max depth %d, min leaf score %.3e, %.0fs -> %s\n",
           nbox, npass, nempty, nfail, sp, maxdep, minsc, el, res);
    return timeout ? 4 : (nfail ? 1 : 0);
}
