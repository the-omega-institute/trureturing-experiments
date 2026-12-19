/* r17: mean-value (first-order) form of the rest + D3 bound.
   G = value interval + enclosures of the partial derivatives w.r.t. the 6 box variables.
   For a formula F that is Lipschitz on the (convex) box B with centre z:
       F(x) in F(z) + sum_j dF/dv_j(B) * (x_j - z_j)        for every x in B,
   where dF/dv_j(B) is the forward-mode enclosure below (piecewise-linear b and |.|, max(.,0) use
   the hull of their one-sided slopes, i.e. Clarke enclosures, which keeps the formula valid).
   Included by cert17.c after the definitions of I, KK, GG, ELL2, ... */
#define NGM 6
typedef struct { I v; I d[NGM]; } G;
static int NG = NGM;
static inline G G0(I a) { G r; r.v = a; for (int j = 0; j < NGM; j++) r.d[j] = pt(0); return r; }
static inline G Gvar(I a, int j) { G r = G0(a); if (j < NG) r.d[j] = pt(1); return r; }
static inline G gadd(G a, G b) { G r; r.v = add(a.v, b.v); for (int j = 0; j < NG; j++) r.d[j] = add(a.d[j], b.d[j]); return r; }
static inline G gsub(G a, G b) { G r; r.v = sub(a.v, b.v); for (int j = 0; j < NG; j++) r.d[j] = sub(a.d[j], b.d[j]); return r; }
static inline G gneg(G a) { G r; r.v = neg(a.v); for (int j = 0; j < NG; j++) r.d[j] = neg(a.d[j]); return r; }
static inline G gaddI(G a, I k) { a.v = add(a.v, k); return a; }
static inline G gmulI(I k, G a) { G r; r.v = mul(k, a.v); for (int j = 0; j < NG; j++) r.d[j] = mul(k, a.d[j]); return r; }
static inline G gscal(double k, G a) { return gmulI(pt(k), a); }
static inline G gmul(G a, G b) { G r; r.v = mul(a.v, b.v); for (int j = 0; j < NG; j++) r.d[j] = add(mul(a.d[j], b.v), mul(a.v, b.d[j])); return r; }
static inline G gsq(G a) { G r; r.v = sq(a.v); I t = scal(2, a.v); for (int j = 0; j < NG; j++) r.d[j] = mul(t, a.d[j]); return r; }
static inline G gcube(G a) { G r; r.v = cube(a.v); I t = scal(3, sq(a.v)); for (int j = 0; j < NG; j++) r.d[j] = mul(t, a.d[j]); return r; }
static inline G gdv(G a, G b) { G r; r.v = dv(a.v, b.v); for (int j = 0; j < NG; j++) r.d[j] = dv(sub(a.d[j], mul(r.v, b.d[j])), b.v); return r; }
static inline G gsqrt(G a) { G r; r.v = sqrtnn(a.v); I t = scal(2, r.v); for (int j = 0; j < NG; j++) r.d[j] = dv(a.d[j], t); return r; }
static inline G gabs(G a) {
    if (a.v.lo >= 0) return a;
    if (a.v.hi <= 0) return gneg(a);
    G r; r.v = absI(a.v); for (int j = 0; j < NG; j++) r.d[j] = mul(mk(-1, 1), a.d[j]); return r;
}
static inline G gclamp0(G a) { a.v = clamp0(a.v); return a; }   /* only where the true value is >= 0 */
static inline G gmax0(G a) {
    if (a.v.lo >= 0) return a;
    if (a.v.hi <= 0) return G0(pt(0));
    G r; r.v = imax0(a.v); for (int j = 0; j < NG; j++) r.d[j] = hull(a.d[j], pt(0)); return r;
}
static G gbrange(G x) {
    G r; r.v = brange(x.v);
    double lo = x.v.lo > 0 ? x.v.lo : 0.0, hi = x.v.hi;
    I s = mk(INFINITY, -INFINITY);
    for (int j = 0; j + 1 < NK; j++) {
        double a = fmax(lo, KX[j].lo), bb = fmin(hi, KX[j + 1].hi);
        if (a > bb) continue;
        s = hull(s, KS[j]);
    }
    if (hi >= KX[NK - 1].lo) s = hull(s, pt(0));
    if (!(s.lo <= s.hi)) s = mk(-INFINITY, INFINITY);
    for (int j = 0; j < NG; j++) r.d[j] = mul(s, x.d[j]);
    return r;
}

typedef struct {
    G L, w, x, x2, m, y, y2, th, th2, h, rho, nu, vp, p2, p, b, b1, AL, C, aG, aY, den, a0, wm,
      Ls, Qs, sts, Kmul, A0, A1, A2, A3, kap, capS, a0y, y2inv, J1, J2, j0, gnu;
} MG;
/* region formulas in G; v[0..5] are the box variables */
static void model_g(MG *o, int reg, G *v) {
    G c = v[0], L = v[1], x, m, y, th = v[5], sg = v[3], ps = v[4], xi = v[3];
    G c2 = gsq(c), c3 = gmul(c2, c), eps2 = gsq(gsub(G0(pt(1)), c));
    if (reg == 1) { x = v[2]; m = gmul(sg, x); y = gmul(ps, x); }
    else if (reg == 2) { y = v[2]; x = gmul(xi, y); m = v[4]; }
    else { x = v[2]; m = v[3]; ps = v[4]; y = gmul(ps, x); }
    o->L = L; o->x = x; o->m = m; o->y = y; o->th = th;
    G w = gaddI(gscal(0.25, L), pt(1)); o->w = w;
    G x2 = gsq(x), y2 = gsq(y), th2 = gsq(th); o->x2 = x2; o->y2 = y2; o->th2 = th2;
    G h = gclamp0(gscal(0.5, gsub(G0(pt(1)), th2))); o->h = h;
    G rho = gmul(y2, h); o->rho = rho;
    G nu = gaddI(gscal(4, x2), pt(1)); o->nu = nu;
    G vp = gadd(gaddI(w, pt(1)), gscal(3, m)); o->vp = vp;
    G p2 = gadd(gsq(vp), rho); o->p2 = p2;
    G p = gsqrt(p2); o->p = p;
    G xp = gdv(gmul(gmul(c, x), p), nu);
    G b = gbrange(x), b1 = gbrange(xp); o->b = b; o->b1 = b1;
    G FQ = gsub(gsq(gscal(2, gadd(w, m))), x2);
    G T3 = gaddI(gadd(gscal(3, w), gscal(6, m)), pt(1));
    G gnu = gmulI(GG, nu); o->gnu = gnu;
    o->AL = gadd(gsub(gaddI(gscal(0.25, L), pt(2)), gnu), gdv(gscal(3, gmul(gmul(b1, c2), gmul(x2, T3))), nu));
    o->C = gadd(gsub(G0(pt(1)), gmul(gnu, b)), gdv(gmul(gmul(b1, c2), FQ), nu));
    o->aG = gmul(gmul(b1, gsub(G0(pt(1)), c2)), nu);
    o->aY = gmulI(KK, gmul(gmul(c3, x), p));
    o->den = gsub(o->aG, gmul(o->aY, eps2));
    o->a0 = gsub(gadd(w, gscal(3, m)), gdv(gscal(4, x2), c));
    o->wm = gsub(w, m);
    G wmm = gmul(w, m), m2 = gsq(m);
    G hmt = gsub(G0(HALF), th2);
    G c4 = gscal(4, o->wm);
    G th3 = gcube(th);
    G nu2 = gsq(nu), p3 = gcube(p);
    if (reg == 1) {
        G ps2 = gsq(ps);
        G Sc = gmul(gmul(c2, ps2), gmul(x2, x));
        o->Ls = gdv(L, Sc);
        G qhat = gadd(gscal(12, gsub(gsq(sg), G0(pt(1)))), ps2);
        o->Qs = gdv(qhat, gmul(gmul(c2, ps2), x));
        o->sts = G0(KK);
        G t1 = gadd(gadd(gscal(20, gmul(w, sg)), gscal(4, gmul(sg, m))), x);
        G t2 = gsub(gadd(gscal(8, gmul(w, sg)), gscal(8, gmul(sg, m))), gscal(6, x));
        o->A0 = gadd(gadd(gneg(gmul(t1, th2)), gmul(t2, h)), gmul(gmul(ps2, x), gsq(hmt)));
        o->A1 = gmul(gmulI(S23, gmul(h, gadd(gscal(12, w), gscal(4, m)))), gmul(th, ps));
        o->A2 = gmulI(EIGHT3, gmul(gmul(h, th2), gmul(ps2, x)));
        o->A3 = gmulI(R6INV, gmul(c4, gmul(th3, ps)));
        o->Kmul = gdv(b1, nu);
        o->kap = gdv(gmulI(KK, gmul(gmul(c3, p), o->aG)), gmul(o->den, nu2));
        o->capS = gdv(gmulI(mul(KK, ELL2), gmul(c3, p3)), gmul(nu2, ps2));
    } else {
        o->Ls = gdv(L, y2);
        if (reg == 2) {
            o->Qs = gaddI(gsub(gscal(12, gdv(m2, y2)), gscal(12, gsq(xi))), pt(1));
            o->sts = gmulI(mul(KK, ELL2), gmul(c2, gmul(gcube(xi), y)));
            o->capS = gdv(gmulI(mul(KK, ELL2), gmul(gmul(gsq(c2), c), gmul(gmul(gcube(xi), y), p3))), nu2);
        } else {
            G ps2 = gsq(ps);
            o->Qs = gaddI(gscal(12, gdv(gsub(m2, x2), y2)), pt(1));
            o->sts = gmulI(KK, gmul(c2, x));
            o->capS = gdv(gmulI(mul(KK, ELL2), gmul(gmul(gsq(c2), c), gmul(x, p3))), gmul(nu2, ps2));
        }
        o->A0 = gadd(gadd(gneg(gmul(gadd(gadd(gscal(20, wmm), gscal(4, m2)), x2), th2)),
                          gmul(gsub(gadd(gscal(8, wmm), gscal(8, m2)), gscal(6, x2)), h)),
                     gmul(y2, gsq(hmt)));
        o->A1 = gmul(gmulI(S23, gmul(h, gadd(gscal(12, w), gscal(4, m)))), gmul(th, y));
        o->A2 = gmulI(EIGHT3, gmul(gmul(h, th2), y2));
        o->A3 = gmulI(R6INV, gmul(c4, gmul(th3, y)));
        o->Kmul = gdv(gmul(b1, c2), nu);
        o->kap = gdv(gmul(gmul(o->aY, o->aG), c2), gmul(o->den, nu2));
    }
    o->a0y = gdv(o->a0, y2);
    o->y2inv = gdv(G0(pt(1)), y2);
    /* J1, J2, j0 */
    G zeta = gadd(gadd(gscal(2, wmm), gscal(2, m2)), x2);
    G dd = gscal(0.5, gmul(y2, hmt));
    G zh = gadd(zeta, gmulI(ONE3, dd));
    G B2 = gscal(2, gadd(w, m));
    G vp2 = gsq(vp);
    o->J1 = gdv(gmul(gsqrt(h), gsub(gmul(B2, gsub(vp2, rho)), gscal(4, gmul(zh, vp)))), p2);
    o->J2 = gdv(gmul(gmul(y, h), gsub(gscal(4, zh), gscal(2, gmul(vp, B2)))), p2);
    o->j0 = gdv(gsub(gadd(gscal(3, gmul(zh, vp2)), gscal(2, gmul(gmul(B2, vp), rho))), gmul(zh, rho)), p2);
}
/* vertex quantities for one slice (s, s^2, T(u) given as intervals) */
typedef struct { G k, V, z, wmu; } VG;
static void vertex_g(MG *o, I s, I TU, VG *r) {
    G S = G0(s), S2 = G0(sq(s)), TT = G0(TU);
    r->k = gmul(o->Kmul, gadd(gadd(o->A0, gmul(o->A1, S)), gadd(gmul(o->A2, S2), gmul(o->A3, TT))));
    G thy = gmul(o->th, o->y);
    r->wmu = gadd(o->wm, gmulI(S23, gmul(thy, S)));
    G A2m = gscal(2, o->wm), B2 = gscal(2, gadd(o->w, o->m));
    G hS = gmulI(S23, o->h);
    G hmt = gsub(G0(HALF), o->th2);
    G EW = gdv(gadd(gmul(gmul(gadd(A2m, gscal(2, o->vp)), hS), gmul(o->th, S)),
                    gmul(gmul(o->y, o->h), gadd(gmulI(TWO3, o->h), gsub(gmulI(TWO3, gmul(o->th2, S2)), gmulI(ONE3, o->th2))))), o->p2);
    G V = gadd(gscal(2, gsq(o->J1)), gmulI(TWO3, gsq(o->J2)));
    V = gadd(V, gmul(gsq(A2m), o->th2));
    V = gadd(V, gmulI(EIGHT3, gmul(gmul(o->h, o->th2), gmul(o->y2, S2))));
    V = gadd(V, gmulI(TWO3, gmul(o->y2, gsq(hmt))));
    V = gadd(V, gscal(2, gmul(gmul(A2m, thy), gadd(gmul(hS, S), gmulI(R6INV, gmul(o->th2, TT))))));
    V = gsub(V, gmulI(FOUR3, gmul(gsq(o->y2), gsq(EW))));
    V = gadd(V, gscal(4, gmul(gmul(B2, hS), gmul(thy, S))));
    V = gsub(V, gmulI(EIGHT3, gmul(gmul(o->j0, o->y), EW)));
    r->V = V;
    r->z = gadd(o->j0, gmul(gmul(o->y2, o->y), EW));
}
/* lower bound of F over the box from G over the box (Fb) and the centre value Fc */
static double LOSSTMP[NGM];
static double mvlb(G Fb, I Fc, const I *dz) {
    I s = Fc;
    for (int j = 0; j < NGM; j++) { I t = mul(Fb.d[j], dz[j]); LOSSTMP[j] = -t.lo; s = add(s, t); }
    double a = nz(s.lo), b = nz(Fb.v.lo);
    if (!(a > b)) for (int j = 0; j < NGM; j++) LOSSTMP[j] = 0;   /* natural form used: no MV information */
    return a > b ? a : b;
}
static double MVLOSS[NGM]; static int MVLOSS_OK = 0;
static long MVCALLS = 0; static int SLMAX = 4; static double REFTH = 0.02; static int EARLY = 1;
/* rest + D3 with mean-value forms. lo/hi: box (L already clipped/raised). part: 0 = Q>=0 points, 1 = Q<0 points (R1).
   returns a lower bound of E/Sc on the asserted points of the box, +INF if no feasible slice. */
static double mv_bound(int reg, int part, const double *lo, const double *hi) {
    MVCALLS++;
    double z[6]; I dz[6];
    for (int j = 0; j < 6; j++) { z[j] = 0.5 * (lo[j] + hi[j]); dz[j] = sub(mk(lo[j], hi[j]), pt(z[j])); }
    G vb[6], vc[6];
    NG = NGM;
    for (int j = 0; j < 6; j++) vb[j] = Gvar(mk(lo[j], hi[j]), j);
    MG B; model_g(&B, reg, vb);
    NG = 0;
    for (int j = 0; j < 6; j++) vc[j] = G0(pt(z[j]));
    MG Cc; model_g(&Cc, reg, vc);
    NG = NGM;
    /* rest candidates (G over the box, I at the centre) */
    double lamP = fmin(Cc.AL.v.lo, dv(Cc.C.v, Cc.b.v).lo); if (!(lamP > 0)) lamP = 0;
    int nr = 0; G rb[3]; I rc[3];
    {   /* r0: identity */
        rb[nr] = gadd(gadd(gmul(B.Ls, B.AL), gmul(B.C, B.Qs)), gmul(B.gnu, B.sts));
        NG = 0; rc[nr] = add(add(mul(Cc.Ls.v, Cc.AL.v), mul(Cc.C.v, Cc.Qs.v)), mul(Cc.gnu.v, Cc.sts.v)); NG = NGM; nr++;
    }
    if (!MUT_NOU && lamP > 0) {   /* r1: Lemma P (1) */
        I l = pt(lamP);
        rb[nr] = gadd(gadd(gmul(gaddI(B.AL, neg(l)), B.Ls), gmul(gsub(B.C, gmulI(l, B.b)), B.Qs)), gmul(gaddI(B.gnu, l), B.sts));
        rc[nr] = add(add(mul(sub(Cc.AL.v, l), Cc.Ls.v), mul(sub(Cc.C.v, mul(l, Cc.b.v)), Cc.Qs.v)), mul(add(Cc.gnu.v, l), Cc.sts.v));
        nr++;
    }
    if (!MUT_NOU && part == 1) {  /* r3: Lemma P (3) */
        G Cb = gdv(gmax0(B.C), B.b);
        rb[nr] = gadd(gmul(B.Ls, gsub(B.AL, Cb)), gmul(B.sts, gadd(B.gnu, Cb)));
        I Cbc = dv(imax0(Cc.C.v), Cc.b.v);
        rc[nr] = add(mul(Cc.Ls.v, sub(Cc.AL.v, Cbc)), mul(Cc.sts.v, add(Cc.gnu.v, Cbc)));
        nr++;
    }
    double worst = INFINITY; int anyfeas = 0; double wl[NGM] = {0};
    double sst[512][2]; int slv[512]; int nsp = 0;
    if (NU > 400) NU = 400;
    /* u = cos(phi), phi in [0, pi/3]; slices uniform in phi (any partition of [1/2,1] into double intervals is valid) */
    double ucut[401];
    for (int q = 0; q <= NU; q++) {
        ucut[q] = (q == 0) ? 0.5 : (q == NU) ? 1.0 : cos(M_PI / 3.0 * (double)(NU - q) / NU);
        if (q > 0 && ucut[q] < ucut[q - 1]) ucut[q] = ucut[q - 1];
    }
    for (int q = NU - 1; q >= 0; q--) {
        sst[nsp][0] = ucut[q]; sst[nsp][1] = ucut[q + 1]; slv[nsp] = 0; nsp++;
    }
    while (nsp > 0) {
        nsp--;
        double ua = sst[nsp][0], ub = sst[nsp][1]; int lev = slv[nsp];
        I sl[3]; sl[0] = mk(ua, ub); sl[1] = hull(sv2(ua), sv2(ub)); sl[2] = hull(sv3(ua), sv3(ub));
        I TU = hull(Tpt(ua), Tpt(ub));
        VG vb3[3], vc3[3]; int ex[3]; int infeas = 0;
        for (int i = 0; i < 3; i++) {
            NG = NGM; vertex_g(&B, sl[i], TU, &vb3[i]);
            NG = 0; vertex_g(&Cc, sl[i], TU, &vc3[i]); NG = NGM;
            ex[i] = 0;
            if (vb3[i].wmu.v.hi < 0) { infeas = 1; break; }
            if (vb3[i].wmu.v.hi <= 0) ex[i] = 1;
        }
        if (infeas) continue;
        anyfeas = 1;
        /* gh_i lower bounds (constants) */
        double gh[3], ghc[3];
        for (int i = 0; i < 3; i++) {
            gh[i] = ex[i] ? 0 : -((-B.h.v.lo) / vb3[i].wmu.v.hi); if (!(gh[i] > 0)) gh[i] = 0;
            ghc[i] = ex[i] ? 0 : Cc.h.v.lo / vc3[i].wmu.v.lo; if (!(ghc[i] > 0) || !isfinite(ghc[i])) ghc[i] = gh[i];
        }
        double a0c = 0.5 * (Cc.a0y.v.lo + Cc.a0y.v.hi);
        double best = -INFINITY; double bl_loss[NGM] = {0};
        /* term 1: min_i (k_i + L1 gh_i) - L1 a0/y^2 - Cap/Sc ; L1 from crossing points at the centre */
        {
            double kc[3]; for (int i = 0; i < 3; i++) kc[i] = 0.5 * (vc3[i].k.v.lo + vc3[i].k.v.hi);
            double cand[8]; int nc = 0; cand[nc++] = 0;
            for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++)
                if (!ex[i] && !ex[j] && ghc[i] != ghc[j]) { double l = (kc[j] - kc[i]) / (ghc[i] - ghc[j]); if (l > 0 && isfinite(l)) cand[nc++] = l; }
            double bl = 0, bv = -INFINITY;
            for (int cc = 0; cc < nc; cc++) {
                double l = cand[cc], mn = INFINITY;
                for (int i = 0; i < 3; i++) if (!ex[i]) mn = fmin(mn, kc[i] + l * ghc[i]);
                if (mn - l * a0c > bv) { bv = mn - l * a0c; bl = l; }
            }
            for (int r = 0; r < nr; r++) {
                double mn = INFINITY; double ml[NGM] = {0};
                for (int i = 0; i < 3; i++) if (!ex[i]) {
                    G F = gsub(gadd(rb[r], vb3[i].k), B.capS);
                    I Fc = sub(add(rc[r], vc3[i].k.v), Cc.capS.v);
                    if (bl > 0) { F = gsub(F, gscal(bl, B.a0y)); Fc = sub(Fc, scal(bl, Cc.a0y.v)); F = gaddI(F, pt(-((-bl) * gh[i]))); Fc = add(Fc, pt(-((-bl) * gh[i]))); }
                    { double vv = mvlb(F, Fc, dz); if (vv < mn) { mn = vv; memcpy(ml, LOSSTMP, sizeof ml); } }
                }
                if (mn > best) { best = mn; memcpy(bl_loss, ml, sizeof ml); }
            }
        }
        /* term 2 (den > 0) */
        if (B.den.v.lo > 0) {
            double kapc = 0.5 * (Cc.kap.v.lo + Cc.kap.v.hi);
            double y2c = 0.5 * (Cc.y2.v.lo + Cc.y2.v.hi);
            double alpha = 4.0 / 3.0 * kapc / y2c;
            double ac[3], zc[3];
            for (int i = 0; i < 3; i++) {
                ac[i] = 0.5 * (vc3[i].k.v.lo + vc3[i].k.v.hi) - kapc * 0.5 * (vc3[i].V.v.lo + vc3[i].V.v.hi);
                zc[i] = 0.5 * (vc3[i].z.v.lo + vc3[i].z.v.hi);
            }
            double lams[10]; int nl = 0; lams[nl++] = 0;
            double gmx = 0, spread = 0;
            for (int i = 0; i < 3; i++) if (!ex[i]) gmx = fmax(gmx, ghc[i]);
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (!ex[i] && !ex[j]) spread = fmax(spread, ac[i] - ac[j]);
            if (gmx > 0 && spread > 0) { double l0 = spread / gmx; for (int t = -3; t <= 3; t++) lams[nl++] = l0 * pow(2.0, t); }
            double bz = zc[0], bl = 0, bv = -INFINITY;
            for (int cc = 0; cc < nl; cc++) {
                double l = lams[cc], ai[3];
                for (int i = 0; i < 3; i++) ai[i] = ex[i] ? INFINITY : ac[i] + l * ghc[i];
                double zcand[9]; int nz0 = 0;
                for (int i = 0; i < 3; i++) if (!ex[i]) zcand[nz0++] = zc[i];
                for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++)
                    if (!ex[i] && !ex[j] && zc[i] != zc[j] && alpha > 0) zcand[nz0++] = 0.5 * (zc[i] + zc[j]) - (ai[i] - ai[j]) / (2 * alpha * (zc[i] - zc[j]));
                for (int t = 0; t < nz0; t++) {
                    double z0 = zcand[t], mn = INFINITY;
                    if (!isfinite(z0)) continue;
                    for (int i = 0; i < 3; i++) if (!ex[i]) mn = fmin(mn, ai[i] - alpha * (zc[i] - z0) * (zc[i] - z0));
                    if (mn - l * a0c > bv) { bv = mn - l * a0c; bz = z0; bl = l; }
                }
            }
            for (int r = 0; r < nr; r++) {
                double mn = INFINITY; double ml[NGM] = {0};
                for (int i = 0; i < 3; i++) if (!ex[i]) {
                    G zz = gaddI(vb3[i].z, pt(-bz));
                    G t = gadd(vb3[i].V, gmulI(FOUR3, gmul(gsq(zz), B.y2inv)));
                    G F = gsub(gadd(rb[r], vb3[i].k), gmul(B.kap, t));
                    NG = 0;
                    I zzc = sub(vc3[i].z.v, pt(bz));
                    I tc = add(vc3[i].V.v, mul(FOUR3, mul(sq(zzc), Cc.y2inv.v)));
                    I Fc = sub(add(rc[r], vc3[i].k.v), mul(Cc.kap.v, tc));
                    NG = NGM;
                    if (bl > 0) { F = gsub(F, gscal(bl, B.a0y)); Fc = sub(Fc, scal(bl, Cc.a0y.v)); F = gaddI(F, pt(-((-bl) * gh[i]))); Fc = add(Fc, pt(-((-bl) * gh[i]))); }
                    { double vv = mvlb(F, Fc, dz); if (vv < mn) { mn = vv; memcpy(ml, LOSSTMP, sizeof ml); } }
                }
                if (mn > best) { best = mn; memcpy(bl_loss, ml, sizeof ml); }
            }
        }
        if (best < 0 && best >= -REFTH && lev < SLMAX && nsp + 2 <= 512) {
            double um = cos(0.5 * (acos(ua) + acos(ub)));
            if (um > ua && um < ub) {
                sst[nsp][0] = um; sst[nsp][1] = ub; slv[nsp] = lev + 1; nsp++;
                sst[nsp][0] = ua; sst[nsp][1] = um; slv[nsp] = lev + 1; nsp++;
                continue;
            }
        }
        if (best < worst) { worst = best; memcpy(wl, bl_loss, sizeof wl); }
        if (worst < 0 && EARLY) break;      /* the box fails anyway: stop (only the pass/fail outcome matters) */
    }
    memcpy(MVLOSS, wl, sizeof wl); MVLOSS_OK = 1;
    NG = NGM;
    if (!anyfeas) return INFINITY;
    return worst;
}
