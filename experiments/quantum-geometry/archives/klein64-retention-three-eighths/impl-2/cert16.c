/* cert16: independent box certificate for the s14 extension of J.5.24 (full eight-dimensional model,
 * 139/400 <= c <= 3/8, b per segment 23/32, 47/64, 3/4, 49/64).
 *
 * Provenance.
 *  - Built on round128/r13/cert13.c (the r13 independent implementation), which itself includes
 *    lines 16-151 of round126/r12/cert/r12cert.c verbatim (base_from_r12.inc): interval primitives,
 *    Wof (= L_Q(c)), common(), cre_unit(), Hb2(); the region brackets were copied from r12cert.c evalbox().
 *  - The changes for s14 are written from the text of round130/s14/PROOF.md section 2 and the J.5.24 page only:
 *      (W12) U cap with discard code 10, (W13) gap bound G = 4c^2(w - xh^2),
 *      QT (Q_beta recomputed in each region's own variables, intersected, with the region signs;
 *      empty intersection -> code 11), per-box h4 in {1/4, 1/2}, (W11) iterated 4 times,
 *      exact split of the nu_o range (part=K:i).
 *    round130/s14/cert/s14cert.c and round128/r13/s13fix/ were NOT opened before this program was written and run.
 *
 * Rounding: FE_UPWARD throughout; lower ends as -((-a) op b); sqrt widened by one ulp each side.
 * Build: gcc -O2 -frounding-math -ffp-contract=off -o cert16 cert16.c -lm
 */
#include "base_from_r12.inc"

static I H2c, H3c, H4c, H5c, R6H5, K1c, BRC0, KH2, BOVB;   /* misc constants */
/* KIND (from the included block): 0 region 1, 1 region 2, 2 region 3 */
static int NOW = 0;             /* 1: no Lemma W (writing fixed by sign of Q_beta, J.5.24 rule) */
static int NOPM = 0;            /* 1: do not keep P_m in the L coefficient */
static int NOI1 = 0, NOI6 = 0, NOI4 = 0, NOI7 = 0, NOCLIP = 0, NOL14 = 0, NIT = 4;
static int NOUCAP = 0, NOGAP = 0, NOQT = 0;    /* s14 additions can be switched off for mutation runs */
static int NH4 = 2; static double H4LIST[2] = { 0.25, 0.5 };   /* per-box h4 choices (exact dyadics) */
static int CHOICE = -1, INEXACT = 0;         /* -1: all three coefficient choices; 0 max, 1 route, 2 routeL only */

#define NINF (-INFINITY)
static inline double dmin(double a, double b) { return a < b ? a : b; }
static inline double dmax(double a, double b) { return a > b ? a : b; }
static inline double addd(double a, double b) { return -((-a) - b); }        /* a+b rounded down */
static inline double subd(double a, double b) { return -(b - a); }           /* a-b rounded down */
static inline double divd(double a, double b) { return -((-a) / b); }        /* a/b rounded down, b>0 */

typedef struct {
    int empty, pass, bad;
    double score;
    double CQ, A2m, den, S2, gdarg, sp, sp0, spp, aph, rho, tb, kth, uperp;
    double V[2];              /* bracket lower ends for writing 1 (index 0) and writing 2 (index 1) */
    double mL[2];             /* lower ends of the L coefficient for the two writings (region 1) */
    double CS1[3], CS2[3], CN[3], denr[3];
    double br[2][3];          /* joint-numerator bracket per writing and choice (max over h4) */
    int bh4[2][3];            /* index of the h4 attaining br */
    double best; int bw, bc;  /* best bracket and where */
    double N2best;
} Out;

static void evalbox(const I *v, Out *R) {
    memset(R, 0, sizeof(*R));
    R->score = NINF;
    for (int a = 0; a < 2; a++) for (int j = 0; j < 3; j++) R->br[a][j] = NINF;
    I c = v[0], l = v[1], th = v[5], nuo = v[6];
    I w = add(l, pt(1));
    I c2 = sq(c);
    I sqw = sqrtnn(w);
    I xh, x, m, yt, Qb, Qh = mk(NAN, NAN);
    if (KIND == 0) {
        xh = v[2];
        if (!NOCLIP) { if (xh.lo > sqw.hi) { R->empty = 2; return; } if (xh.hi > sqw.hi) xh.hi = sqw.hi; }
        x = mul(c, xh); m = mul(v[3], x); yt = mul(v[4], x);
        Qh = add(scal(12, sub(sq(v[3]), pt(1))), sq(v[4]));       /* Q_beta / x^2 */
        Qb = mul(sq(x), Qh);
    } else if (KIND == 1) {
        I yh = v[2], xi = v[3];
        xh = mul(xi, yh);
        if (xh.lo > sqw.hi) { R->empty = 2; return; }
        if (xh.hi > sqw.hi) xh.hi = sqw.hi;
        x = mul(c, xh); m = mul(c, v[4]); yt = mul(c, yh);
        Qb = add(scal(12, sub(sq(m), sq(x))), sq(yt));
    } else {
        xh = v[2];
        if (sub(sq(v[3]), sq(xh)).hi < 0) { R->empty = 7; return; }
        if (!NOCLIP) { if (xh.lo > sqw.hi) { R->empty = 2; return; } if (xh.hi > sqw.hi) xh.hi = sqw.hi; }
        x = mul(c, xh); m = mul(c, v[3]); yt = mul(v[4], x);
        Qb = add(scal(12, sub(sq(m), sq(x))), sq(yt));
    }
    /* QT (s14 PROOF.md sec. 2): Q_beta = 12(m^2 - x^2) + yt^2 recomputed in the region's own variables,
     * the two enclosures intersected; region 1 adds Q_beta <= yt^2 (|m| <= x), region 3 adds Q_beta >= yt^2 (|m| >= x).
     * Empty intersection: no admissible point (code 11). */
    if (!NOQT) {
        I Q2;
        if (KIND == 0) Q2 = add(scal(12, sub(sq(m), sq(x))), sq(yt));                       /* generic form */
        else if (KIND == 1) Q2 = mul(c2, add(scal(12, sq(v[4])), mul(sq(v[2]), sub(pt(1), scal(12, sq(v[3]))))));
        else Q2 = mul(c2, add(scal(12, sq(v[3])), mul(sq(xh), sub(sq(v[4]), pt(12)))));
        double lo = dmax(Qb.lo, Q2.lo), hi = dmin(Qb.hi, Q2.hi);
        I yt2 = sq(yt);
        if (KIND == 0) hi = dmin(hi, yt2.hi);
        if (KIND == 2) lo = dmax(lo, yt2.lo);
        if (isnan(lo) || isnan(hi)) { lo = Qb.lo; hi = Qb.hi; }
        if (lo > hi) { R->empty = 11; return; }
        Qb = mk(lo, hi);
    }
    I L = scal(4, l);
    I LQ = Wof(c);
    /* discards (W1)-(W4) */
    if (sub(LQ, L).hi < 0) { R->empty = 1; return; }
    if (sub(w, sq(xh)).hi < 0) { R->empty = 2; return; }
    if (sub(add(w, scal(3, m)), dv(scal(4, sq(x)), c)).hi < 0) { R->empty = 3; return; }
    I x2 = sq(x);
    I nub = add(pt(1), scal(4, x2));
    I nu = add(nub, nuo);
    I base4 = add(add(scal(2, L), scal(0.25, sq(L))), Qb);         /* 2L + L^2/4 + Q_beta */
    if (sub(add(mul(LQ, nub), mul(add(LQ, pt(3)), nuo)), base4).hi < 0) { R->empty = 4; return; }
    /* window */
    I zmax = add(pt(4), LQ);
    I umax = mul(c2, zmax);
    I smax = dv(mul(LQ, add(pt(1), umax)), sub(zmax, THSB));
    I amax = add(mul(LQ, add(pt(1), umax)), scal(3, umax));
    I z = scal(4, w);
    I c2z = mul(c2, z);
    /* (W9) */
    double sp = smax.hi;
    {
        I num9 = sub(mul(LQ, nub), mul(sub(pt(2), INVBETA), L));
        I den9 = sub(sub(zmax, THSB), mul(LQ, c2z));
        if (den9.lo > 0) { double s2 = dv(num9, den9).hi; if (!isnan(s2) && s2 < sp) sp = s2; }
    }
    /* (W12) U cap (s14 PROOF.md sec. 2): with U(S) > 0, Q = Q_beta - 3(nu_o + s) and s >= -nu_o,
     *   L + b Q_beta - K - b_s nu_o > 0   (else discard, code 10),
     *   (3b - b_s) s < L + b Q_beta - 3 b nu_o - K,   K = k c^2 x yt^2. */
    if (!NOUCAP) {
        I K = mul(mul(mul(KK, c2), x), sq(yt));
        I LbQ = add(L, mul(BETA, Qb));
        I t1 = sub(sub(LbQ, K), mul(THS, nuo));
        if (t1.hi < 0) { R->empty = 10; return; }
        I num = sub(sub(LbQ, mul(scal(3, BETA), nuo)), K);
        I den = sub(scal(3, BETA), THS);
        double s3 = dv(num, den).hi;
        if (!isnan(s3) && s3 < sp) sp = s3;
    }
    /* (W13) gap bound: u_perp <= G = 4c^2(w - xh^2) (from (M1) and u = 4x^2 + u_perp), s <= G - nu_o. */
    double Gh = INFINITY;
    if (!NOGAP) {
        I G = mul(scal(4, c2), sub(w, sq(xh)));
        if (G.hi < 0) { R->empty = 2; return; }
        Gh = G.hi;
        double s4 = sub(G, nuo).hi;
        if (!isnan(s4) && s4 < sp) sp = s4;
    }
    if (sp < 0 || add(nuo, pt(sp)).hi < 0) { R->empty = 5; return; }
    R->sp0 = sp;
    /* I1 + I6 iteration */
    I alpha = add(scal(12, sq(m)), sq(yt));
    I salpha = sqrtnn(alpha);
    I LamA = add(w, mul(S3H, salpha));
    I LamZ = add(scal(2, mul(w, salpha)), mul(S3H, add(alpha, scal(4, x2))));
    I om2h = clamp0(scal(0.5, sub(pt(1), sq(th))));
    I r2v = mul(sq(yt), om2h);                                       /* |r|^2 */
    I varpi = add(add(w, pt(1)), scal(3, m));
    I p2 = add(sq(varpi), r2v);
    I zb = sub(add(add(add(scal(24, mul(w, m)), scal(24, sq(m))), scal(12, x2)), scal(4, r2v)), sq(yt));
    double tb = 0, kth = 1, uperp = 0, upp = 0, rhs = 0, alo = 0, Llo = 0, Lhi = 0, R0 = 0, LAh = 0;
    for (int it = 0; ; it++) {
        if (!(sp < 0.5)) { R->bad = 1; return; }
        if (NOI1) { tb = sp; kth = 1.0; }
        else {
            I q = sqrtnn(sub(pt(1), scal(2, pt(sp))));
            double qlo = q.lo;
            tb = 0.5 * (1.0 - qlo);                 /* rounded up */
            double d1 = addd(1.0, qlo);             /* rounded down */
            kth = 1.0 / d1;                         /* rounded up */
        }
        double u1 = mul(c2z, mk(0, tb)).hi, u2 = add(nuo, pt(sp)).hi;
        uperp = dmin(dmin(u1, u2), Gh); if (uperp < 0) uperp = 0;
        LAh = add(LamA, pt(tb)).hi;
        I LA = mk(0, LAh);
        upp = dv(mul(c2, add(mul(scal(4, x2), p2), mul(sq(LA), mk(0, uperp)))), sq(nu)).hi;
        if (!(upp >= 0)) upp = INFINITY;
        rhs = add(LQ, mul(add(LQ, pt(3)), mk(0, upp))).hi;
        if (NOI6) { alo = 0; Llo = 0; Lhi = LQ.hi; R0 = rhs; break; }
        double za1 = subd(zb.lo, uperp);
        double za2 = -(zb.hi + 3.0 * uperp);
        double za = dmax(dmax(za1, za2), 0.0);
        if (isnan(za)) za = 0;
        alo = dv(mul(c2, sq(pt(za))), scal(12, sq(nu))).lo; if (!(alo > 0)) alo = 0;
        I K4 = sub(pt(4), mul(scal(3, c2z), pt(kth)));
        int k4ok = K4.lo > 0;
        Llo = 0;
        if (k4ok) { I nn = add(base4, mul(K4, neg(nuo))); double t = dv(nn, nu).lo; if (t > 0) Llo = t; }
        if (Llo > LQ.hi) { R->empty = 9; return; }
        double R1 = rhs - alo;                                          /* rounded up */
        R0 = sub(pt(rhs), add(pt(alo), add(scal(2, pt(Llo)), scal(0.25, sq(pt(Llo)))))).hi;
        if (R0 < 0) { R->empty = 8; return; }
        Lhi = LQ.hi;
        if (NOL14) { double t = 0.5 * R1; if (t < Lhi) Lhi = t; }
        else { double t = sub(scal(2, sqrtnn(add(pt(4), pt(R1)))), pt(4)).hi; if (t < Lhi) Lhi = t; }
        if (it >= NIT || !k4ok) break;
        I numer = sub(mul(nu, mk(0, Lhi)), base4);
        double snew = dv(pt(numer.hi), K4).hi;
        if (isnan(snew)) break;
        if (snew < 0 || snew < -nuo.hi) { R->empty = 8; return; }
        if (snew < sp) sp = snew;
    }
    R->sp = sp; R->tb = tb; R->kth = kth; R->uperp = uperp;
    double aph = dmin(amax.hi, dmin(rhs, sub(pt(rhs), add(scal(2, pt(Llo)), scal(0.25, sq(pt(Llo))))).hi));
    double spp = dmin(dv(amax, zmax).hi, dmin(dv(pt(rhs), zmax).hi, dv(pt(R0), zmax).hi));
    R->aph = aph; R->spp = spp;
    double gdarg = sub(pt(1), scal(2, pt(spp))).lo;
    R->gdarg = gdarg;
    /* brackets (copied from r12cert.c evalbox) */
    Com o = common(c, l, x, m, yt, th, nuo);
    R->CQ = nz(o.CQ.lo); R->A2m = nz(o.A2m.lo); R->den = nz(o.den.lo);
    I S2I = add(sub(pt(2), o.sig), l);
    R->S2 = nz(S2I.lo);
    double V[2] = { NINF, NINF }; I Nn; int haveW1 = 0;
    if (KIND == 0) {
        I rho = v[3], psi = v[4], th2 = sq(th);
        I t1 = neg(mul(add(add(scal(20, mul(o.a, rho)), scal(4, mul(sq(rho), x))), x), th2));
        I t2 = mul(sub(add(scal(8, mul(o.a, rho)), scal(8, mul(sq(rho), x))), scal(6, x)), o.om2h);
        I t3 = neg(mul(mul(add(scal(12, o.a), scal(4, m)), S23), mul(mul(th, psi), o.om2h)));
        I t4 = neg(dv(mul(scal(4, sub(o.a, m)), mul(mul(th2, th), psi)), S6));
        I t5 = mul(FOUR3, mul(mul(sq(psi), x), sq(o.eh)));
        I Hb1 = add(add(add(add(t1, t2), t3), t4), t5);
        I val = add(mul(dv(BETA, o.up1), Hb1), sub(mul(o.sig, KK), mul(KK, cre_unit(c, &o))));
        I dd = mul(mul(sq(psi), xh), mul(c2, c));
        double cq = o.CQ.lo;
        /* writing 1: needs Q_beta >= 0 on the box (or, NOW mixed box: phi >= 0) */
        if (Qh.lo >= 0 || (NOW && Qh.hi >= 0)) {
            double ratlo = 0.0;
            if (Qh.lo > 0 && dd.hi > 0) ratlo = divd(Qh.lo, dd.hi);
            if (Qh.lo > 0 && dd.hi == 0) ratlo = INFINITY;
            double philo = dmin(KOVB.lo, ratlo);
            I cqphi = (cq >= 0 && philo >= 0) ? mk(mdn(cq, philo), INFINITY) : mk(NINF, INFINITY);
            V[0] = nz(add(val, cqphi).lo); haveW1 = 1;
        }
        {
            I cqk = (cq >= 0) ? mk(mdn(cq, KOVB.lo), INFINITY) : mk(NINF, INFINITY);
            V[1] = nz(add(val, cqk).lo);
        }
        Nn = mul(mul(sq(psi), mul(sq(xh), xh)), mul(sq(c2), c));    /* c^2 x yt^2 = c^5 psi^2 xh^3 */
        /* L coefficients, with P-hat = 3 b c^2 x^2 (3w+1+6m)/nu >= 3 b c^2 x^2 (w+1)/nu (W3) */
        I f3 = add(add(scal(3, w), pt(1)), scal(6, m));
        I fw = add(w, pt(1));
        I fP = mk(dmax(f3.lo, fw.lo), dmax(f3.hi, fw.hi));
        I Ph = dv(mul(mul(scal(3, BETA), mul(c2, x2)), fP), nu);
        if (NOPM) Ph = pt(0);
        R->mL[0] = nz(add(S2I, Ph).lo);
        R->mL[1] = nz(add(o.BL, Ph).lo);
    } else if (KIND == 1) {
        I yh = v[2], xi = v[3], mh = v[4];
        I kap = mul(KK, c2);
        I H = add(mul(dv(mul(BETA, c2), o.up1), Hb2(o.a, x, m, yt, th, o.om2h, o.eh)),
                  mul(mul(kap, x), sub(o.sig, cre_unit(c, &o))));
        double mr = 0.0;
        I mh2 = sq(mh), yh2 = sq(yh);
        if (mh2.lo > 0 && yh2.hi > 0) mr = -((-12.0 * mh2.lo) / yh2.hi);
        if (mr < 0) mr = 0;
        I Qn = sub(pt(1), scal(12, sq(xi)));
        Qn.lo = -((-Qn.lo) - mr);
        if (Qn.lo < 0) Qn.lo = 0;
        Qn.hi = INFINITY;
        double cq = o.CQ.lo;
        I cqQ = (cq >= 0) ? mk(mdn(cq, Qn.lo), INFINITY) : mk(NINF, INFINITY);
        V[0] = nz(add(cqQ, H).lo); haveW1 = 1;
        Nn = sq(yt);
    } else {
        I kap = mul(KK, c2);
        I H = add(mul(dv(mul(BETA, c2), o.up1), Hb2(o.a, x, m, yt, th, o.om2h, o.eh)),
                  mul(mul(kap, x), sub(o.sig, cre_unit(c, &o))));
        V[0] = nz(add(o.CQ, H).lo); haveW1 = 1;
        Nn = sq(yt);
    }
    R->V[0] = V[0]; R->V[1] = V[1];
    /* ---- per-box coefficients (J.5.24 sec. 6 second group, with I1, I2, I3, I4, I7) ---- */
    int coefok = (gdarg > 0);
    double CS1[2][3], CS2[2][3], CN[2][3];
    for (int ih = 0; ih < 2; ih++) for (int j = 0; j < 3; j++) { CS1[ih][j] = NINF; CS2[ih][j] = NINF; CN[ih][j] = NINF; }
    R->rho = 1.0;
    if (coefok) {
        I eps = sub(pt(1), c);
        double gd = sqrtnn(pt(gdarg)).lo;
        I gdI = mk(gd, 1.0);
        I taub = mk(0, tb);
        I LA = mk(0, LAh);
        I omb = dv(add(taub, c2z), nu);
        I nb2 = mul(scal(4, x2), c2z);
        I nb1 = mul(scal(2, x), sqrtnn(mk(0, uperp)));
        I nuh3 = mul(nu, H3c);
        I Us = dv(mul(eps, add(pt(1), dv(pt(1), nuh3))), sub(pt(1), c2));
        I Ut = add(mul(c, omb), mul(eps, add(mul(omb, add(add(pt(1), dv(pt(2), nuh3)), dv(scal(2, nb1), nu))),
                                              mul(nb2, add(dv(C422, sq(nu)), dv(H3c, nu))))));
        I Ts = dv(sub(Us, pt(0.5)), gdI);
        I Tt = dv(Ut, gdI);
        if (Ts.lo < 0) Ts.lo = 0;   /* true value >= 0 since U_s >= 1/(1+c) > 1/2 */
        I cLA2 = dv(mul(c, LA), scal(2, nu));
        I p = sqrtnn(p2);
        double rpu = dv(sqrtnn(r2v), p).hi; if (!(rpu <= 1)) rpu = 1;
        I twocx = dv(mul(scal(2, c), x), nu);
        I xp = dv(mul(mul(c, x), p), nu);
        I sppI = mk(0, spp);
        I kcna = mul(mul(mul(KK, c2), nu), mk(0, aph));
        I WV = dv(mul(mul(mul(mul(mul(KH2, mul(sq(c2), c)), x), p), mk(0, uperp)), c2z), sq(nu));
        I apm = imax0(add(w, scal(3, m)));
        I Gt = dv(mul(mul(mul(scal(12, BETA), c2), x2), sub(add(scal(2, apm), pt(2)), taub)), nu);
        double Gtl = Gt.lo > 0 ? Gt.lo : 0.0;
        I Cperp = add(scal(3, sub(pt(1), mul(o.sig, BETA))), dv(mul(mul(BETA, c2), add(scal(2, LamZ), scal(3, sq(LA)))), nu));
        I Fperp = sub(sub(scal(3, o.KQ), scal(2, LamZ)), scal(3, sq(LA)));
        double Cpp = Cperp.hi > 0 ? Cperp.hi : 0.0; if (isnan(Cperp.hi)) Cpp = INFINITY;
        double mFp = -Fperp.lo > 0 ? -Fperp.lo : 0.0; if (isnan(Fperp.lo)) mFp = INFINITY;
        double CQp = o.CQ.hi > 0 ? o.CQ.hi : 0.0;
        I base = sub(pt(4), mul(o.sig, THS));
        I c1term = mul(pt(Cpp), c2z);
        I c2term = dv(mul(mul(mul(BETA, c2), pt(mFp)), c2z), nu);
        I aG = mul(mul(BETA, sub(pt(1), c2)), nu);
        I kap = mul(mul(mul(KC, KK), c2), nu);                         /* h12 k c^2 nu */
        I G2y = mul(sq(yt), pt(o.Ybh2.hi));                            /* >= y_+^2 */
        /* per-box h4 (s14 PROOF.md sec. 2): the AM-GM step of Lemma 8' step 4 holds for every h4 > 0 */
        for (int ih = 0; ih < NH4; ih++) {
        I H4c = pt(H4LIST[ih]);
        I Ms = mul(mul(cLA2, H4c), Ts);
        I Mt = mul(cLA2, add(dv(c2z, H4c), mul(H4c, Tt)));
        I Pt = add(mul(twocx, mk(0, rpu)), Mt);
        double Mdel = add(mul(Ms, sppI), mul(Mt, taub)).hi;
        double Pdel = add(mul(Ms, sppI), mul(Pt, taub)).hi;
        double rho = 1.0;
        if (!NOI4) {
            double sig = add(mul(Ts, sppI), mul(Tt, taub)).hi; if (sig > 1) sig = 1;
            I fac = sub(pt(1), dv(mul(taub, varpi), p2));
            if (fac.lo > 0 && sig < 1) {
                double b0 = mul(mul(sqrtnn(sub(pt(1), pt(sig))), scal(2, xp)), fac).lo;
                double blo = subd(b0, Mdel);
                if (blo > 0) { double rr = Pdel / blo; if (rr < rho) rho = rr; }
            }
        }
        if (rho < R->rho) R->rho = rho;
        I Brho = add(BRC0, mul(FOUR3, pt(rho)));
        for (int j = 0; j < 3; j++) {
            if (CHOICE >= 0 && j != CHOICE) continue;
            if (NOI7 && j > 0) continue;
            I Ws[2], Wt[2]; int nb = 1;
            if (j == 0) {
                Ws[0] = mul(mul(kcna, K1c), Ms); Wt[0] = mul(kcna, add(scal(0.5, Mt), mul(R6H5, Pt)));
                Ws[1] = mul(mul(kcna, Brho), Ms); Wt[1] = mul(mul(kcna, Brho), Pt); nb = 2;
            } else {
                double mumax = (j == 1) ? add(scal(0.5, pt(Mdel)), mul(R6H5, pt(Pdel))).hi : 0.5 * Mdel;
                I denr = sub(aG, mul(mul(kap, add(xp, pt(mumax))), sq(eps)));
                R->denr[j] = denr.lo;
                if (!(denr.lo > 0)) continue;
                I Gp = dv(mul(mul(mul(kap, sq(aG)), c2), G2y), mul(sq(denr), sq(nu)));
                I P0x = dv(mul(mul(mul(mul(KH2, sq(c2)), pt(mumax)), mk(0, uperp)), c2z), nu);
                if (j == 1) {
                    Ws[0] = add(mul(mul(kcna, Brho), Ms), mul(mul(Gp, K1c), Ms));
                    Wt[0] = add(add(mul(mul(kcna, Brho), Pt), mul(Gp, add(scal(0.5, Mt), mul(R6H5, Pt)))), P0x);
                } else {
                    I cst = mk(0, dmax(R6H5.hi, Brho.hi));
                    Ws[0] = add(mul(mul(kcna, cst), Ms), mul(Gp, scal(0.5, Ms)));
                    Wt[0] = add(add(mul(mul(kcna, cst), Pt), mul(Gp, scal(0.5, Mt))), P0x);
                }
            }
            double cs1 = INFINITY, cs2 = INFINITY, cn = INFINITY;
            for (int i = 0; i < nb; i++) {
                double T1 = add(sub(add(c1term, Wt[i]), pt(Gtl)), WV).hi;
                double T2 = add(sub(add(c2term, Wt[i]), pt(Gtl)), WV).hi;
                if (isnan(T1)) T1 = INFINITY; if (isnan(T2)) T2 = INFINITY;
                double a1 = sub(base, mul(pt(kth), pt(T1 > 0 ? T1 : 0))).lo;
                double a2 = sub(sub(base, mul(pt(CQp), BOVB)), mul(pt(kth), pt(T2 > 0 ? T2 : 0))).lo;
                double a3 = sub(mul(THS, nu), Ws[i]).lo;
                cs1 = dmin(cs1, nz(a1)); cs2 = dmin(cs2, nz(a2)); cn = dmin(cn, nz(a3));
            }
            CS1[ih][j] = cs1; CS2[ih][j] = cs2; CN[ih][j] = cn;
        }
        }   /* h4 loop */
    }
    for (int j = 0; j < 3; j++) { R->CS1[j] = dmax(CS1[0][j], CS1[1][j]); R->CS2[j] = dmax(CS2[0][j], CS2[1][j]); R->CN[j] = dmax(CN[0][j], CN[1][j]); }
    /* ---- Lemma 9'': joint numerator and linear minimisation ---- */
    double mnuo = -nuo.hi; if (mnuo < 0) mnuo = 0;                   /* lower end of (-nu_o)_+ */
    double best[2] = { NINF, NINF };
    int nw = (KIND == 0) ? 2 : 1;
    for (int a = 0; a < nw; a++) {
        if (a == 0 && !haveW1) continue;
        if (!(V[a] > NINF)) continue;
        for (int ih = 0; ih < NH4; ih++) for (int j = 0; j < 3; j++) {
            double cs = (a == 0) ? CS1[ih][j] : CS2[ih][j], cn = CN[ih][j];
            if (!(cs > NINF) || !(cn > NINF)) continue;
            double N2 = 0;
            if (KIND == 0) {
                double mL = R->mL[a];
                if (!(mL > NINF)) continue;
                N2 = (mL >= 0) ? mdn(4.0 * l.lo, mL) : mdn(4.0 * l.hi, mL);
            }
            double t = (cs >= 0) ? mdn(cs, mnuo) : mdn(cs, sp);
            N2 = addd(N2, t);
            if (cn < 0) N2 = addd(N2, mdn(cn, spp));
            double br;
            if (N2 >= 0) br = (Nn.hi > 0 && Nn.hi < INFINITY) ? addd(V[a], divd(N2, Nn.hi)) : NINF;
            else if (Nn.lo > 0) br = addd(V[a], -((-N2) / Nn.lo));
            else br = NINF;
            if (isnan(br)) br = NINF;
            if (br > R->br[a][j]) { R->br[a][j] = br; R->bh4[a][j] = ih; }
            if (br > best[a]) best[a] = br;
        }
    }
    double bb;
    if (KIND != 0) bb = best[0];
    else if (!NOW) bb = dmax(Qh.lo >= 0 ? best[0] : NINF, best[1]);
    else {
        if (Qh.lo >= 0) bb = best[0];
        else if (Qh.hi < 0) bb = best[1];
        else bb = dmin(best[0], best[1]);
    }
    R->best = bb;
    double s = bb;
    double t5[5] = { R->CQ, R->A2m, R->den, R->S2, gdarg };
    for (int i = 0; i < 5; i++) if (!(t5[i] >= s)) s = t5[i];
    if (isnan(s)) s = NINF;
    R->pass = (bb >= 0) && (R->CQ >= 0) && (R->A2m >= 0) && (R->den > 0) && (R->S2 >= 0) && (gdarg > 0);
    R->score = s;
}

typedef struct { I v[7]; int d; int have; Out R; } Box;   /* have: R already computed (trial child) */

static I ratI(const char *s) {
    long p, q = 1; if (strchr(s, '/')) sscanf(s, "%ld/%ld", &p, &q); else sscanf(s, "%ld", &p);
    return dv(pt((double)p), pt((double)q));
}

static void setconst(I b, I k, I g, I ell, I bs, I h2, I h3, I h4, I h5) {
    BETA = b; KK = k; RHO0 = g; LAM = ell; THS = bs; H2c = h2; H3c = h3; H4c = h4; H5c = h5;
    S23 = sqrtnn(frac(2, 3)); S6 = sqrtnn(pt(6)); ONE3 = frac(1, 3); TWO3 = frac(2, 3); FOUR3 = frac(4, 3); EIGHT3 = frac(8, 3);
    R6 = dv(sqrtnn(pt(6)), pt(3));
    C422 = add(pt(4), scal(2, sqrtnn(pt(2))));
    S3H = scal(0.5, sqrtnn(pt(3)));
    F34 = frac(3, 4);
    INVBETA = dv(pt(1), BETA); KOVB = dv(KK, BETA); THSB = dv(THS, BETA); BOVB = THSB;
    KC = add(pt(1), H2c);                                    /* h12 = 1 + h2 */
    R6H5 = mul(R6, H5c);
    K1c = add(pt(0.5), R6H5);
    BRC0 = dv(R6, H5c);                                      /* sqrt6/(3 h5) */
    KH2 = mul(KK, add(pt(1), dv(pt(1), H2c)));               /* k (1 + 1/h2) */
}

static const char *ARGV_C0 = "38/125", *ARGV_C1 = "1/3";
static int PK = 1, PI = 0; static double CW0 = 0, NW0 = 0;   /* nu_o range split into PK pieces, run piece PI */
int main(int argc, char **argv) {
    fesetround(FE_UPWARD);
    if (argc < 2) { fprintf(stderr, "usage: cert13 box|pt R1|R2|R3 c0 c1 [key=val ...]\n"); return 2; }
    const char *mode = argv[1];
    KIND = !strcmp(argv[2], "R1") ? 0 : !strcmp(argv[2], "R2") ? 1 : 2;
    ARGV_C0 = argv[3]; ARGV_C1 = argv[4];
    const char *bs_ = "11/16", *ks = "19", *gs = "33/32", *ells = "4", *bss = "5/16", *h2s = "1/8", *h3s = "4", *h4s = "1/4,1/2", *h5s = "25/16";
    int tlim = 540, maxdepth = 60;
    const char *dumpf = NULL;
    for (int i = 5; i < argc; i++) {
        char *a = argv[i];
        if (!strncmp(a, "b=", 2)) bs_ = a + 2; else if (!strncmp(a, "k=", 2)) ks = a + 2; else if (!strncmp(a, "g=", 2)) gs = a + 2;
        else if (!strncmp(a, "ell=", 4)) ells = a + 4; else if (!strncmp(a, "bs=", 3)) bss = a + 3;
        else if (!strncmp(a, "h2=", 3)) h2s = a + 3; else if (!strncmp(a, "h3=", 3)) h3s = a + 3;
        else if (!strncmp(a, "h4=", 3)) h4s = a + 3; else if (!strncmp(a, "h5=", 3)) h5s = a + 3;
        else if (!strncmp(a, "tl=", 3)) tlim = atoi(a + 3); else if (!strncmp(a, "depth=", 6)) maxdepth = atoi(a + 6);
        else if (!strcmp(a, "NOW")) NOW = 1; else if (!strcmp(a, "NOPM")) NOPM = 1; else if (!strcmp(a, "NOI1")) NOI1 = 1;
        else if (!strcmp(a, "NOI6")) NOI6 = 1; else if (!strcmp(a, "NOI4")) NOI4 = 1; else if (!strcmp(a, "NOI7")) NOI7 = 1;
        else if (!strcmp(a, "NOCLIP")) NOCLIP = 1; else if (!strcmp(a, "NOL14")) NOL14 = 1;
        else if (!strncmp(a, "nit=", 4)) NIT = atoi(a + 4); else if (!strncmp(a, "choice=", 7)) CHOICE = atoi(a + 7);
        else if (!strncmp(a, "dump=", 5)) dumpf = a + 5;
        else if (!strcmp(a, "NOUCAP")) NOUCAP = 1; else if (!strcmp(a, "NOGAP")) NOGAP = 1; else if (!strcmp(a, "NOQT")) NOQT = 1;
        else if (!strncmp(a, "cw0=", 4)) CW0 = ratI(a + 4).hi; else if (!strncmp(a, "nw0=", 4)) NW0 = atof(a + 4);
        else if (!strncmp(a, "part=", 5)) { if (sscanf(a + 5, "%d:%d", &PK, &PI) != 2 || PK < 1 || PI < 0 || PI >= PK) { fprintf(stderr, "bad part\n"); return 2; } }
        else if (!strcmp(a, "INEXACT")) INEXACT = 1;   /* mutation runs only: allow constants given by an enclosure */
        else { fprintf(stderr, "unknown arg %s\n", a); return 2; }
    }
    setconst(ratI(bs_), ratI(ks), ratI(gs), ratI(ells), ratI(bss), ratI(h2s), ratI(h3s), pt(0.25), ratI(h5s));
    {   /* h4 list: "1/4,1/2" (default) or a single value */
        char buf[64]; strncpy(buf, h4s, 63); buf[63] = 0; NH4 = 0;
        for (char *t = strtok(buf, ","); t && NH4 < 2; t = strtok(NULL, ",")) {
            I h = ratI(t); if (h.lo != h.hi || !(h.lo > 0)) { fprintf(stderr, "h4 not exact\n"); return 2; }
            H4LIST[NH4++] = h.lo;
        }
        if (NH4 == 0) { fprintf(stderr, "no h4\n"); return 2; }
    }
    if (!INEXACT && (BETA.lo != BETA.hi || KK.lo != KK.hi || RHO0.lo != RHO0.hi || LAM.lo != LAM.hi || THS.lo != THS.hi || KC.lo != KC.hi)) {
        fprintf(stderr, "constant not exactly representable\n"); return 2;
    }
    I C = mk(ratI(ARGV_C0).lo, ratI(ARGV_C1).hi);
    I Chi = pt(C.hi);
    if (!strcmp(mode, "pt")) {
        /* point mode: stdin lines of 7 doubles; prints the main per-box quantities */
        double zz[7];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf", &zz[0], &zz[1], &zz[2], &zz[3], &zz[4], &zz[5], &zz[6]) == 7) {
            I v[7]; for (int i = 0; i < 7; i++) v[i] = pt(zz[i]);
            Out R; evalbox(v, &R);
            printf("%d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                   R.empty, R.pass, R.best, R.V[0], R.V[1], R.mL[0], R.mL[1], R.CS1[0], R.CS1[1], R.CS1[2], R.CS2[0], R.CS2[1], R.CS2[2],
                   R.CN[0], R.CN[1], R.CN[2], R.sp, R.spp, R.aph, R.CQ, R.A2m, R.den, R.S2, R.gdarg, R.rho, R.uperp);
        }
        return 0;
    }
    /* sanity of the segment */
    if (sq(LAM).lo < 12 || sub(pt(48), scal(138, sq(Chi))).lo <= 0 || sub(pt(12), scal(21, sq(Chi))).lo <= 0) { fprintf(stderr, "side fail\n"); return 2; }
    /* initial box, from the right end chi (L_Q, s_max increasing in c) */
    I LQh = Wof(Chi);
    double wmax = add(pt(1), scal(0.25, LQh)).hi;
    double xhmax = sqrtnn(pt(wmax)).hi;
    I zmh = add(pt(4), LQh);
    double smaxh = dv(mul(LQh, add(pt(1), mul(sq(Chi), zmh))), sub(zmh, THSB)).hi;
    I w2 = dv(pt(225), sub(pt(48), scal(138, sq(Chi))));
    I U = mul(w2, add(pt(1), mul(scal(4, sq(Chi)), pt(wmax))));
    double yhmax = sqrtnn(add(U, scal(12, pt(wmax)))).hi;
    double mhmax = sqrtnn(add(dv(U, pt(12)), pt(wmax))).hi;
    double invL = dv(pt(1), LAM).hi;
    Box b0; b0.d = 0;
    b0.v[0] = C; b0.v[1] = mk(0, scal(0.25, LQh).hi);
    if (KIND == 0) { b0.v[2] = mk(0, xhmax); b0.v[3] = mk(-1, 1); b0.v[4] = mk(0, LAM.hi); b0.v[5] = mk(0, 1); }
    else if (KIND == 1) { b0.v[2] = mk(0, yhmax); b0.v[3] = mk(0, invL); b0.v[4] = mk(-mhmax, mhmax); b0.v[5] = mk(0, 1); }
    else { b0.v[2] = mk(0, xhmax); b0.v[3] = mk(-mhmax, mhmax); b0.v[4] = mk(0, LAM.hi); b0.v[5] = mk(0, 1); }
    b0.v[6] = mk(-smaxh, 0);
    if (PK > 1) {   /* exact split of the nu_o range: piece PI of PK; neighbours share the same double endpoint */
        double e0 = (PI == 0) ? -smaxh : -((smaxh * (double)(PK - PI)) / (double)PK);
        double e1 = (PI + 1 == PK) ? 0.0 : -((smaxh * (double)(PK - PI - 1)) / (double)PK);
        b0.v[6] = mk(e0, e1);
        printf("  PIECE nu_o %d/%d: [%a, %a] (full [%a, %a])\n", PI, PK, e0, e1, -smaxh, 0.0);
    }
    double w0[7]; for (int i = 0; i < 7; i++) w0[i] = b0.v[i].hi - b0.v[i].lo;
    if (CW0 > 0) w0[0] = CW0;   /* bisection heuristic only: relative width of c measured against CW0 */
    if (NW0 > 0) w0[6] = NW0;   /* same for nu_o */
    printf("cert16 %s c in [%s,%s] b=%s k=%s g=%s ell=%s bs=%s h2=%s h3=%s h4=%s h5=%s flags:%s%s%s%s%s%s%s%s%s%s%s nit=%d choice=%d part=%d:%d\n",
           argv[2], ARGV_C0, ARGV_C1, bs_, ks, gs, ells, bss, h2s, h3s, h4s, h5s,
           NOW ? " NOW" : "", NOPM ? " NOPM" : "", NOI1 ? " NOI1" : "", NOI6 ? " NOI6" : "", NOI4 ? " NOI4" : "", NOI7 ? " NOI7" : "",
           NOCLIP ? " NOCLIP" : "", NOL14 ? " NOL14" : "", NOUCAP ? " NOUCAP" : "", NOGAP ? " NOGAP" : "", NOQT ? " NOQT" : "", NIT, CHOICE, PK, PI);
    printf("  L_Q(chi)<=%.10g s_max(chi)<=%.10g initial box:", LQh.hi, smaxh);
    for (int i = 0; i < 7; i++) printf(" [%.10g,%.10g]", b0.v[i].lo, b0.v[i].hi);
    printf("\n"); fflush(stdout);
    FILE *df = dumpf ? fopen(dumpf, "w") : NULL;
    size_t cap = 1 << 12, n = 0; Box *st = malloc(cap * sizeof(Box)); b0.have = 0; st[n++] = b0;
    long long nev = 0, nok = 0, nemp = 0, nfail = 0, empc[12] = { 0 }, okh[2] = { 0 }, iterb = 0, okw[2][3] = { { 0 } };
    int maxd = 0;
    double minbest = INFINITY, minCS = INFINITY, minCN = INFINITY, minmL = INFINITY, maxsp = 0, maxspp = 0;
    Box deep = b0; int deepd = -1;
    time_t t0 = time(NULL); int timedout = 0; long long iter = 0;
    while (n) {
        if ((++iter & 0x3FFFF) == 0 && time(NULL) - t0 > tlim) { timedout = 1; break; }
        Box B = st[--n]; iterb++;
        if (B.d > maxd) maxd = B.d;
        Out R; if (B.have) R = B.R; else { evalbox(B.v, &R); nev++; }
        if (R.empty) { nemp++; empc[R.empty]++; if (df) { fprintf(df, "E %d", R.empty); for (int i = 0; i < 7; i++) fprintf(df, " %a %a", B.v[i].lo, B.v[i].hi); fprintf(df, "\n"); } continue; }
        if (R.pass) {
            nok++;
            if (R.best < minbest) minbest = R.best;
            int ba = -1, bj = -1; double bv = NINF;
            for (int a = 0; a < 2; a++) for (int j = 0; j < 3; j++) if (R.br[a][j] > bv) { bv = R.br[a][j]; ba = a; bj = j; }
            if (ba >= 0) { okw[ba][bj]++; okh[R.bh4[ba][bj]]++; }
            if (bj >= 0) { double cs = ba == 0 ? R.CS1[bj] : R.CS2[bj]; if (cs < minCS) minCS = cs; if (R.CN[bj] < minCN) minCN = R.CN[bj]; if (KIND == 0 && R.mL[ba] < minmL) minmL = R.mL[ba]; }
            if (R.sp > maxsp) maxsp = R.sp; if (R.spp > maxspp) maxspp = R.spp;
            if (B.d > deepd) { deepd = B.d; deep = B; }
            if (df) { fprintf(df, "P %d %d", ba, bj); for (int i = 0; i < 7; i++) fprintf(df, " %a %a", B.v[i].lo, B.v[i].hi); fprintf(df, "\n"); }
            continue;
        }
        if (B.d >= maxdepth) {
            nfail++;
            if (nfail <= 5) {
                printf("  FAIL box (score %.3g):", R.score); for (int i = 0; i < 7; i++) printf(" [%.10g,%.10g]", B.v[i].lo, B.v[i].hi); printf("\n");
                printf("    best=%.3g CQ=%.3g 2(w-m)=%.3g den=%.3g S2=%.3g 1-2s'+=%.3g V=%.3g,%.3g mL=%.3g,%.3g CS1=%.3g,%.3g,%.3g CS2=%.3g,%.3g,%.3g CN=%.3g,%.3g,%.3g s+=%.3g s'+=%.3g\n",
                       R.best, R.CQ, R.A2m, R.den, R.S2, R.gdarg, R.V[0], R.V[1], R.mL[0], R.mL[1], R.CS1[0], R.CS1[1], R.CS1[2],
                       R.CS2[0], R.CS2[1], R.CS2[2], R.CN[0], R.CN[1], R.CN[2], R.sp, R.spp);
            }
            if (nfail >= 20) break;
            continue;
        }
        int k = 0; double best = NINF, bw = -1;
        for (int j = 0; j < 7; j++) { double rw = (B.v[j].hi - B.v[j].lo) / w0[j]; if (rw > bw) { bw = rw; k = j; } }
        static Out TA[7], TB[7]; int tried[7] = { 0 };
        if (B.d % 2 == 0) {
            for (int j = 0; j < 7; j++) {
                if (B.v[j].hi - B.v[j].lo <= 0) continue;
                double mid = 0.5 * (B.v[j].lo + B.v[j].hi);
                Box b1 = B, b2 = B; b1.v[j].hi = mid; b2.v[j].lo = mid;
                Out R1, R2; evalbox(b1.v, &R1); evalbox(b2.v, &R2); TA[j] = R1; TB[j] = R2; tried[j] = 1;
                double s1 = R1.empty ? INFINITY : R1.score, s2 = R2.empty ? INFINITY : R2.score;
                nev += 2;
                double mnv = dmin(s1, s2) + 1e-12 * (B.v[j].hi - B.v[j].lo) / w0[j];
                if (mnv > best) { best = mnv; k = j; }
            }
        }
        double mid = 0.5 * (B.v[k].lo + B.v[k].hi);
        if (!(mid > B.v[k].lo && mid < B.v[k].hi)) { nfail++; continue; }
        Box b1 = B, b2 = B; b1.v[k].hi = mid; b2.v[k].lo = mid; b1.d = b2.d = B.d + 1; b1.have = b2.have = 0;
        if (tried[k]) { b1.have = b2.have = 1; b1.R = TA[k]; b2.R = TB[k]; }   /* reuse the trial evaluation */
        if (n + 2 > cap) { cap *= 2; st = realloc(st, cap * sizeof(Box)); }
        st[n++] = b1; st[n++] = b2;
    }
    if (df) fclose(df);
    const char *res = timedout ? "TIMEOUT" : (nfail ? "FAIL" : "PASS");
    printf("  tree nodes %lld, boxes evaluated %lld, leaves passed %lld, leaves discarded %lld (codes 1:%lld 2:%lld 3:%lld 4:%lld 5:%lld 7:%lld 8:%lld 9:%lld 10:%lld 11:%lld), max depth %d, failed %lld, %lds -> %s\n",
           iterb, nev, nok, nemp, empc[1], empc[2], empc[3], empc[4], empc[5], empc[7], empc[8], empc[9], empc[10], empc[11], maxd, nfail, (long)(time(NULL) - t0), res);
    printf("  passed leaves by h4: 1/4-slot %lld, 2nd-slot %lld (list:", okh[0], okh[1]); for (int i = 0; i < NH4; i++) printf(" %g", H4LIST[i]); printf(")\n");
    printf("  passed leaves by (writing,choice): w1:max %lld route %lld routeL %lld | w2:max %lld route %lld routeL %lld\n",
           okw[0][0], okw[0][1], okw[0][2], okw[1][0], okw[1][1], okw[1][2]);
    printf("  over passed leaves: min bracket %.3g, min CS(used) %.3g, min CN(used) %.3g, min m_L(used) %.3g, max s+ %.4g, max s'+ %.4g\n",
           minbest, minCS, minCN, minmL, maxsp, maxspp);
    if (deepd >= 0) { printf("  deepest passed leaf (depth %d):", deepd); for (int i = 0; i < 7; i++) printf(" [%.6g,%.6g]", deep.v[i].lo, deep.v[i].hi); printf("\n"); }
    return timedout ? 3 : (nfail ? 1 : 0);
}
