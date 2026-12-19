/* cert15：cert12 把 r_Q 窗口换成定理 U 的窗口（s15 PROOF.md）。
 *   反设第一份不胜出，则每一拍 (W1) lam_plus <= LamW，(W2) lam_plus^2 <= nu LamW，
 *   lam_plus = [[a+3m, 2x],[2x, 1]] 的大本征值，nu = 1+4x^2，LamW >= 1/U_c(c_a)（sidecheck15 精确核对）。
 *   与 cert12 的不同只有：empty() 里去掉 (Y4)、加 (W1)(W2)；contract() 的 (R4) 换成由 (W1)(W2) 得到的 m 上界；
 *   初始盒的 mu 上界由 (W1) 给出；命令行多一个 LamW；“W” 只作 l 的盒上界 W/4（覆盖由 sidecheck15 核对）。
 *   环境变量 NOWIN=1 去掉 (W1)(W2)（变异检验用）。
 *   变量替换：盒的第 4、5 个变量是 p = sqrt(mu)、q = sqrt(eta)（mu = m_-，eta = h），于是
 *   yt = sqrt(12) q p sqrt(2x + p^2) 是光滑函数，D = 0 处导数有界（cert12 用 yt = sqrt(12 eta D)，D=0 处导数无界，中心形式失效）。
 *   p、q 取遍 [0, sqrt(mu_max)]、[0, sqrt(1/(k-1))]，所以取遍同样的 (mu, eta)。
 * 编译：gcc -O2 -frounding-math -ffp-contract=off -o cert15 cert15.c -lm
 * 用法：./cert15 ca_n ca_d cb_n cb_d k_n k_d TH_n TH_d g_n g_d xlo_n xlo_d W_n W_d LW_n LW_d [maxdepth] [maxsec]
 * 以下是 cert12 原有的说明。 */
/* cert10：形状联合处理（w 平行于 tau 的本征向量，多一个变量 sg = tau1/t）。方括号见 brk5.py 与 PROOF.md §7。
 * 以下沿用 cert9：cert9 = cert8 + 记忆不等式在 hat a 正交补上的推论 (M1)(M2) 作为定义域约束 + 改进的 Tr tau^3 下界。
 * s7 证书（中心形式 + 自然区间扩张取大）。区间算术：FPU 置于 FE_UPWARD，下端用 -((-a) op b) 求得；
 * sqrt 取硬件结果再各向外移一个 ulp。编译：gcc -O2 -frounding-math -ffp-contract=off -o cert8 cert8.c -lm
 * 用法：./cert11（cert10 加 (P') 与记忆间隙；PROOF §9） ca_n ca_d cb_n cb_d k_n k_d TH_n TH_d rho_n rho_d xlo_n xlo_d W_n W_d [maxdepth] [maxsec]
 *       ./cert8 P k TH rho xlo W     （点模式，读 "c l x mu eta th"）
 * 变量 (c,l,x,mu,eta,th)：m=x+mu，D=mu(2x+mu)，yt^2=12 eta D，0<=eta<=1/(k-1)，th=t/yt。
 * 每个盒子验证 (V1) BI>=0，(V2) B2>=0，(V3) Bm>0，(V4) hx>=0（定义见 PROOF.md §4）。 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <time.h>
#pragma STDC FENV_ACCESS ON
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
    if (isnan(p1) || isnan(p2) || isnan(p3) || isnan(p4)) return mk(-INFINITY, INFINITY);
    return mk(fmin(fmin(q1, q2), fmin(q3, q4)), fmax(fmax(p1, p2), fmax(p3, p4)));
}
/* sqrt of a quantity whose true value is known to be >= 0: lower end clamped to 0 */
static inline I sqrtnn(I a) {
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
static inline I clamp0(I a) { /* true value known >= 0 */ return mk(a.lo > 0 ? a.lo : 0.0, a.hi); }
static inline I scal(double k, I a) { return mul(pt(k), a); } /* k exact double */
static I frac(long p, long q) { return dv(pt((double)p), pt((double)q)); }
static inline I hull(I a, I b) { return mk(fmin(a.lo, b.lo), fmax(a.hi, b.hi)); }
#define NV 7
typedef struct { I v; I d[NV]; } A;
static A cA(I v) { A r; r.v = v; for (int i = 0; i < NV; i++) r.d[i] = pt(0); return r; }
static A vA_(I v, int k) { A r = cA(v); r.d[k] = pt(1); return r; }
static A Aadd(A a, A b) { A r; r.v = add(a.v, b.v); for (int i = 0; i < NV; i++) r.d[i] = add(a.d[i], b.d[i]); return r; }
static A Asub(A a, A b) { A r; r.v = sub(a.v, b.v); for (int i = 0; i < NV; i++) r.d[i] = sub(a.d[i], b.d[i]); return r; }
static A Aneg(A a) { A r; r.v = neg(a.v); for (int i = 0; i < NV; i++) r.d[i] = neg(a.d[i]); return r; }
static A Amul(A a, A b) { A r; r.v = mul(a.v, b.v); for (int i = 0; i < NV; i++) r.d[i] = add(mul(a.d[i], b.v), mul(a.v, b.d[i])); return r; }
static A Asc(double k, A a) { A r; r.v = scal(k, a.v); for (int i = 0; i < NV; i++) r.d[i] = scal(k, a.d[i]); return r; }
static A AmulI(I k, A a) { A r; r.v = mul(k, a.v); for (int i = 0; i < NV; i++) r.d[i] = mul(k, a.d[i]); return r; }
static A Asq(A a) { A r; r.v = sq(a.v); for (int i = 0; i < NV; i++) r.d[i] = mul(scal(2, a.v), a.d[i]); return r; }
static A Adv(A a, A b) { A r; r.v = dv(a.v, b.v); for (int i = 0; i < NV; i++) r.d[i] = dv(sub(a.d[i], mul(r.v, b.d[i])), b.v); return r; }
static A Asqrt(A a) {  /* true value >= 0 */
    A r; r.v = sqrtnn(a.v);
    for (int i = 0; i < NV; i++) {
        if (a.d[i].lo == 0 && a.d[i].hi == 0) { r.d[i] = pt(0); continue; }
        r.d[i] = (r.v.lo > 0) ? dv(a.d[i], scal(2, r.v)) : mk(-INFINITY, INFINITY);
    }
    return r;
}
static A Aabs(A a) {
    A r; r.v = absI(a.v);
    for (int i = 0; i < NV; i++) {
        if (a.v.lo >= 0) r.d[i] = a.d[i];
        else if (a.v.hi <= 0) r.d[i] = neg(a.d[i]);
        else { double M = fmax(fabs(a.d[i].lo), fabs(a.d[i].hi)); r.d[i] = mk(-M, M); }
    }
    return r;
}
static A Amax(A a, A b) {  /* max(f,g)：值取逐端最大；导数取两者导数区间的并（克拉克中值定理） */
    if (a.v.lo >= b.v.hi) return a;
    if (b.v.lo >= a.v.hi) return b;
    A r; r.v = mk(fmax(a.v.lo, b.v.lo), fmax(a.v.hi, b.v.hi));
    for (int i = 0; i < NV; i++) r.d[i] = hull(a.d[i], b.d[i]);
    return r;
}
static int DPOS = -1;      /* -1: 由整盒决定；1: 整盒 D>0，把 c^2 P/(12D) 与 l A_L/(12D) 并入光滑部分；0: 照旧作附加项 */
static int CUBMODE = -1;   /* -1: 由整盒决定；0: 旧三次项；1: 新三次项。中心点求值沿用整盒的决定。 */
static A Aclamp0(A a) { a.v = clamp0(a.v); return a; }
static A Ac(double k) { return cA(pt(k)); }

static I KK, KM1, TH, RHO, XLO, WW, KAP, LAMW;
static int NOWIN = 0;
static int NOPP = 0, NOGAP = 0, CONTRACT = 0;   /* CONTRACT=1：先把盒收缩到约束 (R2)(R4) 允许的部分 */   /* 变异检验用：环境变量 NOPP=1 去掉 (P')，NOGAP=1 去掉记忆间隙 */
static I S23, S6, TWO3, FOUR3, EIGHT3, THIRD, S2, S12;
/* cert12 的变量替换（PROOF §B.4）：盒里第 6、7 个变量不再是 th、sg，而是有理参数
   s in [0,1]：th = (1-s^2)/(1+s^2)，sqrt(1-th^2) = 2s/(1+s^2)；
   u in [0,2]：u<=1 时 r=u，sg = +S23 (1-r^2)/(1+r^2)；u>=1 时 r=2-u，sg = -S23 (1-r^2)/(1+r^2)；两支都有 q = sqrt(2-3sg^2) = 2 sqrt2 r/(1+r^2)。
   这样 th、sqrt(1-th^2)、sg、q 都是参数的有理函数，在 th=1、sg^2=2/3 处没有无界导数。盒不跨 u=1（初始就分成两盒，二分点不会落在 1 的两侧）。 */
static int ubranch(I u) { if (u.hi <= 1) return 1; if (u.lo >= 1) return -1; fprintf(stderr, "box straddles u=1\n"); exit(3); }
static void A_th(A sv, A *th, A *sq1) {   /* th 与 sqrt(1-th^2) */
    A s2 = Asq(sv), den = Aadd(cA(pt(1)), s2);
    *th = Adv(Asub(cA(pt(1)), s2), den); *sq1 = Adv(Asc(2, sv), den);
}
static void A_sgq(A u, A *sg, A *q) {
    int br = ubranch(u.v);
    A r = (br > 0) ? u : Asub(cA(pt(2)), u);
    A r2 = Asq(r), den = Aadd(cA(pt(1)), r2);
    A f = Adv(Asub(cA(pt(1)), r2), den);
    *sg = AmulI(S23, f); if (br < 0) *sg = Aneg(*sg);
    *q = AmulI(S2, Adv(Asc(2, r), den));
}
static void I_th(I sv, I *th, I *sq1) {
    I s2 = sq(sv), den = add(pt(1), s2);
    *th = dv(sub(pt(1), s2), den); *sq1 = dv(scal(2, sv), den);
    if (th->lo < 0) th->lo = 0; if (th->hi > 1) th->hi = 1; if (sq1->lo < 0) sq1->lo = 0; if (sq1->hi > 1) sq1->hi = 1;   /* 真值都在 [0,1] */
}
static void I_sgq(I u, I *sg, I *q) {
    int br = ubranch(u);
    I r = (br > 0) ? u : sub(pt(2), u);
    I r2 = sq(r), den = add(pt(1), r2);
    I f = dv(sub(pt(1), r2), den);
    if (f.lo < -1) f.lo = -1; if (f.hi > 1) f.hi = 1;
    *sg = mul(S23, f); if (br < 0) *sg = neg(*sg);
    *q = mul(S2, dv(scal(2, r), den)); if (q->lo < 0) q->lo = 0;
}

/* 结果：每个判据分成“中心形式可用的光滑部分”(A) 与“自然扩张的非负附加项”(I, 只用下界) */
typedef struct { A BIa, BIb, B2, Bm, hx; double addA, addB, addL; int zok; A AL; } Parts;

static Parts parts(A c, A l, A x, A pv, A qv, A sv, A uv) {
    Parts P;
    A mu = Asq(pv), eta = Asq(qv);
    A th, sq1, sg, qq; A_th(sv, &th, &sq1); A_sgq(uv, &sg, &qq); (void)qq;
    A one = Ac(1);
    A a = Aadd(l, one), m = Aadd(x, mu);
    A x2 = Asq(x), up1 = Aadd(Asc(4, x2), one);
    A c2 = Asq(c), eps = Asub(one, c);
    A D = Aclamp0(Amul(mu, Aadd(Asc(2, x), mu)));
    A yt2 = Aclamp0(Amul(Asc(12, eta), D)), yt = Amul(AmulI(S12, Amul(qv, pv)), Asqrt(Aadd(Asc(2, x), mu)));
    A th2 = Asq(th);
    A w2 = Asc(0.5, Asq(sq1));   /* (1-th^2)/2 */
    A eh = Asub(Asc(0.5, w2), Asc(0.25, th2));
    A om2 = Amul(yt2, w2), t = Amul(th, yt);
    A s = Aadd(Aadd(a, one), Asc(3, m));
    A r2 = Aadd(Asq(s), om2), r = Asqrt(r2);
    A zT = Aadd(Aadd(Asc(2, Amul(a, m)), Asc(2, Asq(m))), x2);
    A zE = Aadd(zT, AmulI(THIRD, Amul(yt2, eh)));
    A B = Asc(2, Aadd(a, m)), beta = Asub(a, m);
    A KQ = Asub(Asq(B), x2);
    A st = Amul(sg, th);
    A st2 = Asq(st);
    /* ||G||^2 / yt^4 = 2/3 w2^2 + 2 w2 st^2 - 2/3 w2 th^2 + th^4/6 */
    A G2h = Aadd(Aadd(AmulI(TWO3, Asq(w2)), Asc(2, Amul(w2, st2))), Asub(Adv(Asq(th2), Ac(6)), AmulI(TWO3, Amul(w2, th2))));
    A trt3h = Asc(3, Amul(Amul(sg, Amul(th2, th)), Asub(Asq(sg), Ac(0.5))));
    A Hs = Aneg(Amul(Aadd(Aadd(Asc(20, Amul(a, m)), Asc(4, Asq(m))), x2), th2));
    Hs = Aadd(Hs, Amul(Asub(Aadd(Asc(8, Amul(a, m)), Asc(8, Asq(m))), Asc(6, x2)), w2));
    Hs = Aadd(Hs, Amul(Aadd(Asc(12, a), Asc(4, m)), Amul(Amul(w2, st), yt)));
    Hs = Aadd(Hs, Amul(Asc(4, beta), Amul(trt3h, yt)));
    Hs = Aadd(Hs, AmulI(FOUR3, Amul(yt2, Asq(eh))));
    Hs = Aadd(Hs, Amul(yt2, Aadd(Asc(2, Amul(w2, st2)), G2h)));
    /* Y^2 / yt^2 */
    /* hh 只以平方出现：hh^2 = w2 (B(s^2-om2) - 4 zE s)^2 / r2^2，避开 sqrt(w2) 在 th=1 处导数无界 */
    A hh2 = Amul(w2, Asq(Adv(Asub(Amul(B, Asub(Asq(s), om2)), Asc(4, Amul(zE, s))), r2)));
    A kh = Adv(Amul(Amul(yt, w2), Asub(Asc(4, zE), Asc(2, Amul(s, B)))), r2);
    A pM = Adv(Asub(Aadd(Asc(3, Amul(zE, Asq(s))), Asc(2, Amul(Amul(B, s), om2))), Amul(zE, om2)), r2);
    A wN = Asub(Aadd(AmulI(TWO3, Asq(w2)), Amul(st2, w2)), AmulI(THIRD, Amul(th2, w2)));
    A pt_ = Adv(Amul(Amul(yt, w2), st), r2);
    A pN = Adv(Amul(yt, Aadd(Asc(2, Amul(Amul(s, w2), st)), Amul(yt, wN))), r2);
    A Y2h = Aadd(Asc(2, hh2), AmulI(TWO3, Asq(kh)));
    Y2h = Aadd(Y2h, Asc(4, Amul(Asq(beta), Asub(th2, AmulI(FOUR3, Amul(yt2, Asq(pt_)))))));
    Y2h = Aadd(Y2h, Amul(Aadd(Asc(2, Amul(w2, st2)), G2h), yt2));
    Y2h = Asub(Y2h, AmulI(FOUR3, Amul(yt2, Asq(pN))));
    Y2h = Asub(Y2h, AmulI(frac(16, 3), Amul(Amul(beta, pM), pt_)));
    Y2h = Aadd(Y2h, Asc(2, Asub(Asc(2, Amul(Amul(B, w2), Amul(st, yt))), AmulI(FOUR3, Amul(pM, pN)))));
    Y2h = Aadd(Y2h, Amul(Asc(4, beta), Asub(Aadd(Amul(Amul(w2, st), yt), Amul(trt3h, yt)), AmulI(FOUR3, Amul(yt2, Amul(pt_, pN))))));
    Y2h = Aclamp0(Y2h);   /* Y^2 >= 0 */
    A dzh = Adv(Amul(yt, Aadd(Amul(Asc(2, Aadd(s, beta)), Amul(w2, st)), Amul(yt, Asub(Amul(w2, st2), AmulI(THIRD, Amul(th2, w2)))))), r2);
    A zeta0 = Adv(Aadd(Asub(Aadd(Asc(3, Amul(zE, Asq(s))), Asc(2, Amul(Amul(s, B), om2))), Amul(zE, om2)), AmulI(TWO3, Asq(om2))), r2);
    A zd = Aadd(zeta0, Amul(dzh, yt2));
    /* kappa_eff(c) = (k-1) + c^2 + eps (k-1-c)^2 / (2c - (k-1) eps)，作为 c 的函数参与中心形式（cert12；cert11 用整段 c 上的区间常数） */
    A K1 = cA(KM1);
    A KAPA = Aadd(Aadd(K1, c2), Adv(Amul(eps, Asq(Asub(K1, c))), Asub(Asc(2, c), Amul(K1, eps))));
    /* (V1) BI = c^2 Pn + c^2 KQ (1+eta) + eta (c^2 Hs - KAP (Y2h + 4/3 dzh^2 yt2)) */
    P.BIa = Aadd(Amul(Amul(c2, KQ), Aadd(one, eta)),
                 Amul(eta, Asub(Amul(c2, Hs), Amul(KAPA, Aadd(Y2h, AmulI(FOUR3, Amul(Asq(dzh), yt2)))))));
    if (DPOS < 0) DPOS = (D.v.lo > 0) ? 1 : 0;
    if (DPOS == 1) {
        A Pn = Adv(Amul(Amul(l, x2), Aadd(Aadd(Ac(4), Asc(6, m)), Asc(3, l))), D);
        P.BIa = Aadd(P.BIa, Amul(c2, Pn));
        P.addA = 0; P.addB = 0; P.zok = 0; P.BIb = cA(pt(-INFINITY));
    } else {
        I Dn = D.v;
        I Pnum = mul(mul(l.v, x2.v), add(add(pt(4), scal(6, m.v)), scal(3, l.v)));
        double pl = Pnum.lo > 0 ? Pnum.lo : 0;
        double Pn = (pl == 0) ? 0.0 : (Dn.hi > 0 ? -((-pl) / Dn.hi) : INFINITY);
        P.addA = (Pn == 0) ? 0.0 : mdn(c2.v.lo, Pn);
        P.addB = 0; P.zok = 0; P.BIb = cA(pt(-INFINITY));
    }
    /* (V2) */
    A sig = AmulI(RHO, up1);
    A CQ = Aadd(Asub(one, AmulI(TH, sig)), Adv(AmulI(TH, Amul(c2, KQ)), up1));
    A AL = Aadd(Asc(4, Asub(Aadd(Ac(2), l), sig)),
                Adv(AmulI(TH, Amul(c2, Amul(Asc(12, x2), Aadd(Aadd(Ac(4), Asc(6, m)), Asc(3, l))))), up1));
    A h2 = Adv(AmulI(TH, Amul(c2, Hs)), up1);
    P.B2 = Aadd(Amul(CQ, Aadd(one, eta)), Amul(eta, h2));
    P.AL = AL;
    if (DPOS == 1) {
        P.B2 = Aadd(P.B2, Adv(Amul(l, AL), Asc(12, D)));
        P.addL = 0;
    } else {
        double Ln;
        if (AL.v.lo >= 0) {
            I num = mul(l.v, pt(AL.v.lo)); double nl = num.lo > 0 ? num.lo : 0; I d12 = scal(12, D.v);
            Ln = (nl == 0) ? 0.0 : (d12.hi > 0 ? -((-nl) / d12.hi) : INFINITY);
        } else Ln = (l.v.hi <= 0) ? 0.0 : -INFINITY;
        P.addL = Ln;
    }
    /* (V3) c z_d + eps lambda_min_lb + 3 c x r；lambda_min_lb 与方向无关（魏尔界） */
    A f1 = Aadd(AmulI(S23, w2), Adv(th2, cA(S6)));
    A N2 = Amul(yt2, Asqrt(Aadd(AmulI(FOUR3, Amul(th2, w2)), Asq(f1))));
    A A2m = Aabs(Asc(2, beta));
    A lmin = Asub(Asub(Asub(zE, Asqrt(Aadd(Asc(4, Asq(zE)), Amul(Asq(B), om2)))), Amul(AmulI(S23, A2m), t)), N2);
    P.Bm = Aadd(Aadd(Amul(c, zd), Amul(eps, lmin)), Asc(3, Amul(Amul(c, x), r)));
    /* (V4) */
    P.hx = Asub(Adv(Amul(Amul(c, x), Aadd(Aadd(Ac(2), l), Asc(3, x))), up1), cA(XLO));
    return P;
}

typedef struct { I v[NV]; int d; } Box;
typedef struct { double BI, B2, Bm, hx; } Res;

/* lower bound: max(natural, centered) for a smooth part */
static double lowb(A whole, A cen, I *bx, double *ctr) {
    double nat = whole.v.lo;
    I acc = cen.v;
    for (int i = 0; i < NV; i++) {
        if (whole.d[i].lo == 0 && whole.d[i].hi == 0) continue;
        I dy = sub(bx[i], pt(ctr[i]));
        acc = add(acc, mul(whole.d[i], dy));
    }
    double cl = isnan(acc.lo) ? -INFINITY : acc.lo;
    if (isnan(nat)) nat = -INFINITY;
    return fmax(nat, cl);
}
static double addlo(double a, double b) { if (a == -INFINITY || b == -INFINITY) return -INFINITY; if (a == INFINITY || b == INFINITY) return INFINITY; return -((-a) - b); }

/* 单调性检验（cert12）：某判据光滑部分对变量 i 的导数区间在盒上定号时，它在盒上的最小值落在对应的面上，
   于是把变量 i 收成那个端点再求下界。DPOS 沿用原盒的取值，所以“光滑部分”是同一个函数；附加项仍用原盒的下界。 */
static A *pick(Parts *P, int k) { return k == 0 ? &P->BIa : k == 1 ? &P->B2 : k == 2 ? &P->Bm : &P->hx; }
static double smoothlb(I *bx, int k, int dpos, Parts *Wout) {
    A w[NV], cn[NV]; double ctr[NV];
    for (int i = 0; i < NV; i++) { w[i] = vA_(bx[i], i); ctr[i] = 0.5 * (bx[i].lo + bx[i].hi); if (!(ctr[i] >= bx[i].lo && ctr[i] <= bx[i].hi)) ctr[i] = bx[i].lo; cn[i] = vA_(pt(ctr[i]), i); }
    DPOS = dpos;
    Parts W = parts(w[0], w[1], w[2], w[3], w[4], w[5], w[6]);
    Parts C = parts(cn[0], cn[1], cn[2], cn[3], cn[4], cn[5], cn[6]);
    DPOS = -1;
    if (Wout) *Wout = W;
    return lowb(*pick(&W, k), *pick(&C, k), bx, ctr);
}
static int MONO = 1, SPLITMODE = 0, GAPL = 1, CEX = 0;
/* cert15：盒含 Delta_m = 0（DPOS=0）时，l A_L/(12D) 这一项要 A_L 在整盒上的下界非负。cert12 用自然区间扩张；
   这里取三者中最大的：自然扩张、一阶中心形式，以及“单调面”——A_L 只依赖 (c,l,x,mu)，它对某个变量的导数区间在盒上
   定号时，最小值在对应的面上，把这个变量收成那个端点后再取自然扩张与中心形式。三者都是 A_L 在盒上的下界。 */
static int ALFINE = 1;
static double altight(I *bx, Parts *W0, Parts *C0, double *ctr) {
    double lb = fmax(W0->AL.v.lo, lowb(W0->AL, C0->AL, bx, ctr));
    I rb[NV]; for (int i = 0; i < NV; i++) rb[i] = bx[i];
    int ch = 0;
    for (int i = 0; i < 4; i++) {
        if (rb[i].lo == rb[i].hi) continue;
        if (W0->AL.d[i].lo >= 0) { rb[i].hi = rb[i].lo; ch = 1; }
        else if (W0->AL.d[i].hi <= 0) { rb[i].lo = rb[i].hi; ch = 1; }
    }
    if (ch) {
        A w[NV], cn[NV]; double c2[NV];
        for (int i = 0; i < NV; i++) { w[i] = vA_(rb[i], i); c2[i] = 0.5 * (rb[i].lo + rb[i].hi); if (!(c2[i] >= rb[i].lo && c2[i] <= rb[i].hi)) c2[i] = rb[i].lo; cn[i] = vA_(pt(c2[i]), i); }
        DPOS = 0; Parts Wr = parts(w[0], w[1], w[2], w[3], w[4], w[5], w[6]);
        DPOS = 0; Parts Cr = parts(cn[0], cn[1], cn[2], cn[3], cn[4], cn[5], cn[6]); DPOS = -1;
        double l2 = fmax(Wr.AL.v.lo, lowb(Wr.AL, Cr.AL, rb, c2));
        if (l2 > lb) lb = l2;
    }
    return lb;
}
/* cert15：A_L 的间隙下界。A_L = 4(2+l-rho(1+4x^2)) + Theta c^2 12x^2(4+6m+3l)/(1+4x^2) 对 l 严格递增
   （导数 4 + 36 Theta c^2 x^2/(1+4x^2) > 0），满足间隙的点有 l >= Lg(c,x) = (x^2+Gamma(c))/c^2 - 1，
   所以这些点上 A_L(c,l,x,mu) >= A_L(c,Lg(c,x),x,mu)。后者只依赖 (c,x,mu)，取自然扩张与中心形式中较大者。
   evalbox 的 B2 只用于 (V2)，而 (V2) 只在满足间隙的点上要求；NOGAP 时不用这条界。 */
static int GAPAL = 1;
static A ALexpr(A c, A l, A x, A mu) {
    A one = Ac(1), x2 = Asq(x), up1 = Aadd(Asc(4, x2), one), c2 = Asq(c), m = Aadd(x, mu);
    A sig = AmulI(RHO, up1);
    return Aadd(Asc(4, Asub(Aadd(Ac(2), l), sig)),
                Adv(AmulI(TH, Amul(c2, Amul(Asc(12, x2), Aadd(Aadd(Ac(4), Asc(6, m)), Asc(3, l))))), up1));
}
static A ALgapA(A c, A x, A p) {
    A one = Ac(1), c2 = Asq(c);
    A G = Adv(Amul(c2, Asq(Asub(one, c2))), Amul(Aadd(one, c2), Aadd(one, Asc(4, c2))));
    A Lg = Asub(Adv(Aadd(Asq(x), G), c2), one);
    return ALexpr(c, Lg, x, Asq(p));
}
static double algap(I *bx, double *ctr) {
    A w = ALgapA(vA_(bx[0], 0), vA_(bx[2], 2), vA_(bx[3], 3));
    A cn = ALgapA(vA_(pt(ctr[0]), 0), vA_(pt(ctr[2]), 2), vA_(pt(ctr[3]), 3));
    return lowb(w, cn, bx, ctr);
}
/* l A_L/(12D) 在盒上的下界（盒含 D = 0），A_L 的下界为 allo：同 parts() 里 cert12 的写法 */
static double Lterm(I *bx, double allo) {
    I l = bx[1], x = bx[2], mu = sq(bx[3]);
    if (!(allo >= 0)) return (l.hi <= 0) ? 0.0 : -INFINITY;
    I D = clamp0(mul(mu, add(scal(2, x), mu)));
    I num = mul(l, pt(allo)); double nl = num.lo > 0 ? num.lo : 0; I d12 = scal(12, D);
    return (nl == 0) ? 0.0 : (d12.hi > 0 ? -((-nl) / d12.hi) : INFINITY);
}
static Res evalbox(I *bx) {
    A w[NV], cn[NV]; double ctr[NV];
    for (int i = 0; i < NV; i++) { w[i] = vA_(bx[i], i); ctr[i] = 0.5 * (bx[i].lo + bx[i].hi); if (!(ctr[i] >= bx[i].lo && ctr[i] <= bx[i].hi)) ctr[i] = bx[i].lo; cn[i] = vA_(pt(ctr[i]), i); }
    DPOS = -1;
    Parts W0 = parts(w[0], w[1], w[2], w[3], w[4], w[5], w[6]);
    int dpos = DPOS;
    Parts C0 = parts(cn[0], cn[1], cn[2], cn[3], cn[4], cn[5], cn[6]);
    DPOS = -1;
    double add_[4] = { W0.addA, W0.addL, 0, 0 };
    if (ALFINE && dpos == 0 && W0.AL.v.lo < 0 && bx[1].hi > 0) {
        double allo = altight(bx, &W0, &C0, ctr);
        if (GAPAL && !NOGAP && allo < 0) { double ag = algap(bx, ctr); if (ag > allo) allo = ag; }
        add_[1] = Lterm(bx, allo);
    }
    Res R; double *rv[4] = { &R.BI, &R.B2, &R.Bm, &R.hx };
    for (int k = 0; k < 4; k++) {
        double sl = lowb(*pick(&W0, k), *pick(&C0, k), bx, ctr);
        double lb = (k < 2) ? addlo(sl, add_[k]) : sl;
        if (MONO && lb < 0) {
            Parts W = W0;
            I rb[NV]; for (int i = 0; i < NV; i++) rb[i] = bx[i];
            for (int it = 0; it < 2; it++) {
                A *f = pick(&W, k); int ch = 0;
                for (int i = 0; i < NV; i++) {
                    if (rb[i].lo == rb[i].hi) continue;
                    if (f->d[i].lo >= 0) { rb[i].hi = rb[i].lo; ch = 1; }
                    else if (f->d[i].hi <= 0) { rb[i].lo = rb[i].hi; ch = 1; }
                }
                if (!ch) break;
                double s2 = smoothlb(rb, k, dpos, &W);
                double l2 = (k < 2) ? addlo(s2, add_[k]) : s2;
                if (l2 > lb) lb = l2;
                if (lb >= 0) break;
            }
        }
        *rv[k] = lb;
    }
    return R;
}

static int empty(I *v) {
    I c = v[0], l = v[1], x = v[2], mu = sq(v[3]), eta = sq(v[4]);
    I a = add(l, pt(1)), m = add(x, mu);
    if (sub(WW, scal(4, l)).hi < 0) return 1;
    if (sub(mul(sq(c), a), sq(x)).hi < 0) return 1;
    if (sub(add(a, scal(3, m)), dv(scal(4, sq(x)), c)).hi < 0) return 1;
    I D = mul(mu, add(scal(2, x), mu));
    /* cert15：(Y4) 来自 r_Q 窗口，去掉；换成定理 U 的窗口 (W1)(W2)。lam_plus 对 a+3m 与 x 递增。 */
    if (!NOWIN) {
        I a3 = add(a, scal(3, m));
        I lp = scal(0.5, add(add(a3, pt(1)), sqrtnn(add(sq(sub(a3, pt(1))), scal(16, sq(x))))));
        if (sub(lp, LAMW).lo > 0) return 1;                                              /* (W1) */
        if (sub(sq(lp), mul(LAMW, add(pt(1), scal(4, sq(x))))).lo > 0) return 1;           /* (W2) */
    }
    /* (M1) t <= sqrt6 (a-m)；(M2) omega^2 <= alpha (a-m+sqrt(2/3) t)，alpha = a+3m-4x^2/c */
    I th, sq1; I_th(v[5], &th, &sq1);
    I yt2 = mul(scal(12, eta), clamp0(D)), yt = sqrtnn(yt2), t = mul(th, yt);
    I am = sub(a, m);
    if (sub(t, mul(S6, am)).lo > 0) return 1;
    I om2 = mul(scal(0.5, yt2), sq(sq1));
    I alpha = sub(add(a, scal(3, m)), dv(scal(4, sq(x)), c));
    if (sub(om2, mul(alpha, add(am, mul(S23, t)))).lo > 0) return 1;
    /* (M1) 与 sg：三个本征值 sg t、(-sg +- sqrt(2-3 sg^2)) t/2 都 >= -(a-m) */
    I sg, q; I_sgq(v[6], &sg, &q);
    if (add(mul(sg, t), am).hi < 0) return 1;
    if (add(scal(0.5, mul(sub(neg(sg), q), t)), am).hi < 0) return 1;
    /* (P') 与 w 方向无关的可达性质（PROOF §9.2）：对 j=1,2,3，
       U_j = alpha + sum_{i<j}(beta + lam_(i)) >= eps (S_j(B) - omega)，
       lam_(i) 是 tau 的升序本征值，S_j(B) 是 {a+3m, beta+lam_i} 中最小 j 个之和。确定违反就丢掉。 */
    if (!NOPP) {
        I eps = sub(pt(1), c);
        I lam[3] = { mul(sg, t), scal(0.5, mul(sub(q, sg), t)), scal(0.5, mul(sub(neg(sg), q), t)) };
        I bv[4] = { add(a, scal(3, m)), add(am, lam[0]), add(am, lam[1]), add(am, lam[2]) };
        I om = mul(mul(yt, sq1), sqrtnn(pt(0.5)));
        for (int j = 1; j <= 3; j++) {
            /* 上界：U_j 的上端 = alpha.hi + min over (j-1)-子集 of sum (beta+lam).hi */
            double ub = INFINITY;
            if (j == 1) ub = alpha.hi;
            else {
                for (int s1 = 0; s1 < 3; s1++) for (int s2 = s1; s2 < 3; s2++) {
                    if (j == 2 && s2 != s1) continue;
                    if (j == 3 && s2 == s1) continue;
                    I acc = add(alpha, add(am, lam[s1]));
                    if (j == 3) acc = add(acc, add(am, lam[s2]));
                    if (acc.hi < ub) ub = acc.hi;
                }
            }
            /* 下界：S_j(B) 的下端 = min over j-子集 of sum bv.lo */
            double lb = INFINITY;
            for (int msk = 1; msk < 16; msk++) {
                if (__builtin_popcount(msk) != j) continue;
                I acc = pt(0);
                for (int i = 0; i < 4; i++) if (msk & (1 << i)) acc = add(acc, bv[i]);
                if (acc.lo < lb) lb = acc.lo;
            }
            I rhs = mul(eps, sub(pt(lb), om));       /* eps (S_j(B) - omega) 的下端在 .lo */
            if (getenv("DBGE")) printf("    j=%d ub %.6g lb %.6g om [%.4g,%.4g] rhs.lo %.6g\n", j, ub, lb, om.lo, om.hi, rhs.lo);
            if (sub(pt(ub), pt(rhs.lo)).hi < 0) return 1;
        }
    }
    return 0;
}
/* 记忆间隙（PROOF §9.1）：第 n>=2 拍的态有 c^2 a - x^2 >= Gamma(c) = c^2(1-c^2)^2/((1+c^2)(1+4c^2))。
   盒上确定违反时，该盒不需要验证 (V2)。 */
static int gapout(I *v) {
    if (NOGAP) return 0;
    I c = v[0], a = add(v[1], pt(1)), x = v[2];
    I c2 = sq(c), one = pt(1);
    I G = dv(mul(c2, sq(sub(one, c2))), mul(add(one, c2), add(one, scal(4, c2))));
    return sub(sub(mul(c2, a), sq(x)), G).hi < 0;
}
/* 盒收缩（只去掉确定不满足约束的点，所以被丢掉的部分不需要验证）：
   (R2) x^2 <= c^2 a 给 x <= c_hi sqrt(1 + l_hi)；
   (R4) 12 D (1+eta) <= W(1+4x^2) - 8l - 4l^2 给 D <= Dmax，而 D = mu(2x+mu) 对 mu、x 递增，所以 mu <= sqrt(x_lo^2 + Dmax) - x_lo。
   返回 1 表示收缩后为空。 */
static int contract(I *v) {
    I c = v[0], l = v[1];
    double xh = mul(pt(c.hi), sqrtnn(add(pt(1), pt(l.hi)))).hi;
    if (xh < v[2].hi) v[2].hi = xh;
    if (v[2].hi < v[2].lo) return 1;
    I x = v[2];
    /* cert15 的 (R4)：(W1)(W2) 即 lam_plus <= Lam(x) := min(LamW, sqrt((1+4x^2) LamW))。lam_plus 是 (lam-a3)(lam-1) = 4x^2
       的大根（a3 = a+3m），而 Lam(x) > 1，所以 lam_plus <= Lam(x) 推出 a3 <= Lam(x) - 4x^2/(Lam(x)-1)。右边的上界取
       T = Lam(x_hi) - 4x_lo^2/(Lam(x_hi)-1)（Lam 对 x 递增）。于是 mu <= (T - 1 - l_lo)/3 - x_lo，l <= T - 1 - 3(x_lo + mu_lo)。 */
    if (!NOWIN) {
        double cap = fmin(LAMW.hi, sqrtnn(mul(LAMW, add(pt(1), scal(4, sq(pt(x.hi)))))).hi);
        if (!(cap > 1)) { fprintf(stderr, "contract: Lam <= 1\n"); exit(3); }
        cap = sub(pt(cap), dv(scal(4, sq(pt(x.lo))), sub(pt(cap), pt(1)))).hi;
        double muh = sub(dv(sub(sub(pt(cap), pt(1)), pt(l.lo)), pt(3)), pt(x.lo)).hi;
        if (muh < 0) return 1;
        double ph = sqrtnn(pt(muh)).hi;          /* v[3] = p = sqrt(mu) */
        if (ph < v[3].hi) v[3].hi = ph;
        if (v[3].hi < v[3].lo) return 1;
        /* 同一条不等式也给 l 的上界：l <= T - 1 - 3(x_lo + mu_lo)，mu_lo = p_lo^2 */
        double lh = sub(sub(pt(cap), pt(1)), scal(3, add(pt(x.lo), sq(pt(v[3].lo))))).hi;
        if (lh < v[1].hi) v[1].hi = lh;
        if (v[1].hi < v[1].lo) return 1;
    }
    /* (R3) alpha = a + 3m - 4x^2/c >= 0 给 mu >= (4x^2/c - 3x - 1 - l)/3；右边对 x 递增（x >= x_lo > 3c/8），对 c、l 递减，取 x=x_lo、c=c_hi、l=l_hi */
    if (!(x.lo >= 0.375 * c.hi)) { fprintf(stderr, "contract: x_lo < 3c/8\n"); exit(3); }
    I g = dv(sub(sub(dv(scal(4, sq(pt(x.lo))), pt(c.hi)), scal(3, pt(x.lo))), add(pt(1), pt(l.hi))), pt(3));
    if (g.lo > 0) { double pl = sqrtnn(pt(g.lo)).lo; if (pl > v[3].lo) v[3].lo = pl; }   /* v[3] = p = sqrt(mu) */
    if (v[3].hi < v[3].lo) return 1;
    return 0;
}

/* (P') 的精细检查（PPFINE=1 时启用）：g_j = min_S max_T [alpha + sum_{i in S}(beta+lam_i) - eps sum_{T} bv] + eps*omega，
   S 是 tau 本征值的 (j-1) 元子集，T 是 {a+3m, beta+lam_1..3} 的 j 元子集（这正是 U_j - eps S_j(B) + eps omega）。
   每个 [..] 是光滑函数，上界取自然扩张与一阶中心形式中较小者；eps*omega 用自然扩张。
   若某个 j 的上界 < 0，则 (P') 在整盒确定违反。 */
static int PPFINE = 0;
static void ppvals(A c, A l, A x, A pv, A qv, A sv, A uv, A *alpha, A *beta, A *lam, A *bv) {
    A mu = Asq(pv), eta = Asq(qv); (void)eta;
    A th, sq1, sg, q; A_th(sv, &th, &sq1); A_sgq(uv, &sg, &q);
    A one = Ac(1), a = Aadd(l, one), m = Aadd(x, mu);
    A D = Aclamp0(Amul(mu, Aadd(Asc(2, x), mu)));
    A yt = Amul(AmulI(S12, Amul(qv, pv)), Asqrt(Aadd(Asc(2, x), mu))), t = Amul(th, yt); (void)D;
    *beta = Asub(a, m);
    *alpha = Asub(Aadd(a, Asc(3, m)), Adv(Asc(4, Asq(x)), c));
    lam[0] = Amul(sg, t); lam[1] = Asc(0.5, Amul(Asub(q, sg), t)); lam[2] = Asc(0.5, Amul(Asub(Aneg(sg), q), t));
    bv[0] = Aadd(a, Asc(3, m)); for (int i = 0; i < 3; i++) bv[i + 1] = Aadd(*beta, lam[i]);
}
static double upb(A whole, A cen, I *bx, double *ctr) {   /* 上界 = -(下界 of -f) */
    return -lowb(Aneg(whole), Aneg(cen), bx, ctr);
}
static int ppfine_violated(I *bx) {
    A w[NV], cn[NV]; double ctr[NV];
    for (int i = 0; i < NV; i++) { w[i] = vA_(bx[i], i); ctr[i] = 0.5 * (bx[i].lo + bx[i].hi); if (!(ctr[i] >= bx[i].lo && ctr[i] <= bx[i].hi)) ctr[i] = bx[i].lo; cn[i] = vA_(pt(ctr[i]), i); }
    A al, be, la[3], bv[4], alc, bec, lac[3], bvc[4];
    ppvals(w[0], w[1], w[2], w[3], w[4], w[5], w[6], &al, &be, la, bv);
    ppvals(cn[0], cn[1], cn[2], cn[3], cn[4], cn[5], cn[6], &alc, &bec, lac, bvc);
    I c = bx[0], eta = sq(bx[4]), mu = sq(bx[3]), x = bx[2], th, sq1; I_th(bx[5], &th, &sq1);
    I D = clamp0(mul(mu, add(scal(2, x), mu)));
    I yt2 = clamp0(mul(scal(12, eta), D));
    I om = mul(mul(sqrtnn(yt2), sq1), sqrtnn(pt(0.5)));
    double epsom = mul(sub(pt(1), c), om).hi;
    A epsA = Asub(Ac(1), w[0]), epsC = Asub(Ac(1), cn[0]);
    for (int j = 1; j <= 3; j++) {
        double best = INFINITY;   /* min over S */
        int nS = (j == 1) ? 1 : 3;
        for (int si = 0; si < nS; si++) {
            A U = al, Uc = alc;
            if (j == 2) { U = Aadd(U, Aadd(be, la[si])); Uc = Aadd(Uc, Aadd(bec, lac[si])); }
            if (j == 3) { for (int z = 0; z < 3; z++) if (z != si) { U = Aadd(U, Aadd(be, la[z])); Uc = Aadd(Uc, Aadd(bec, lac[z])); } }
            double worstT = -INFINITY;   /* max over T */
            for (int msk = 1; msk < 16; msk++) {
                if (__builtin_popcount(msk) != j) continue;
                A sT = Ac(0), sTc = Ac(0);
                for (int i = 0; i < 4; i++) if (msk & (1 << i)) { sT = Aadd(sT, bv[i]); sTc = Aadd(sTc, bvc[i]); }
                double ub = upb(Asub(U, Amul(epsA, sT)), Asub(Uc, Amul(epsC, sTc)), bx, ctr);
                if (ub > worstT) worstT = ub;
            }
            if (worstT < best) best = worstT;
        }
        if (best + epsom < 0 && -((-best) - epsom) < 0) return 1;
    }
    return 0;
}
/* (V2) 只需在满足间隙的点上成立：把盒的 x 上端收到 sqrt(max_box(c^2 a - Gamma(c)))（PROOF 引理 C2）。
   返回 1：盒上处处违反间隙（不需要 V2）；返回 0：*out 为收缩后的盒（可能未变）。 */
static int gapclip(I *v, I *out) {
    for (int i = 0; i < NV; i++) out[i] = v[i];
    if (NOGAP) return 0;
    I c = v[0], a = add(v[1], pt(1));
    I c2 = sq(c), one = pt(1);
    I G = dv(mul(c2, sq(sub(one, c2))), mul(add(one, c2), add(one, scal(4, c2))));
    double X2 = sub(mul(c2, a), G).hi;
    if (X2 < 0) return 1;
    double xm = sqrtnn(pt(X2)).hi;
    if (xm < out[2].lo) return 1;
    if (xm < out[2].hi) out[2].hi = xm;
    /* cert15：再把 l 的下端抬到间隙允许的范围。满足间隙的点有 1 + l >= (x^2 + Gamma(c))/c^2，
       而 x^2/c^2 与 Gamma(c)/c^2 = (1-c^2)^2/((1+c^2)(1+4c^2)) 都随 c 递减、前者随 x 递增，
       所以盒里满足间隙的点有 l >= (x_lo^2 + Gamma(c_hi))/c_hi^2 - 1（取下界）。只去掉确定违反间隙的点。 */
    if (GAPL) {
        I ch = pt(v[0].hi), ch2 = sq(ch);
        I G1 = dv(mul(ch2, sq(sub(one, ch2))), mul(add(one, ch2), add(one, scal(4, ch2))));
        double lnew = sub(dv(add(sq(pt(out[2].lo)), G1), ch2), one).lo;
        if (lnew > out[1].lo) out[1].lo = lnew;
        if (out[1].lo > out[1].hi) return 1;
    }
    return 0;
}
static Res fulleval(I *v, int *gskip) {
    Res R = evalbox(v);
    I w[NV];
    *gskip = gapclip(v, w);
    if (*gskip) R.B2 = INFINITY;
    else if (w[2].hi < v[2].hi || w[1].lo > v[1].lo) R.B2 = evalbox(w).B2;
    return R;
}
static Res LASTR; static int LASTG;   /* score() 最近一次的结果，主循环里通过的叶直接用它，不再重算 */
static double score(I *v, int *pass) {
    int g; Res R = fulleval(v, &g); LASTR = R; LASTG = g;
    double s = fmin(fmin(R.BI, R.B2), fmin(R.Bm, R.hx));
    *pass = (R.BI >= 0) && (R.B2 >= 0) && (R.Bm > 0) && (R.hx >= 0);
    return s;
}
static void setkap(I C) {
    I eps = sub(pt(1), C);
    KAP = add(add(KM1, sq(C)), dv(mul(eps, sq(sub(KM1, C))), sub(scal(2, C), mul(KM1, eps))));
}

/* 点模式输入仍用 (th, sg)，换成 (s, u)；只用于数值对照 */
static void conv(double *z) {
    z[3] = sqrt(z[3] > 0 ? z[3] : 0); z[4] = sqrt(z[4] > 0 ? z[4] : 0);   /* mu, eta -> p, q */
    double th = z[5], sg = z[6], S = sqrt(2.0 / 3.0);
    if (th > 1) th = 1; if (th < 0) th = 0;
    z[5] = sqrt((1 - th) / (1 + th));
    double r = fabs(sg) / S; if (r > 1) r = 1;
    double rr = sqrt((1 - r) / (1 + r));
    z[6] = (sg >= 0) ? rr : 2 - rr;
}
int main(int argc, char **argv) {
    fesetround(FE_UPWARD);
    setvbuf(stdout, NULL, _IOLBF, 0);
    NOPP = getenv("NOPP") != NULL; NOGAP = getenv("NOGAP") != NULL; CONTRACT = getenv("CONTRACT") != NULL; PPFINE = getenv("PPFINE") != NULL; MONO = getenv("NOMONO") == NULL; ALFINE = getenv("NOALFINE") == NULL; SPLITMODE = getenv("SPLITMODE") ? atoi(getenv("SPLITMODE")) : 0; GAPL = getenv("NOGAPL") == NULL; GAPAL = getenv("NOGAPAL") == NULL; CEX = getenv("CEX") != NULL; if (CEX) printf("  diagnostic counterexample search on (CEX)\n");
    if (PPFINE) printf("  fine (P') check on\n");
    if (CONTRACT) printf("  box contraction on\n");
    if (NOPP || NOGAP) printf("  MUTATION: NOPP=%d NOGAP=%d\n", NOPP, NOGAP);
    S23 = sqrtnn(frac(2, 3)); S2 = sqrtnn(pt(2)); S6 = sqrtnn(pt(6)); S12 = sqrtnn(pt(12)); TWO3 = frac(2, 3); FOUR3 = frac(4, 3); EIGHT3 = frac(8, 3); THIRD = frac(1, 3);
    if (argc > 1 && !strcmp(argv[1], "P")) {
        KK = pt(atof(argv[2])); TH = pt(atof(argv[3])); RHO = pt(atof(argv[4])); XLO = pt(atof(argv[5])); WW = pt(atof(argv[6]));
        KM1 = sub(KK, pt(1));
        double z[NV];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6]) == 7) {
            conv(z); I v[NV]; for (int i = 0; i < NV; i++) v[i] = pt(z[i]);
            setkap(v[0]);
            Res R = evalbox(v);
            printf("%.17g %.17g %.17g %.17g\n", R.BI, R.B2, R.Bm, R.hx);
        }
        return 0;
    }
    if (argc > 1 && !strcmp(argv[1], "S")) {   /* 可靠性检验：S k TH rho xlo W LW，stdin 每行 14 个数（盒）+ 7 个数（盒内一点，原变量）；
                                                 输出：contract 是否丢盒、收缩后是否仍含该点、empty、ppfine、fulleval 的四个下界、该点是否被 gapclip 判为可跳过 */
        KK = pt(atof(argv[2])); TH = pt(atof(argv[3])); RHO = pt(atof(argv[4])); XLO = pt(atof(argv[5])); WW = pt(atof(argv[6])); LAMW = pt(atof(argv[7]));
        KM1 = sub(KK, pt(1)); NOWIN = getenv("NOWIN") != NULL;
        double z[2*NV], y[NV];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6], &z[7], &z[8], &z[9], &z[10], &z[11], &z[12], &z[13]) == 14
               && scanf("%lf %lf %lf %lf %lf %lf %lf", &y[0], &y[1], &y[2], &y[3], &y[4], &y[5], &y[6]) == 7) {
            conv(y);
            I v[NV]; for (int i = 0; i < NV; i++) v[i] = mk(z[2*i], z[2*i+1]);
            setkap(v[0]);
            int ce = contract(v), inside = 1;
            for (int i = 0; i < NV; i++) if (y[i] < v[i].lo || y[i] > v[i].hi) inside = 0;
            int em = ce ? -1 : empty(v), pp = ce ? -1 : ppfine_violated(v);
            int g = 0; Res R = {0, 0, 0, 0};
            if (!ce) R = fulleval(v, &g);
            I yp[NV], yw[NV]; for (int i = 0; i < NV; i++) yp[i] = pt(y[i]);
            int gp = gapclip(yp, yw);
            printf("%d %d %d %d %.17g %.17g %.17g %.17g %d %d\n", ce, inside, em, pp, R.BI, R.B2, R.Bm, R.hx, g, gp);
        }
        return 0;
    }
    if (argc > 1 && !strcmp(argv[1], "G")) {   /* 诊断：G k TH rho xlo W，stdin 一行 14 个数；打印 B2 光滑部分的值区间与各导数区间 */
        KK = pt(atof(argv[2])); TH = pt(atof(argv[3])); RHO = pt(atof(argv[4])); XLO = pt(atof(argv[5])); WW = pt(atof(argv[6])); KM1 = sub(KK, pt(1));
        double z[2*NV];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6], &z[7], &z[8], &z[9], &z[10], &z[11], &z[12], &z[13]) == 14) {
            I v[NV]; A w[NV]; for (int i = 0; i < NV; i++) { v[i] = mk(z[2*i], z[2*i+1]); w[i] = vA_(v[i], i); }
            setkap(v[0]); DPOS = -1;
            Parts W = parts(w[0], w[1], w[2], w[3], w[4], w[5], w[6]);
            int gk = getenv("GK") ? atoi(getenv("GK")) : 1; A *f = pick(&W, gk);
            printf("crit %d DPOS %d addA %.4g addL %.4g val [%.4g,%.4g]\n", gk, DPOS, W.addA, W.addL, f->v.lo, f->v.hi);
            for (int i = 0; i < NV; i++) printf("  d%d [%.4g,%.4g] x width %.3g -> %.4g\n", i, f->d[i].lo, f->d[i].hi, v[i].hi - v[i].lo, fmax(fabs(f->d[i].lo), fabs(f->d[i].hi)) * (v[i].hi - v[i].lo) / 2);
            Res R = evalbox(v); printf("  lb BI %.4g B2 %.4g Bm %.4g hx %.4g\n", R.BI, R.B2, R.Bm, R.hx);
        }
        return 0;
    }
    if (argc > 1 && !strcmp(argv[1], "E")) {   /* 盒模式：E k xlo W，stdin 每行 14 个数（各变量 lo hi） */
        KK = pt(atof(argv[2])); XLO = pt(atof(argv[3])); WW = pt(atof(argv[4])); KM1 = sub(KK, pt(1));
        double z[2*NV];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6], &z[7], &z[8], &z[9], &z[10], &z[11], &z[12], &z[13]) == 14) {
            I v[NV]; for (int i = 0; i < NV; i++) v[i] = mk(z[2*i], z[2*i+1]);
            setkap(v[0]);
            printf("empty %d ppfine %d\n", empty(v), ppfine_violated(v));
        }
        return 0;
    }
    if (argc > 1 && !strcmp(argv[1], "Q")) {   /* 约束点模式：Q k xlo W LW，stdin 每行 7 个变量；输出 empty 与 gapout */
        KK = pt(atof(argv[2])); XLO = pt(atof(argv[3])); WW = pt(atof(argv[4])); KM1 = sub(KK, pt(1)); LAMW = pt(atof(argv[5])); NOWIN = getenv("NOWIN") != NULL;
        double z[NV];
        while (scanf("%lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6]) == 7) {
            conv(z); I v[NV]; for (int i = 0; i < NV; i++) v[i] = pt(z[i]);
            { I w[NV]; printf("%d %d\n", empty(v), gapclip(v, w)); }
        }
        return 0;
    }
    if (argc < 17) { fprintf(stderr, "usage\n"); return 2; }
    long an = atol(argv[1]), ad = atol(argv[2]), bn = atol(argv[3]), bd = atol(argv[4]);
    KK = frac(atol(argv[5]), atol(argv[6])); TH = frac(atol(argv[7]), atol(argv[8]));
    RHO = frac(atol(argv[9]), atol(argv[10])); XLO = frac(atol(argv[11]), atol(argv[12])); WW = frac(atol(argv[13]), atol(argv[14]));
    LAMW = frac(atol(argv[15]), atol(argv[16]));
    int maxdepth = argc > 17 ? atoi(argv[17]) : 60;
    long maxsec = argc > 18 ? atol(argv[18]) : 500;
    NOWIN = getenv("NOWIN") != NULL; if (NOWIN) printf("  MUTATION: NOWIN=1\n");
    if (KK.lo != KK.hi || TH.lo != TH.hi || RHO.lo != RHO.hi || XLO.lo != XLO.hi || WW.lo != WW.hi || LAMW.lo != LAMW.hi) { fprintf(stderr, "params not dyadic\n"); return 2; }
    KM1 = sub(KK, pt(1));
    I C = mk(frac(an, ad).lo, frac(bn, bd).hi);
    I eps = sub(pt(1), C);
    I den2 = sub(scal(2, C), mul(KM1, eps));
    I den1 = sub(sub(pt(1), sq(C)), mul(KK, sq(eps)));
    printf("c in [%ld/%ld,%ld/%ld] k=%s/%s TH=%s/%s rho=%s/%s xlo=%s/%s W=%s/%s LW=%s/%s\n", an, ad, bn, bd, argv[5], argv[6], argv[7], argv[8], argv[9], argv[10], argv[11], argv[12], argv[13], argv[14], argv[15], argv[16]);
    printf("  side: k-1 >= %.6g (>0), 1-c^2-k eps^2 >= %.6g (>0), 2c-(k-1)eps >= %.6g (>0), c - xlo >= %.6g (>0)\n", KM1.lo, den1.lo, den2.lo, sub(C, XLO).lo);
    if (!(KM1.lo > 0 && den1.lo > 0 && den2.lo > 0 && sub(C, XLO).lo > 0)) { printf("  side FAIL\n"); return 1; }
    setkap(C);
    printf("  kappa_eff in [%.10g, %.10g]\n", KAP.lo, KAP.hi);
    I lmax = scal(0.25, WW), amax = add(pt(1), lmax);
    I xmax = mul(pt(C.hi), sqrtnn(amax));
    I mumax = dv(sub(LAMW, pt(1)), pt(3));   /* (W1)：1 + 3(x + mu) <= a + 3m <= LamW，所以 mu <= (LamW-1)/3 */
    Box b0; b0.d = 0;
    b0.v[0] = C; b0.v[1] = mk(0, lmax.hi);
    if (getenv("LSPLIT")) {   /* LSPLIT=i/n（n 为 2 的幂）：只验证 l 在 [lmax*i/n, lmax*(i+1)/n] 的部分；各片的并覆盖全段 */
        int li, ln; if (sscanf(getenv("LSPLIT"), "%d/%d", &li, &ln) != 2 || ln <= 0 || (ln & (ln - 1)) || li < 0 || li >= ln) { fprintf(stderr, "bad LSPLIT\n"); return 2; }
        double step = lmax.hi / ln;   /* lmax = W/4 二进有理，除以 2 的幂精确 */
        if (lmax.lo != lmax.hi) { fprintf(stderr, "lmax not exact\n"); return 2; }
        b0.v[1] = mk(step * li, step * (li + 1));
        printf("  l piece %d/%d: [%.17g, %.17g]\n", li, ln, b0.v[1].lo, b0.v[1].hi);
    } b0.v[2] = mk(XLO.lo, xmax.hi); b0.v[3] = mk(0, sqrtnn(mumax).hi);   /* p = sqrt(mu) */
    b0.v[4] = mk(0, sqrtnn(dv(pt(1), KM1)).hi);                            /* q = sqrt(eta) */ b0.v[5] = mk(0, 1); b0.v[6] = mk(0, 2);   /* s, u：见 A_th、A_sgq */
    if (getenv("SUBBOX")) {   /* 只用于变异检验：把初始盒与给定的子盒相交（这时不可能输出整段的证据） */
        double z[2*NV]; if (sscanf(getenv("SUBBOX"), "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &z[0], &z[1], &z[2], &z[3], &z[4], &z[5], &z[6], &z[7], &z[8], &z[9], &z[10], &z[11], &z[12], &z[13]) != 14) { fprintf(stderr, "bad SUBBOX\n"); return 2; }
        for (int i = 0; i < NV; i++) { if (z[2*i] > b0.v[i].lo) b0.v[i].lo = z[2*i]; if (z[2*i+1] < b0.v[i].hi) b0.v[i].hi = z[2*i+1]; }
        printf("  SUBBOX: restricted to a sub-box (diagnostic)\n");
    }
    printf("  initial box:"); for (int i = 0; i < NV; i++) printf(" [%.10g,%.10g]", b0.v[i].lo, b0.v[i].hi); printf("\n");
    double w0[NV]; for (int i = 0; i < NV; i++) w0[i] = b0.v[i].hi - b0.v[i].lo; w0[0] = 0.05;  /* c 的标尺：c 段宽 0.0025 视同相对宽度 0.05 */
    size_t cap = 1 << 20, n = 0; Box *st = malloc(cap * sizeof(Box));
    { Box bm = b0, bp = b0; bm.v[6] = mk(1, 2); bp.v[6] = mk(0, 1); bm.d = bp.d = 1;   /* u 在 1 处先分开 */
      const char *us = getenv("USIDE");   /* 只用于变异检验：USIDE=lo 或 hi 只验证 u 的一半（这时不可能输出 PASS 作为整段的证据） */
      if ((!us || strcmp(us, "lo")) && b0.v[6].hi > 1) { if (bm.v[6].lo < b0.v[6].lo) bm.v[6].lo = b0.v[6].lo; st[n++] = bm; }
      if ((!us || strcmp(us, "hi")) && b0.v[6].lo < 1) { if (bp.v[6].hi > b0.v[6].hi) bp.v[6].hi = b0.v[6].hi; st[n++] = bp; }
      if (us) printf("  USIDE=%s: only half of the u range (diagnostic)\n", us); }
    long long nev = 0, nok = 0, nemp = 0, nfail = 0, ngap = 0, niter = 0; int maxd = 0;
    double worst[4] = {INFINITY, INFINITY, INFINITY, INFINITY}; Box wb2 = b0;   /* wb2：B2 下界最小的叶盒，只用于报告 */
    time_t t0 = time(NULL); int timeout = 0;
    while (n) {
        if ((++niter & 0x3fff) == 0 && time(NULL) - t0 > maxsec) { timeout = 1; break; }
        Box Bx = st[--n];
        if (Bx.d > maxd) maxd = Bx.d;
        if ((CONTRACT && contract(Bx.v)) || empty(Bx.v) || (PPFINE && !NOPP && ppfine_violated(Bx.v))) { nemp++; nev++; continue; }
        int pass; double sc = score(Bx.v, &pass); nev++;
        if (pass) {
            int g = LASTG; Res R = LASTR; if (g) ngap++;
            if (R.BI < worst[0]) worst[0] = R.BI; if (R.B2 < worst[1]) { worst[1] = R.B2; wb2 = Bx; }
            if (R.Bm < worst[2]) worst[2] = R.Bm; if (R.hx < worst[3]) worst[3] = R.hx;
            nok++; continue;
        }
        if (CEX) {   /* 诊断（CEX=1，只用于变异检验，只会多报失败）：盒中心满足约束而某个方括号在该点为负时，报告反例并算作失败 */
            I pc[NV], pw[NV]; for (int i = 0; i < NV; i++) pc[i] = pt(0.5 * (Bx.v[i].lo + Bx.v[i].hi));
            for (int i = 0; i < NV; i++) pw[i] = pc[i];
            if (!(CONTRACT && contract(pw)) && !empty(pc) && !(PPFINE && !NOPP && ppfine_violated(pc))) {
                int gp; Res Rp = fulleval(pc, &gp);
                if (Rp.BI < 0 || Rp.B2 < 0 || Rp.Bm <= 0 || Rp.hx < 0) {
                    nfail++;
                    if (nfail <= 5) { printf("  COUNTEREXAMPLE point (BI %.4g B2 %.4g Bm %.4g hx %.4g gapskip %d):", Rp.BI, Rp.B2, Rp.Bm, Rp.hx, gp); for (int i = 0; i < NV; i++) printf(" %.12g", pc[i].lo); printf("\n"); }
                    if (nfail >= 20) break;
                    continue;
                }
            }
        }
        if (Bx.d >= maxdepth) {
            nfail++;
            if (nfail <= 5) { Res R = evalbox(Bx.v); printf("  FAIL box (BI %.3g B2 %.3g Bm %.3g hx %.3g):", R.BI, R.B2, R.Bm, R.hx); for (int i = 0; i < NV; i++) printf(" [%.10g,%.10g]", Bx.v[i].lo, Bx.v[i].hi); printf("\n"); }
            if (nfail >= 20) break;
            continue;
        }
        int k = 0; double best = -INFINITY, bw = -1;
        Res Rs = LASTR;
        for (int j = 0; j < NV; j++) { double rw = (Bx.v[j].hi - Bx.v[j].lo) / w0[j]; if (rw > bw) { bw = rw; k = j; } }
        if (SPLITMODE != 0 && !(SPLITMODE == 2 && Bx.d % 4 == 0)) {
            /* 只影响速度：按未通过的判据的光滑部分（中心形式用的导数区间）选方向，取 max_i |d_i| * 宽度_i 最大的变量；
               l A_L/(12D) 的下界为 -inf 时用 A_L 的导数；c 仍按相对宽度优先 */
            Parts W; I *b = Bx.v; A w[NV]; for (int i = 0; i < NV; i++) w[i] = vA_(b[i], i);
            DPOS = -1; W = parts(w[0], w[1], w[2], w[3], w[4], w[5], w[6]); DPOS = -1;
            double sp[NV] = {0};
            A *fs[5]; int nf = 0;
            if (Rs.BI < 0) fs[nf++] = &W.BIa;
            if (Rs.B2 < 0) { fs[nf++] = &W.B2; if (W.addL == -INFINITY) fs[nf++] = &W.AL; }
            if (Rs.Bm <= 0) fs[nf++] = &W.Bm;
            if (Rs.hx < 0) fs[nf++] = &W.hx;
            for (int f = 0; f < nf; f++) for (int i = 0; i < NV; i++) {
                double g_ = fmax(fabs(fs[f]->d[i].lo), fabs(fs[f]->d[i].hi)); if (isnan(g_)) g_ = INFINITY;
                double v_ = g_ * (b[i].hi - b[i].lo); if (b[i].hi - b[i].lo <= 0) v_ = 0;
                if (v_ > sp[i]) sp[i] = v_;
            }
            double bsp = -1; for (int i = 1; i < NV; i++) if (sp[i] > bsp) { bsp = sp[i]; k = i; }
            if (bsp <= 0) { bw = -1; for (int j = 1; j < NV; j++) { double rw = (b[j].hi - b[j].lo) / w0[j]; if (rw > bw) { bw = rw; k = j; } } }
            { double rc = (b[0].hi - b[0].lo) / w0[0], rm = 0; for (int j = 1; j < NV; j++) { double rw = (b[j].hi - b[j].lo) / w0[j]; if (rw > rm) rm = rw; } if (rc > rm) k = 0; }
        } else if (Bx.d % 2 == 0) {
            best = -INFINITY;
            for (int j = 1; j < NV; j++) {
                if (Bx.v[j].hi - Bx.v[j].lo <= 0) continue;
                double mid = 0.5 * (Bx.v[j].lo + Bx.v[j].hi);
                Box b1 = Bx, b2 = Bx; b1.v[j].hi = mid; b2.v[j].lo = mid;
                int p1, p2;
                int mo = MONO; MONO = 0;   /* 选分割方向时不用单调性检验（只影响速度） */
                double s1 = empty(b1.v) ? INFINITY : score(b1.v, &p1);
                double s2 = empty(b2.v) ? INFINITY : score(b2.v, &p2);
                MONO = mo;
                nev += 2;
                double mn = fmin(s1, s2) + 1e-3 * fabs(sc) * (Bx.v[j].hi - Bx.v[j].lo) / w0[j];
                if (mn > best) { best = mn; k = j; }
            }
            { double rc = (Bx.v[0].hi - Bx.v[0].lo) / w0[0], rm = 0; for (int j = 1; j < NV; j++) { double rw = (Bx.v[j].hi - Bx.v[j].lo) / w0[j]; if (rw > rm) rm = rw; } if (rc > rm) k = 0; }
        }
        double mid = 0.5 * (Bx.v[k].lo + Bx.v[k].hi);
        if (!(mid > Bx.v[k].lo && mid < Bx.v[k].hi)) { nfail++; continue; }
        Box b1 = Bx, b2 = Bx; b1.v[k].hi = mid; b2.v[k].lo = mid; b1.d = b2.d = Bx.d + 1;
        if (n + 2 > cap) { cap *= 2; st = realloc(st, cap * sizeof(Box)); }
        st[n++] = b1; st[n++] = b2;
    }
    if (timeout && getenv("STATS")) for (size_t q = n; q > 0 && q + 8 > n; q--) { Res R = evalbox(st[q-1].v); printf("  pending d=%d (BI %.3g B2 %.3g Bm %.3g hx %.3g):", st[q-1].d, R.BI, R.B2, R.Bm, R.hx); for (int i = 0; i < NV; i++) printf(" [%.6g,%.6g]", st[q-1].v[i].lo, st[q-1].v[i].hi); printf("\n"); }
    printf("  boxes evaluated %lld, leaves verified %lld (of which V2 skipped by gap %lld), leaves empty %lld, max depth %d, failed %lld, %lds -> %s\n",
           nev, nok, ngap, nemp, maxd, nfail, (long)(time(NULL) - t0), (nfail || timeout || n) ? (timeout ? "TIMEOUT" : "FAIL") : "PASS");
    if (getenv("WORST")) { printf("  worst B2 leaf d=%d:", wb2.d); for (int i = 0; i < NV; i++) printf(" [%.10g,%.10g]", wb2.v[i].lo, wb2.v[i].hi); printf("\n"); }
    printf("  min over verified leaves of lower bounds: BI %.4g  B2 %.4g  Bm %.4g  hx %.4g\n", worst[0], worst[1], worst[2], worst[3]);
    return (nfail || timeout || n) ? 1 : 0;
}
