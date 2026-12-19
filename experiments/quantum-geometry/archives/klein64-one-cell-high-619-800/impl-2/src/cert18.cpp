// cert18.cpp -- independent interval certificate for the s15 PROOF.md (window of Theorem U instead of the r_Q
// window), derived from the r14 certificate cert2.cpp for J.5.25 Scheme 2.  Written from the s15 PROOF.md,
// the J.5.25 page and the text of Theorem U only.
// Usage:
//   cert18 RUN ca_n ca_d cb_n cb_d k_n k_d TH_n TH_d g_n g_d xlo_n xlo_d W_n W_d LW_n LW_d l0_n l0_d l1_n l1_d maxdepth seconds ckpt [opts]
//   cert18 RESUME ckpt seconds
//   cert18 POINT k_n k_d TH_n TH_d g_n g_d xlo_n xlo_d W_n W_d LW_n LW_d  (stdin: "c l x mu eta theta sigma")
//   cert18 CTEST k_n k_d TH_n TH_d g_n g_d xlo_n xlo_d W_n W_d LW_n LW_d ca_n ca_d cb_n cb_d nbox seed
//   cert18 TEST  (same as CTEST, plus npt; prints box lower bounds and sample points for an external check)
// opts: NOPP NOGAP NOW2 NOCONTRACT NOMONO NOGAPC NOALG CONT MARGIN=<double>
//   NOW2   : drop window condition (W2) (constraint and contraction), keep (W1)
//   NOGAP  : require B_II on every point (no memory gap)
//   NOGAPC : do not contract the box by the gap for B_II (speed/diagnostic only; still sound)
//   NOALG  : do not use the gap lower bound of A_Theta (speed/diagnostic only; still sound)
//   MARGIN : acceptance thresholds BI >= MARGIN, B2 >= MARGIN (diagnostic copy of the criterion; default 0)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <vector>
#include <string>
#include "s18eval.h"

struct Node { double lo[NV], hi[NV]; int sb; unsigned flags; int depth; long long id; };
// audit records (AUDIT mode only): status bit0 empty, bit1+k criterion k verified here with lower bound lb[k]
struct Rec { unsigned status; double lb[4]; int var; double mid; long long ch1, ch2; };
static std::vector<Rec> REC; static int audit_on = 0;
enum { F_BI = 1u << 0, F_BM = 1u << 1, F_HX = 1u << 2, F_B2 = 1u << 3, F_PP = 1u << 4, F_CON0 = 1u << 8 };
static const unsigned F_ALLCRIT = F_BI | F_BM | F_HX | F_B2;

struct Stats {
  long long boxes = 0, verified = 0, empty = 0, gapskip = 0, failed = 0;
  int maxdepth = 0;
  double minlb[4] = {INF, INF, INF, INF};
  double elapsed = 0;
};

static Par P;
static int MAXDEPTH = 60;
static int contract_on = 1, mono_on = 1, gapc_on = 1, alg_on = 1;
static double MARGIN = 0;
static long long ca_n, ca_d, cb_n, cb_d, l0_n, l0_d, l1_n, l1_d, kn, kd, thn, thd, rhon, rhod, xln, xld, Wn, Wd, LWn, LWd;
static double t_start, t_limit;

static double now() { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

static void eval_box_AD(const Node& nd, const double* lo, const double* hi, S2Out<AD>& o) {
  AD X[NV];
  for (int i = 0; i < NV; i++) X[i] = advar(iv2(lo[i], hi[i]), i);
  s2eval<AD>(X, nd.sb, P, o);
}
static void eval_point(int sb, const double* pt, S2Out<I>& o) {
  I X[NV];
  for (int i = 0; i < NV; i++) X[i] = iv(pt[i]);
  s2eval<I>(X, sb, P, o);
}

static double mvf_rest_lo(const AD& f, const double* lo, const double* hi, const double* xs) {
  I acc = iv(0);
  for (int i = 0; i < NV; i++) {
    if (lo[i] == hi[i]) continue;
    I dx = iv2(dn_sub(lo[i], xs[i]), hi[i] - xs[i]);
    acc = acc + f.d[i] * dx;
  }
  return acc.lo;
}
static double mvf_rest_hi(const AD& f, const double* lo, const double* hi, const double* xs) {
  I acc = iv(0);
  for (int i = 0; i < NV; i++) {
    if (lo[i] == hi[i]) continue;
    I dx = iv2(dn_sub(lo[i], xs[i]), hi[i] - xs[i]);
    acc = acc + f.d[i] * dx;
  }
  return acc.hi;
}
static void baumann_lo(const AD& f, const double* lo, const double* hi, double* xs) {
  for (int i = 0; i < NV; i++) {
    double gl = f.d[i].lo, gh = f.d[i].hi;
    if (lo[i] == hi[i]) { xs[i] = lo[i]; continue; }
    if (gl >= 0) xs[i] = lo[i];
    else if (gh <= 0) xs[i] = hi[i];
    else if (gl > -INF && gh < INF) {
      double z = (gh * lo[i] - gl * hi[i]) / (gh - gl);
      if (!(z >= lo[i])) z = lo[i];
      if (!(z <= hi[i])) z = hi[i];
      xs[i] = z;
    } else { double z = 0.5 * lo[i] + 0.5 * hi[i]; if (z > hi[i]) z = hi[i]; xs[i] = z; }
  }
}

// ---- lower bound of 4 A_Theta over the gap points of a box: A_Theta is increasing in l, and a gap point has
// l >= Lg(c,x) = x^2/c^2 + phi(c) - 1, so 4A_Theta(c,l,x,mu) >= 4A_Theta(c, Lg(c,x), x, mu).
template <class T> static T ALg_fun(const T* X) {
  T Lg = sqr(X[2]) / sqr(X[0]) + phi_of(X[0]) - 1.0;
  return AL_of(X[0], Lg, X[2], X[3], P);
}
static double ALg_lower(const double* lo, const double* hi) {
  AD X[NV];
  for (int i = 0; i < NV; i++) X[i] = advar(iv2(lo[i], hi[i]), i);
  AD f = ALg_fun<AD>(X);
  double best = f.v.lo;
  double pt[NV];
  baumann_lo(f, lo, hi, pt);
  I Xp[NV];
  for (int i = 0; i < NV; i++) Xp[i] = iv(pt[i]);
  I fv = ALg_fun<I>(Xp);
  double mv = dn_add(fv.lo, mvf_rest_lo(f, lo, hi, pt));
  if (mv == mv && mv > best) best = mv;
  return best;
}

static bool use_full(int crit, const S2Out<AD>& o) { return (crit == 0 || crit == 3) && o.Dd.lo > 0; }
static AD crit_fun(int crit, const S2Out<AD>& o) {
  switch (crit) {
    case 0: return o.Dd.lo > 0 ? o.BIs + o.BIsing : o.BIs;
    case 1: return o.Bm;
    case 2: return o.hx;
    default: return o.Dd.lo > 0 ? o.B2s + o.B2sing : o.B2s;
  }
}
static I crit_val(int crit, const S2Out<I>& o, bool full) {
  switch (crit) {
    case 0: return full ? o.BIs + o.BIsing : o.BIs;
    case 1: return o.Bm;
    case 2: return o.hx;
    default: return full ? o.B2s + o.B2sing : o.B2s;
  }
}
// lower bound of the singular part when D may vanish on the box.  For B2 only gap points matter
// (the caller passes gapbox = 1 when the box has already been restricted to contain all gap points).
static double sing_lo(int crit, const S2Out<AD>& o, const double* lo, const double* hi, int gapbox) {
  if (o.Dd.lo > 0) return 0;
  if (crit == 0) {
    I c = iv2(lo[0], hi[0]), l = iv2(lo[1], hi[1]), x = iv2(lo[2], hi[2]), v = iv2(lo[3], hi[3]);
    I m = x + sqr(v);
    I num = sqr(c) * l * sqr(x) * (m * 6.0 + l * 3.0 + 4.0);
    if (num.lo > 0 && o.Dd.hi > 0) { double r = dn_div(num.lo, o.Dd.hi); return r > 0 ? r : 0; }
    return 0;
  }
  if (crit == 3) {
    double allo = o.AL.v.lo;
    if (allo < 0 && gapbox && alg_on) { double g = ALg_lower(lo, hi); if (g > allo) allo = g; }
    if (allo >= 0) {
      if (lo[1] > 0 && o.Dd.hi > 0) { double r = dn_div(dn_mul(lo[1], allo), dn_mul(12.0, o.Dd.hi)); return r > 0 ? r : 0; }
      return 0;
    }
    if (hi[1] == 0) return 0;
    return -INF;
  }
  return 0;
}

static double crit_lower(int crit, const Node& nd, const double* lo, const double* hi, const S2Out<AD>& o, int rounds, int gapbox) {
  double add = sing_lo(crit, o, lo, hi, gapbox);
  if (add == -INF) return -INF;
  AD f = crit_fun(crit, o);
  bool full = use_full(crit, o);
  double best = f.v.lo;
  double pt[NV];
  bool smooth_ok = !(crit == 1 && o.beta.lo < 0 && o.beta.hi > 0);
  double thr = (crit == 0 || crit == 3) ? MARGIN : 0;
  if (smooth_ok) {
    baumann_lo(f, lo, hi, pt);
    S2Out<I> op;
    eval_point(nd.sb, pt, op);
    I fv = crit_val(crit, op, full);
    double mv = dn_add(fv.lo, mvf_rest_lo(f, lo, hi, pt));
    if (mv == mv && mv > best) best = mv;
  }
  double total = dn_add(best, add);
  bool ok = (crit == 1) ? (total > 0) : (total >= thr);
  if (ok || rounds <= 0 || !mono_on || !smooth_ok) return total;
  double lo2[NV], hi2[NV];
  int nfix = 0;
  for (int i = 0; i < NV; i++) {
    lo2[i] = lo[i]; hi2[i] = hi[i];
    if (lo[i] == hi[i]) continue;
    if (f.d[i].lo >= 0) { hi2[i] = lo[i]; nfix++; }
    else if (f.d[i].hi <= 0) { lo2[i] = hi[i]; nfix++; }
  }
  if (!nfix) return total;
  S2Out<AD> o2;
  eval_box_AD(nd, lo2, hi2, o2);
  AD f2 = full ? crit_fun(crit, o2) : (crit == 0 ? o2.BIs : (crit == 3 ? o2.B2s : crit_fun(crit, o2)));
  if (full && !(o2.Dd.lo > 0)) return total;
  double best2 = f2.v.lo;
  baumann_lo(f2, lo2, hi2, pt);
  S2Out<I> op2;
  eval_point(nd.sb, pt, op2);
  I fv2 = crit_val(crit, op2, full);
  double mv2 = dn_add(fv2.lo, mvf_rest_lo(f2, lo2, hi2, pt));
  if (mv2 == mv2 && mv2 > best2) best2 = mv2;
  if (rounds >= 2) {
    double total2 = dn_add(best2, add);
    bool ok2 = (crit == 1) ? (total2 > 0) : (total2 >= thr);
    if (!ok2) {
      int nfix2 = 0;
      double lo3[NV], hi3[NV];
      for (int i = 0; i < NV; i++) {
        lo3[i] = lo2[i]; hi3[i] = hi2[i];
        if (lo2[i] == hi2[i]) continue;
        if (f2.d[i].lo >= 0) { hi3[i] = lo2[i]; nfix2++; }
        else if (f2.d[i].hi <= 0) { lo3[i] = hi2[i]; nfix2++; }
      }
      if (nfix2) {
        S2Out<AD> o3;
        eval_box_AD(nd, lo3, hi3, o3);
        AD f3 = full ? crit_fun(crit, o3) : (crit == 0 ? o3.BIs : (crit == 3 ? o3.B2s : crit_fun(crit, o3)));
        if (!(full && !(o3.Dd.lo > 0))) {
          double best3 = f3.v.lo;
          baumann_lo(f3, lo3, hi3, pt);
          S2Out<I> op3;
          eval_point(nd.sb, pt, op3);
          I fv3 = crit_val(crit, op3, full);
          double mv3 = dn_add(fv3.lo, mvf_rest_lo(f3, lo3, hi3, pt));
          if (mv3 == mv3 && mv3 > best3) best3 = mv3;
          if (best3 > best2) best2 = best3;
        }
      }
    }
  }
  if (best2 > best) best = best2;
  return dn_add(best, add);
}

// ---- box contraction by constraints of the constraint set; returns false if the box is empty.
static bool contract(double* lo, double* hi) {
  if (!contract_on) return true;
  // (Y2) x^2 <= c^2 (1+l):  x <= c_hi sqrt(1 + l_hi)
  I xb = iv(hi[0]) * isqrt(iv(hi[1]) + 1.0);
  if (xb.hi < hi[2]) hi[2] = xb.hi;
  if (lo[2] > hi[2]) return false;
  // eta <= 1/(k-1)
  I hb = isqrt(iv(1) / (P.k - 1.0));
  if (hb.hi < hi[4]) hi[4] = hb.hi;
  // window: a3 = 1 + l + 3x + 3mu <= Lam(x) - 4x^2/(Lam(x)-1), Lam(x) = min(LW, sqrt((1+4x^2)LW)) (or LW under NOW2).
  // Lam increasing in x; Lam - 4x^2/(Lam-1) increasing in Lam (Lam>1) and decreasing in x: bound by Lam(x_hi), x_lo.
  {
    double Lam = P.LW.hi;
    if (!P.now2) { I L2 = isqrt((sqr(iv(hi[2])) * 4.0 + 1.0) * P.LW); if (L2.hi < Lam) Lam = L2.hi; }
    I T = iv(Lam) - sqr(iv(lo[2])) * 4.0 / (iv(Lam) - 1.0);
    double Th = T.hi;
    double mulo = sqr(iv(lo[3])).lo;
    // mu <= (T - 1 - l_lo - 3 x_lo)/3
    I mub = (iv(Th) - 1.0 - iv(lo[1]) - iv(lo[2]) * 3.0) / 3.0;
    if (mub.hi < 0) return false;
    I vb = isqrt(iv2(0, mub.hi));
    if (vb.hi < hi[3]) hi[3] = vb.hi;
    if (lo[3] > hi[3]) return false;
    // l <= T - 1 - 3 x_lo - 3 mu_lo
    I lb = iv(Th) - 1.0 - iv(lo[2]) * 3.0 - iv(mulo) * 3.0;
    if (lb.hi < hi[1]) hi[1] = lb.hi;
    if (lo[1] > hi[1]) return false;
    // x <= (T - 1 - l_lo - 3 mu_lo)/3
    I xb2 = (iv(Th) - 1.0 - iv(lo[1]) - iv(mulo) * 3.0) / 3.0;
    if (xb2.hi < hi[2]) hi[2] = xb2.hi;
    if (lo[2] > hi[2]) return false;
  }
  // (Y3) a + 3m >= 4x^2/c  ->  mu >= (4x^2/c - 3x - 1 - l)/3 ; increasing in x for x >= 3c/8, decreasing in c, l
  if (lo[2] >= 0.375 * hi[0] + 1e-12) {
    I rhs = (sqr(iv(lo[2])) * 4.0 / iv(hi[0]) - iv(lo[2]) * 3.0 - 1.0 - iv(hi[1])) / 3.0;
    if (rhs.lo > 0) {
      double vl = isqrt(iv(rhs.lo)).lo;
      if (vl > lo[3]) lo[3] = vl;
      if (lo[3] > hi[3]) return false;
    }
  }
  return true;
}
// ---- restriction to points that satisfy the memory gap c^2(1+l) - x^2 >= Gamma(c) = c^2 phi(c).
// c^2 (1 + l - phi(c)) is increasing in c and l, so x <= c_hi sqrt(1 + l_hi - phi(c_hi));
// x^2/c^2 + phi(c) is decreasing in c and increasing in x, so l >= x_lo^2/c_hi^2 + phi(c_hi) - 1.
// returns false if no gap point is in the box.
static bool gapcontract(double* lo, double* hi) {
  I ph = phi_of(iv(hi[0]));
  I xb = iv(hi[0]) * isqrt(iv2(0, (iv(hi[1]) + 1.0 - iv(ph.lo)).hi));
  if ((iv(hi[1]) + 1.0 - iv(ph.lo)).hi < 0) return false;
  if (xb.hi < hi[2]) hi[2] = xb.hi;
  if (lo[2] > hi[2]) return false;
  I lb = sqr(iv(lo[2])) / sqr(iv(hi[0])) + iv(ph.lo) - 1.0;
  if (lb.lo > lo[1]) lo[1] = lb.lo;
  if (lo[1] > hi[1]) return false;
  return true;
}

static Stats ST;
static double W0[NV] = {1, 1, 1, 1, 1, 1, 1};
static std::vector<Node> stack;
static int nopp = 0, nogap = 0, now2 = 0, cont_on = 0;

static void print_point(const char* tag, int sb, const double* pt) {
  double sp = pt[5], rp = pt[6];
  double th = (1 - sp * sp) / (1 + sp * sp);
  double sg = sb * sqrt(2.0 / 3.0) * (1 - rp * rp) / (1 + rp * rp);
  printf("%s c=%.17g l=%.17g x=%.17g mu=%.17g eta=%.17g theta=%.17g sigma=%.17g (sp=%.17g rp=%.17g sb=%d)\n", tag, pt[0], pt[1],
         pt[2], pt[3] * pt[3], pt[4] * pt[4], th, sg, sp, rp, sb);
}

static bool point_feasible(const S2Out<I>& oC) {
  bool feas = oC.Dd.lo > 0;
  for (int c = 0; c < NCON && feas; c++) {
    if (c == C_GAP) continue;
    if (oC.con[c].lo < 0) feas = false;
  }
  if (feas && !nopp) {
    for (int g = 0; g < PP_NGROUP && feas; g++) {
      double ml = -INF;
      for (int tt = PP_GSTART[g]; tt < PP_GSTART[g + 1]; tt++) ml = mx2(ml, oC.pp[tt].lo);
      if (!(ml >= 0)) feas = false;
    }
  }
  return feas;
}
static bool genuine_at(int sb, const double* xc, const S2Out<I>& oC, unsigned fl, double l_hi) {
  static const unsigned CB[4] = {F_BI, F_BM, F_HX, F_B2};
  if (!(xc[1] <= l_hi)) return false;
  if (!point_feasible(oC)) return false;
  for (int k = 0; k < 4; k++) {
    if (!(fl & CB[k])) continue;
    if (k == 3 && !nogap && oC.con[C_GAP].lo < 0) continue;
    I fv = crit_val(k, oC, true);
    bool bad = (k == 1) ? (fv.hi <= 0) : (fv.hi < 0);
    if (bad) {
      static const char* nm[4] = {"BI", "Bm", "hx", "B2"};
      char tag[96];
      snprintf(tag, sizeof tag, "GENUINE violation of %s (value in [%.6g,%.6g]) at", nm[k], fv.lo, fv.hi);
      print_point(tag, sb, xc);
      return true;
    }
  }
  return false;
}

static int process(Node& nd, Node& ch1, Node& ch2) {
  double lo[NV], hi[NV];
  for (int i = 0; i < NV; i++) { lo[i] = nd.lo[i]; hi[i] = nd.hi[i]; }
  ST.boxes++;
  if (nd.depth > ST.maxdepth) ST.maxdepth = nd.depth;
  if (!contract(lo, hi)) { ST.empty++; if (audit_on) REC[nd.id].status |= 1u; return 1; }
  S2Out<AD> oA;
  eval_box_AD(nd, lo, hi, oA);
  unsigned fl = nd.flags;
  for (int c = 0; c < NCON; c++) {
    if (c == C_GAP) continue;
    if (!(fl & (F_CON0 << c))) continue;
    if (oA.con[c].v.hi < 0) { ST.empty++; if (audit_on) REC[nd.id].status |= 1u; return 1; }
    if (oA.con[c].v.lo >= 0) fl &= ~(F_CON0 << c);
  }
  if ((fl & F_PP) && !nopp) {
    bool allsat = true;
    for (int g = 0; g < PP_NGROUP; g++) {
      double mh = -INF, ml = -INF;
      for (int tt = PP_GSTART[g]; tt < PP_GSTART[g + 1]; tt++) { mh = mx2(mh, oA.pp[tt].v.hi); ml = mx2(ml, oA.pp[tt].v.lo); }
      if (mh < 0) { ST.empty++; if (audit_on) REC[nd.id].status |= 1u; return 1; }
      if (!(ml >= 0)) allsat = false;
    }
    if (allsat) fl &= ~F_PP;
  }
  double xc[NV];
  for (int i = 0; i < NV; i++) { double z = 0.5 * lo[i] + 0.5 * hi[i]; if (z > hi[i]) z = hi[i]; if (z < lo[i]) z = lo[i]; xc[i] = z; }
  S2Out<I> oC;
  eval_point(nd.sb, xc, oC);
  for (int c = 0; c < NCON; c++) {
    if (c == C_GAP) continue;
    if (!(fl & (F_CON0 << c))) continue;
    double ub = oC.con[c].hi + mvf_rest_hi(oA.con[c], lo, hi, xc);
    if (ub < 0) { ST.empty++; if (audit_on) REC[nd.id].status |= 1u; return 1; }
  }
  if ((fl & F_PP) && !nopp) {
    for (int g = 0; g < PP_NGROUP; g++) {
      double mh = -INF;
      for (int tt = PP_GSTART[g]; tt < PP_GSTART[g + 1]; tt++) {
        double ub = mn2(oA.pp[tt].v.hi, oC.pp[tt].hi + mvf_rest_hi(oA.pp[tt], lo, hi, xc));
        mh = mx2(mh, ub);
      }
      if (mh < 0) { ST.empty++; if (audit_on) REC[nd.id].status |= 1u; return 1; }
    }
  }
  // ---- gap (only for B2): skip B2 if the box has no gap point; otherwise restrict the B2 box to the gap points
  double glo[NV], ghi[NV];
  int gapbox = 0;
  for (int i = 0; i < NV; i++) { glo[i] = lo[i]; ghi[i] = hi[i]; }
  if ((fl & F_B2) && !nogap) {
    double ub = mn2(oA.con[C_GAP].v.hi, oC.con[C_GAP].hi + mvf_rest_hi(oA.con[C_GAP], lo, hi, xc));
    if (ub < 0) { fl &= ~F_B2; ST.gapskip++; if (audit_on) REC[nd.id].status |= 64u; }
    else if (gapc_on) {
      if (!gapcontract(glo, ghi)) { fl &= ~F_B2; ST.gapskip++; if (audit_on) REC[nd.id].status |= 64u; }
    }
    gapbox = 1;
  }
  bool gchanged = false;
  for (int i = 0; i < NV; i++) if (glo[i] != lo[i] || ghi[i] != hi[i]) gchanged = true;
  static const unsigned CB[4] = {F_BI, F_BM, F_HX, F_B2};
  int worst = -1;
  double worstv = INF;
  for (int k = 0; k < 4; k++) {
    if (!(fl & CB[k])) continue;
    double lb;
    if (k == 3 && gchanged) {
      S2Out<AD> oB;
      eval_box_AD(nd, glo, ghi, oB);
      lb = crit_lower(k, nd, glo, ghi, oB, 2, gapbox);
    } else lb = crit_lower(k, nd, lo, hi, oA, 2, (k == 3) ? gapbox : 0);
    double thr = (k == 0 || k == 3) ? MARGIN : 0;
    bool ok = (k == 1) ? (lb > 0) : (lb >= thr);
    if (ok) {
      fl &= ~CB[k];
      if (lb < ST.minlb[k]) ST.minlb[k] = lb;
      if (audit_on) { REC[nd.id].status |= 2u << k; REC[nd.id].lb[k] = lb; }
    } else {
      static const int pr[4] = {1, 3, 2, 0};
      if (worst < 0 || pr[k] > pr[worst]) { worst = k; worstv = lb; }
    }
  }
  if (!(fl & F_ALLCRIT)) { ST.verified++; return 1; }
  if (genuine_at(nd.sb, xc, oC, fl, hi[1])) { ST.failed++; return -1; }
  if (nd.depth >= MAXDEPTH) {
    static const char* nm[4] = {"BI", "Bm", "hx", "B2"};
    {
      srand48(12345 + nd.depth);
      double pt[NV];
      for (int tr = 0; tr < 20000; tr++) {
        for (int i = 0; i < NV; i++) {
          double rr = drand48();
          double z = rr < 0.15 ? lo[i] : (rr < 0.3 ? hi[i] : lo[i] + drand48() * (hi[i] - lo[i]));
          pt[i] = z;
        }
        S2Out<I> oq;
        eval_point(nd.sb, pt, oq);
        if (genuine_at(nd.sb, pt, oq, fl, hi[1])) { ST.failed++; return -1; }
      }
    }
    ST.failed++;
    if (ST.failed <= 5) {
      printf("FAIL at max depth (no feasible violating point found by sampling): criterion %s lower bound %.6g; box:", nm[worst], worstv);
      for (int i = 0; i < NV; i++) printf(" [%.17g,%.17g]", lo[i], hi[i]);
      printf(" sb=%d\n", nd.sb);
    }
    if (cont_on) return 1;
    return -1;
  }
  AD f = crit_fun(worst, oA);
  int best = -1;
  double bs = -1;
  bool nonfinite = false;
  for (int i = 0; i < NV; i++) {
    double w = hi[i] - lo[i];
    if (w <= 0) continue;
    double g = mx2(fabs(f.d[i].lo), fabs(f.d[i].hi));
    double sc = g * w;
    if (!(sc < INF)) { nonfinite = true; break; }
    if (sc > bs) { bs = sc; best = i; }
  }
  if (nonfinite || best < 0 || bs == 0) {
    bs = -1;
    for (int i = 0; i < NV; i++) { double w = (hi[i] - lo[i]) / W0[i]; if (w > bs) { bs = w; best = i; } }
  }
  double mid_ = 0.5 * lo[best] + 0.5 * hi[best];
  ch1 = nd; ch2 = nd;
  for (int i = 0; i < NV; i++) { ch1.lo[i] = ch2.lo[i] = lo[i]; ch1.hi[i] = ch2.hi[i] = hi[i]; }
  ch1.hi[best] = mid_; ch2.lo[best] = mid_;
  ch1.flags = ch2.flags = fl;
  ch1.depth = ch2.depth = nd.depth + 1;
  if (audit_on) {
    Rec r0 = {0, {INF, INF, INF, INF}, -1, 0, -1, -1};
    ch1.id = (long long)REC.size(); REC.push_back(r0);
    ch2.id = (long long)REC.size(); REC.push_back(r0);
    REC[nd.id].var = best; REC[nd.id].mid = mid_; REC[nd.id].ch1 = ch1.id; REC[nd.id].ch2 = ch2.id;
  }
  return 0;
}

static void write_ckpt(const char* fn) {
  FILE* f = fopen(fn, "w");
  fprintf(f, "%lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %d %d %d %d %d %d %d %d %a\n",
          ca_n, ca_d, cb_n, cb_d, kn, kd, thn, thd, rhon, rhod, xln, xld, Wn, Wd, LWn, LWd, l0_n, l0_d, l1_n, l1_d, MAXDEPTH, nopp, nogap,
          now2, contract_on, mono_on, gapc_on, alg_on, MARGIN);
  fprintf(f, "%lld %lld %lld %lld %lld %d %.17g %a %a %a %a\n", ST.boxes, ST.verified, ST.empty, ST.gapskip, ST.failed, ST.maxdepth,
          ST.elapsed, ST.minlb[0], ST.minlb[1], ST.minlb[2], ST.minlb[3]);
  fprintf(f, "%zu\n", stack.size());
  for (auto& n : stack) {
    for (int i = 0; i < NV; i++) fprintf(f, "%a %a ", n.lo[i], n.hi[i]);
    fprintf(f, "%d %u %d\n", n.sb, n.flags, n.depth);
  }
  fclose(f);
}
static bool read_ckpt(const char* fn) {
  FILE* f = fopen(fn, "r");
  if (!f) return false;
  if (fscanf(f, "%lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %d %d %d %d %d %d %d %d %la",
             &ca_n, &ca_d, &cb_n, &cb_d, &kn, &kd, &thn, &thd, &rhon, &rhod, &xln, &xld, &Wn, &Wd, &LWn, &LWd, &l0_n, &l0_d, &l1_n, &l1_d,
             &MAXDEPTH, &nopp, &nogap, &now2, &contract_on, &mono_on, &gapc_on, &alg_on, &MARGIN) != 29) return false;
  if (fscanf(f, "%lld %lld %lld %lld %lld %d %lg %la %la %la %la", &ST.boxes, &ST.verified, &ST.empty, &ST.gapskip, &ST.failed,
             &ST.maxdepth, &ST.elapsed, &ST.minlb[0], &ST.minlb[1], &ST.minlb[2], &ST.minlb[3]) != 11) return false;
  size_t n;
  if (fscanf(f, "%zu", &n) != 1) return false;
  stack.resize(n);
  for (size_t j = 0; j < n; j++) {
    Node& nd = stack[j];
    for (int i = 0; i < NV; i++) if (fscanf(f, "%la %la", &nd.lo[i], &nd.hi[i]) != 2) return false;
    if (fscanf(f, "%d %u %d", &nd.sb, &nd.flags, &nd.depth) != 3) return false;
  }
  fclose(f);
  return true;
}

static void setup_params() {
  P.k = rat(kn, kd); P.TH = rat(thn, thd); P.rho = rat(rhon, rhod); P.xlo = rat(xln, xld); P.W = rat(Wn, Wd); P.LW = rat(LWn, LWd);
  if (P.k.lo != P.k.hi || P.TH.lo != P.TH.hi || P.rho.lo != P.rho.hi || P.xlo.lo != P.xlo.hi || P.W.lo != P.W.hi || P.LW.lo != P.LW.hi) {
    printf("ERROR: parameters must be dyadic rationals\n");
    exit(2);
  }
  if (!(P.LW.lo > 5)) { printf("ERROR: need LW > 5\n"); exit(2); }
  P.nopp = nopp; P.nogap = nogap; P.now2 = now2;
}

static void header() {
  printf("c in [%lld/%lld, %lld/%lld]  l in [%lld/%lld, %lld/%lld]  k=%lld/%lld TH=%lld/%lld g=%lld/%lld xlo=%lld/%lld W=%lld/%lld LW=%lld/%lld\n",
         ca_n, ca_d, cb_n, cb_d, l0_n, l0_d, l1_n, l1_d, kn, kd, thn, thd, rhon, rhod, xln, xld, Wn, Wd, LWn, LWd);
  printf("options: maxdepth=%d nopp=%d nogap=%d now2=%d contract=%d mono=%d gapc=%d alg=%d margin=%g\n", MAXDEPTH, nopp, nogap, now2,
         contract_on, mono_on, gapc_on, alg_on, MARGIN);
}

static void init_stack() {
  I ca = rat(ca_n, ca_d), cb = rat(cb_n, cb_d), l0 = rat(l0_n, l0_d), l1 = rat(l1_n, l1_d);
  I W4 = P.W / 4.0;
  if (l0.lo < 0 || l1.hi > W4.hi) { printf("ERROR: l slice outside [0,W/4]\n"); exit(2); }
  // (Y2): x <= c_b sqrt(1 + W/4) ; (W1): 1 + l + 3x + 3mu <= lambda_+ <= LW  =>  mu <= (LW - 1 - 3 x_lo)/3
  I xmax = cb * isqrt(W4 + 1.0);
  I mumax = (P.LW - 1.0 - P.xlo * 3.0) / 3.0;
  I vmax = isqrt(iv2(0, mumax.hi));
  I hmax = isqrt(iv(1) / (P.k - 1.0));
  for (int sb = -1; sb <= 1; sb += 2) {
    Node n;
    n.lo[0] = ca.lo; n.hi[0] = cb.hi;
    n.lo[1] = l0.lo; n.hi[1] = l1.hi;
    n.lo[2] = P.xlo.lo; n.hi[2] = xmax.hi;
    n.lo[3] = 0; n.hi[3] = vmax.hi;
    n.lo[4] = 0; n.hi[4] = hmax.hi;
    n.lo[5] = 0; n.hi[5] = 1;
    n.lo[6] = 0; n.hi[6] = 1;
    n.sb = sb;
    for (int i = 0; i < NV; i++) W0[i] = n.hi[i] - n.lo[i];
    n.flags = F_ALLCRIT | F_PP;
    for (int c = 0; c < NCON; c++) n.flags |= (F_CON0 << c);
    n.depth = 0;
    n.id = -1;
    if (audit_on) { Rec r0 = {0, {INF, INF, INF, INF}, -1, 0, -1, -1}; n.id = (long long)REC.size(); REC.push_back(r0); }
    stack.push_back(n);
  }
  printf("initial box: c[%.10g,%.10g] l[%.10g,%.10g] x[%.10g,%.10g] v[0,%.10g] h[0,%.10g] sp[0,1] rp[0,1] x2 branches\n", ca.lo, cb.hi,
         l0.lo, l1.hi, P.xlo.lo, xmax.hi, vmax.hi, hmax.hi);
}

static int run(const char* ckpt) {
  t_start = now();
  double el0 = ST.elapsed;
  Node c1, c2;
  long long it = 0;
  while (!stack.empty()) {
    Node nd = stack.back();
    stack.pop_back();
    int r = process(nd, c1, c2);
    if (r < 0) {
      ST.elapsed = el0 + now() - t_start;
      printf("RESULT FAIL  boxes %lld verified %lld empty %lld gapskip %lld maxdepth %d  %.1fs\n", ST.boxes, ST.verified, ST.empty,
             ST.gapskip, ST.maxdepth, ST.elapsed);
      return 1;
    }
    if (r == 0) { stack.push_back(c2); stack.push_back(c1); }
    if ((++it & 1023) == 0) {
      if (now() - t_start > t_limit) {
        ST.elapsed = el0 + now() - t_start;
        write_ckpt(ckpt);
        printf("RESULT CHECKPOINT  boxes %lld verified %lld empty %lld gapskip %lld maxdepth %d stack %zu  %.1fs\n", ST.boxes, ST.verified,
               ST.empty, ST.gapskip, ST.maxdepth, stack.size(), ST.elapsed);
        return 2;
      }
    }
  }
  ST.elapsed = el0 + now() - t_start;
  write_ckpt(ckpt);
  if (ST.failed) {
    printf("RESULT FAIL (%lld unresolved boxes at max depth, no genuine violation found)  boxes %lld  %.1fs\n", ST.failed, ST.boxes, ST.elapsed);
    return 1;
  }
  printf("RESULT PASS  boxes %lld verified %lld empty %lld gapskip %lld maxdepth %d  %.1fs  minlb BI %.4g Bm %.4g hx %.4g B2 %.4g\n", ST.boxes,
         ST.verified, ST.empty, ST.gapskip, ST.maxdepth, ST.elapsed, ST.minlb[0], ST.minlb[1], ST.minlb[2], ST.minlb[3]);
  return 0;
}

static void parse_opts(int argc, char** argv, int from) {
  for (int i = from; i < argc; i++) {
    if (!strcmp(argv[i], "NOPP")) nopp = 1;
    else if (!strcmp(argv[i], "NOGAP")) nogap = 1;
    else if (!strcmp(argv[i], "NOW2")) now2 = 1;
    else if (!strcmp(argv[i], "NOCONTRACT")) contract_on = 0;
    else if (!strcmp(argv[i], "NOMONO")) mono_on = 0;
    else if (!strcmp(argv[i], "NOGAPC")) gapc_on = 0;
    else if (!strcmp(argv[i], "NOALG")) alg_on = 0;
    else if (!strcmp(argv[i], "CONT")) cont_on = 1;
    else if (!strncmp(argv[i], "MARGIN=", 7)) MARGIN = atof(argv[i] + 7);
    else { printf("unknown option %s\n", argv[i]); exit(2); }
  }
}

int main(int argc, char** argv) {
  fesetround(FE_UPWARD);
  K.init();
  setvbuf(stdout, NULL, _IOLBF, 0);
  if (argc < 2) { printf("usage\n"); return 2; }
  if (!strcmp(argv[1], "RUN")) {
    if (argc < 25) { printf("usage RUN\n"); return 2; }
    long long* tgt[20] = {&ca_n, &ca_d, &cb_n, &cb_d, &kn, &kd, &thn, &thd, &rhon, &rhod, &xln, &xld, &Wn, &Wd, &LWn, &LWd, &l0_n, &l0_d, &l1_n, &l1_d};
    for (int i = 0; i < 20; i++) *tgt[i] = atoll(argv[2 + i]);
    MAXDEPTH = atoi(argv[22]);
    t_limit = atof(argv[23]);
    const char* ck = argv[24];
    parse_opts(argc, argv, 25);
    setup_params();
    header();
    init_stack();
    return run(ck);
  }
  if (!strcmp(argv[1], "RESUME")) {
    const char* ck = argv[2];
    t_limit = atof(argv[3]);
    if (!read_ckpt(ck)) { printf("cannot read checkpoint\n"); return 2; }
    setup_params();
    header();
    { std::vector<Node> saved = stack; stack.clear(); init_stack(); stack = saved; }
    printf("resumed: stack %zu, boxes so far %lld, elapsed so far %.1fs\n", stack.size(), ST.boxes, ST.elapsed);
    return run(ck);
  }
  if (!strcmp(argv[1], "CTEST") || !strcmp(argv[1], "TEST")) {
    bool ctest = !strcmp(argv[1], "CTEST");
    long long* tgt[12] = {&kn, &kd, &thn, &thd, &rhon, &rhod, &xln, &xld, &Wn, &Wd, &LWn, &LWd};
    for (int i = 0; i < 12; i++) *tgt[i] = atoll(argv[2 + i]);
    ca_n = atoll(argv[14]); ca_d = atoll(argv[15]); cb_n = atoll(argv[16]); cb_d = atoll(argv[17]);
    int nbox = atoi(argv[18]);
    int npt = ctest ? 1 : atoi(argv[19]);
    srand48(atol(argv[ctest ? 19 : 20]));
    parse_opts(argc, argv, ctest ? 20 : 21);
    setup_params();
    l0_n = 0; l0_d = 1; l1_n = Wn; l1_d = 4 * Wd;
    init_stack();
    Node root = stack[0];
    long long nfeas = 0, bad_contract = 0, bad_con = 0, bad_pp = 0, ncheck = 0, ngap = 0, bad_gapc = 0, bad_alg = 0, nalg = 0;
    for (int b = 0; b < nbox; b++) {
      Node nd = root;
      nd.sb = drand48() < 0.5 ? -1 : 1;
      double lo[NV], hi[NV], p[NV];
      for (int i = 0; i < NV; i++) {
        double w0 = root.hi[i] - root.lo[i];
        double w = w0 * pow(2.0, -drand48() * (ctest ? 10 : 12));
        if (!ctest && drand48() < 0.15) w = 0;
        double a = root.lo[i] + drand48() * (w0 - w);
        if (!ctest && drand48() < 0.2) a = root.lo[i];
        lo[i] = a; hi[i] = a + w; if (hi[i] > root.hi[i]) hi[i] = root.hi[i];
        p[i] = lo[i] + drand48() * (hi[i] - lo[i]);
      }
      if (!ctest) {
        // print the box lower bounds (as the certificate computes them, with gap restriction for B2) and sample points
        S2Out<AD> oA;
        eval_box_AD(nd, lo, hi, oA);
        double lb[4];
        for (int k = 0; k < 3; k++) lb[k] = crit_lower(k, nd, lo, hi, oA, 2, 0);
        double glo[NV], ghi[NV];
        for (int i = 0; i < NV; i++) { glo[i] = lo[i]; ghi[i] = hi[i]; }
        if (gapcontract(glo, ghi)) {
          S2Out<AD> oB;
          eval_box_AD(nd, glo, ghi, oB);
          lb[3] = crit_lower(3, nd, glo, ghi, oB, 2, 1);
        } else lb[3] = INF;
        printf("BOX %d %.17g %.17g %.17g %.17g\n", nd.sb, lb[0], lb[1], lb[2], lb[3]);
        for (int j = 0; j < npt; j++) {
          double pt[NV];
          for (int i = 0; i < NV; i++) {
            double z = lo[i] + drand48() * (hi[i] - lo[i]);
            double rr = drand48();
            if (rr < 0.1) z = lo[i]; else if (rr < 0.2) z = hi[i];
            pt[i] = z;
          }
          double sp = pt[5], rp = pt[6];
          double th = (1 - sp * sp) / (1 + sp * sp);
          double sg = nd.sb * sqrt(2.0 / 3.0) * (1 - rp * rp) / (1 + rp * rp);
          printf("PT %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", pt[0], pt[1], pt[2], pt[3] * pt[3], pt[4] * pt[4], th, sg);
        }
        continue;
      }
      S2Out<I> op;
      eval_point(nd.sb, p, op);
      S2Out<AD> oA;
      eval_box_AD(nd, lo, hi, oA);
      double xc[NV];
      for (int i = 0; i < NV; i++) xc[i] = 0.5 * lo[i] + 0.5 * hi[i];
      S2Out<I> oC;
      eval_point(nd.sb, xc, oC);
      for (int c = 0; c < NCON; c++) {
        double ub = mn2(oA.con[c].v.hi, oC.con[c].hi + mvf_rest_hi(oA.con[c], lo, hi, xc));
        ncheck++;
        if (ub < op.con[c].lo) { bad_con++; printf("BAD constraint %d ub %g point %g\n", c, ub, op.con[c].lo); }
        double lb = oA.con[c].v.lo;
        if (lb > op.con[c].hi) { bad_con++; printf("BAD constraint lb %d lb %g point %g\n", c, lb, op.con[c].hi); }
      }
      for (int g = 0; g < PP_NGROUP; g++) {
        double mh = -INF, mp_ = -INF;
        for (int tt = PP_GSTART[g]; tt < PP_GSTART[g + 1]; tt++) {
          double ub = mn2(oA.pp[tt].v.hi, oC.pp[tt].hi + mvf_rest_hi(oA.pp[tt], lo, hi, xc));
          mh = mx2(mh, ub); mp_ = mx2(mp_, op.pp[tt].lo);
        }
        if (mh < mp_) { bad_pp++; printf("BAD pp group %d\n", g); }
      }
      bool feas = op.con[C_R2].lo >= 0 && op.con[C_R3].lo >= 0 && op.con[C_W1].lo >= 0 && op.con[C_W2].lo >= 0 && op.con[C_ETA].lo >= 0;
      if (feas) {
        nfeas++;
        double lo2[NV], hi2[NV];
        for (int i = 0; i < NV; i++) { lo2[i] = lo[i]; hi2[i] = hi[i]; }
        bool ne = contract(lo2, hi2);
        bool inside = ne;
        for (int i = 0; i < NV && inside; i++) if (p[i] < lo2[i] || p[i] > hi2[i]) inside = false;
        if (!inside) { bad_contract++; printf("BAD contraction\n"); }
      }
      if (op.con[C_GAP].lo >= 0) {
        ngap++;
        double lo2[NV], hi2[NV];
        for (int i = 0; i < NV; i++) { lo2[i] = lo[i]; hi2[i] = hi[i]; }
        bool ne = gapcontract(lo2, hi2);
        bool inside = ne;
        for (int i = 0; i < NV && inside; i++) if (p[i] < lo2[i] || p[i] > hi2[i]) inside = false;
        if (!inside) { bad_gapc++; printf("BAD gap contraction\n"); }
        // A_Theta gap bound must not exceed the point value
        if (ne) {
          nalg++;
          double g = ALg_lower(lo2, hi2);
          if (g > op.AL.hi) { bad_alg++; printf("BAD ALg %g > %g\n", g, op.AL.hi); }
        }
      }
    }
    if (ctest)
      printf("CTEST boxes %d feasible-points %lld bad_contract %lld constraint checks %lld bad_con %lld bad_pp %lld gap-points %lld bad_gapc %lld alg-checks %lld bad_alg %lld\n",
             nbox, nfeas, bad_contract, ncheck, bad_con, bad_pp, ngap, bad_gapc, nalg, bad_alg);
    return 0;
  }

  if (!strcmp(argv[1], "AUDIT")) {
    // AUDIT ca_n ca_d cb_n cb_d k_n k_d TH_n TH_d g_n g_d xlo_n xlo_d W_n W_d LW_n LW_d nsample seed [opts]
    // runs the certificate on the whole l range with the tree recorded, then samples points of the constraint
    // set and checks every recorded decision on the path of each point.
    long long* tgt[18] = {&ca_n, &ca_d, &cb_n, &cb_d, &kn, &kd, &thn, &thd, &rhon, &rhod, &xln, &xld, &Wn, &Wd, &LWn, &LWd};
    for (int i = 0; i < 16; i++) *tgt[i] = atoll(argv[2 + i]);
    long long nsample = atoll(argv[18]);
    srand48(atol(argv[19]));
    parse_opts(argc, argv, 20);
    l0_n = 0; l0_d = 1; l1_n = Wn; l1_d = 4 * Wd;
    audit_on = 1; t_limit = 1e9;
    setup_params(); header(); init_stack();
    Node rootm = stack[0], rootp = stack[1];
    int rr = run("/dev/null");
    printf("audit: certificate result %d, %zu records\n", rr, REC.size());
    long long nfeas = 0, ngapp = 0, bad_empty = 0, bad_lb = 0, bad_gapskip = 0, bad_incomplete = 0, nchk[4] = {0, 0, 0, 0};
    double minslack[4] = {INF, INF, INF, INF};
    for (long long s = 0; s < nsample; s++) {
      int sb = drand48() < 0.5 ? -1 : 1;
      const Node& R = sb < 0 ? rootm : rootp;
      double pt[NV];
      for (int i = 0; i < NV; i++) {
        double u = drand48(), z;
        if (u < 0.08) z = R.lo[i]; else if (u < 0.12) z = R.hi[i];
        else if (u < 0.2) z = R.lo[i] + (R.hi[i] - R.lo[i]) * 1e-3 * drand48();
        else z = R.lo[i] + drand48() * (R.hi[i] - R.lo[i]);
        pt[i] = z;
      }
      // l must not exceed W/4 (box bound)
      S2Out<I> op;
      eval_point(sb, pt, op);
      if (!point_feasible(op)) continue;
      nfeas++;
      bool gap = op.con[C_GAP].lo >= 0;
      if (gap) ngapp++;
      unsigned covered = 0;
      long long id = sb < 0 ? 0 : 1;
      while (id >= 0) {
        const Rec& r = REC[id];
        if (r.status & 1u) { bad_empty++; if (bad_empty <= 5) print_point("AUDIT feasible point in an empty box:", sb, pt); break; }
        if ((r.status & 64u) && gap && !nogap) { bad_gapskip++; if (bad_gapskip <= 5) print_point("AUDIT gap point in a gap-skipped box:", sb, pt); }
        for (int k = 0; k < 4; k++) {
          if (!(r.status & (2u << k))) continue;
          covered |= 1u << k;
          if (k == 3 && !gap && !nogap) continue;
          I fv = crit_val(k, op, true);
          nchk[k]++;
          double sl = fv.hi - r.lb[k];
          if (sl < minslack[k]) minslack[k] = sl;
          if (fv.hi < r.lb[k]) { bad_lb++; if (bad_lb <= 5) { printf("AUDIT crit %d value %.17g < lb %.17g at", k, fv.hi, r.lb[k]); print_point("", sb, pt); } }
        }
        if (r.var < 0) break;
        id = (pt[r.var] <= r.mid) ? r.ch1 : r.ch2;
        // a point exactly at the midpoint belongs to both children; checking one is enough for this audit
      }
      unsigned need = 7u | ((gap || nogap) ? 8u : 0u);
      if (!(REC[id >= 0 ? id : 0].status & 1u) && (covered & need) != need) {
        bad_incomplete++;
        if (bad_incomplete <= 5) { printf("AUDIT incomplete (covered %u need %u)", covered, need); print_point("", sb, pt); }
      }
    }
    printf("AUDIT samples %lld feasible %lld gap %lld checks BI %lld Bm %lld hx %lld B2 %lld | bad_empty %lld bad_lb %lld bad_gapskip %lld bad_incomplete %lld | min(value-lb) %.3g %.3g %.3g %.3g\n",
           nsample, nfeas, ngapp, nchk[0], nchk[1], nchk[2], nchk[3], bad_empty, bad_lb, bad_gapskip, bad_incomplete, minslack[0], minslack[1],
           minslack[2], minslack[3]);
    return 0;
  }
  if (!strcmp(argv[1], "POINT")) {
    long long* tgt[12] = {&kn, &kd, &thn, &thd, &rhon, &rhod, &xln, &xld, &Wn, &Wd, &LWn, &LWd};
    for (int i = 0; i < 12; i++) *tgt[i] = atoll(argv[2 + i]);
    parse_opts(argc, argv, 14);
    setup_params();
    double c, l, x, mu, eta, th, sg;
    while (scanf("%lf %lf %lf %lf %lf %lf %lf", &c, &l, &x, &mu, &eta, &th, &sg) == 7) {
      double sp = sqrt((1 - th) / (1 + th));
      int sb = sg >= 0 ? 1 : -1;
      double cr = fabs(sg) / sqrt(2.0 / 3.0);
      if (cr > 1) cr = 1;
      double rp = sqrt((1 - cr) / (1 + cr));
      double pt[NV] = {c, l, x, sqrt(mu), sqrt(eta), sp, rp};
      S2Out<I> o;
      eval_point(sb, pt, o);
      bool feas = point_feasible(o);
      printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n", mid(o.BIs + o.BIsing), mid(o.B2s + o.B2sing), mid(o.Bm),
             mid(o.hx), mid(o.con[C_W1]), mid(o.con[C_W2]), mid(o.con[C_GAP]), mid(o.Dd), mid(o.AL), mid(o.con[C_R2]), feas ? 1 : 0);
    }
    return 0;
  }
  return 2;
}
