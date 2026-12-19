// s18eval.h -- Scheme 2 brackets (J.5.25 Section 6, unchanged formulas) with the constraint set of the
// s15 PROOF.md (Section 3, Lemma A''): (Y2)(Y3), l <= W/4, window (W1)(W2) in lambda_+ form, region O,
// vertex (T1)(T2)(C3); (Y4) removed.  Derived from the r14 file s2eval.h; the bracket code is unchanged.
// Variables (all smooth):
//   0 c,  1 ell (w = 1 + ell),  2 x,  3 v (mu = m - x = v^2),  4 h (eta = h^2),
//   5 sp (theta = (1-sp^2)/(1+sp^2), sqrt(1-theta^2) = 2sp/(1+sp^2)),
//   6 rp (sigma = sb*sqrt(2/3)(1-rp^2)/(1+rp^2), q = 2 sqrt2 rp/(1+rp^2)),  sb = +-1 fixed per box.
#pragma once
#include "ad.h"

struct Consts {
  I SQ23, ISQ6, SQ12, SQ2, THIRD, TWO3, FOUR3, SIXTEEN3, HALF, QUART;
  void init() {
    SQ23 = isqrt(iv(2) / iv(3));
    ISQ6 = iv(1) / isqrt(iv(6));
    SQ12 = isqrt(iv(12));
    SQ2 = isqrt(iv(2));
    THIRD = iv(1) / iv(3);
    TWO3 = iv(2) / iv(3);
    FOUR3 = iv(4) / iv(3);
    SIXTEEN3 = iv(16) / iv(3);
    HALF = iv(0.5);
    QUART = iv(0.25);
  }
};
static Consts K;

struct Par {
  I k, TH, rho, xlo, W, LW;  // exact dyadic rationals (degenerate intervals); rho = g, LW = Lambda_W
  int nopp, nogap, now2;     // mutation switches
};

#define NPP 34
static const int PP_NGROUP = 7;
static const int PP_GSTART[8] = {0, 4, 10, 16, 22, 26, 30, 34};

template <class T> struct S2Out {
  T BIs, BIsing, B2s, B2sing, AL, Bm, hx;
  T con[9];   // need >= 0: R2 R3 W1 W2 M1a M1b M2 ETA GAP(only for B2)
  T pp[NPP];
  I Dd, beta;
};
enum { C_R2 = 0, C_R3, C_W1, C_W2, C_M1A, C_M1B, C_M2, C_ETA, C_GAP, NCON };

static inline void setc(I& o, I c) { o = c; }
static inline void setc(AD& o, I c) { o = adc(c); }

// phi(c) = Gamma(c)/c^2 = (1-c^2)^2/((1+c^2)(1+4c^2))
template <class T> static T phi_of(const T& c) {
  T c2 = sqr(c);
  return sqr(1.0 - c2) / ((c2 + 1.0) * (c2 * 4.0 + 1.0));
}
// 4 A_Theta as a function of (c, l, x, v)
template <class T> static T AL_of(const T& c, const T& l, const T& x, const T& v, const Par& p) {
  T x2 = sqr(x);
  T m = x + sqr(v);
  T onepu = x2 * 4.0 + 1.0;
  return (l + 2.0 - p.rho * onepu) * 4.0 + p.TH * sqr(c) * x2 * (m * 6.0 + l * 3.0 + 4.0) * 12.0 / onepu;
}

template <class T>
static void s2eval(const T* X, int sb, const Par& p, S2Out<T>& o) {
  const T& c = X[0]; const T& l = X[1]; const T& x = X[2]; const T& v = X[3]; const T& h = X[4];
  const T& sp = X[5]; const T& rp = X[6];
  T eps = 1.0 - c;
  T a = l + 1.0;
  T mu = sqr(v);
  T m = x + mu;
  T Dd = mu * (x * 2.0 + mu);
  T eta = sqr(h);
  T yt = K.SQ12 * h * v * isqrt(x * 2.0 + mu);  // = sqrt(12 eta D)
  T yt2 = sqr(yt);
  T sp2 = sqr(sp);
  T dens = sp2 + 1.0;
  T th = (1.0 - sp2) / dens;
  T sqW2 = K.SQ2 * sp / dens;            // sqrt((1-th^2)/2)
  T W2 = sp2 * 2.0 / sqr(dens);           // (1-th^2)/2
  T rp2 = sqr(rp);
  T denr = rp2 + 1.0;
  T sg = K.SQ23 * (1.0 - rp2) / denr * (double)sb;
  T q = K.SQ2 * rp * 2.0 / denr;
  T th2 = sqr(th);
  T t = th * yt;
  T om2 = yt2 * W2;
  T x2 = sqr(x);
  T u = x2 * 4.0;
  T s = a + 1.0 + m * 3.0;
  T r2 = sqr(s) + om2;
  T r = isqrt(r2);
  T zT = a * m * 2.0 + sqr(m) * 2.0 + x2;
  T ehat = W2 * 0.5 - th2 * 0.25;
  T zE = zT + yt2 * ehat * K.THIRD;
  T B = a * 2.0 + m * 2.0;
  T beta = a - m;
  T KQ = sqr(B) - x2;
  T alpha = a + m * 3.0 - x2 * 4.0 / c;
  T st = sg * th;
  T st2 = sqr(st);
  T Ghat = sqr(W2) * K.TWO3 + W2 * st2 * 2.0 + sqr(th2) / 6.0 - W2 * th2 * K.TWO3;
  T tau3h = sg * sqr(th) * th * 3.0 * (sqr(sg) - 0.5);
  T am = a * m;
  T m2 = sqr(m);
  T Hhat = -(am * 20.0 + m2 * 4.0 + x2) * th2 + (am * 8.0 + m2 * 8.0 - x2 * 6.0) * W2 + (a * 12.0 + m * 4.0) * W2 * st * yt +
           beta * tau3h * yt * 4.0 + yt2 * sqr(ehat) * K.FOUR3 + yt2 * (W2 * st2 * 2.0 + Ghat);
  T s2 = sqr(s);
  T r4 = sqr(r2);
  T hh2 = W2 * sqr(B * (s2 - om2) - zE * s * 4.0) / r4;
  T khat = yt * W2 * (zE * 4.0 - s * B * 2.0) / r2;
  T pM = (zE * s2 * 3.0 + B * s * om2 * 2.0 - zE * om2) / r2;
  T wN = sqr(W2) * K.TWO3 + st2 * W2 - th2 * W2 * K.THIRD;
  T pt = yt * W2 * st / r2;
  T pN = yt * (s * W2 * st * 2.0 + yt * wN) / r2;
  T Yh2 = hh2 * 2.0 + sqr(khat) * K.TWO3 + sqr(beta) * (th2 - yt2 * sqr(pt) * K.FOUR3) * 4.0 + (W2 * st2 * 2.0 + Ghat) * yt2 -
          yt2 * sqr(pN) * K.FOUR3 - beta * pM * pt * K.SIXTEEN3 + (B * W2 * st * yt * 2.0 - pM * pN * K.FOUR3) * 2.0 +
          beta * (W2 * st * yt + tau3h * yt - yt2 * pt * pN * K.FOUR3) * 4.0;
  Yh2 = clip0(Yh2);
  T dhat = yt * ((s + beta) * W2 * st * 2.0 + yt * (W2 * st2 - th2 * W2 * K.THIRD)) / r2;
  T zeta0 = (zE * s2 * 3.0 + s * B * om2 * 2.0 - zE * om2 + sqr(om2) * K.TWO3) / r2;
  T km1; setc(km1, p.k - 1.0);
  T kap = km1 + sqr(c) + eps * sqr(km1 - c) / (c * 2.0 - km1 * eps);
  T c2 = sqr(c);
  T onepeta = eta + 1.0;
  o.BIs = c2 * KQ * onepeta + eta * (c2 * Hhat - kap * (Yh2 + sqr(dhat) * yt2 * K.FOUR3));
  T Pnum = l * x2 * (m * 6.0 + l * 3.0 + 4.0);
  o.BIsing = c2 * Pnum / Dd;
  T onepu = u + 1.0;
  T sigr = p.rho * onepu;
  o.AL = (l + 2.0 - sigr) * 4.0 + p.TH * c2 * x2 * (m * 6.0 + l * 3.0 + 4.0) * 12.0 / onepu;
  T CQ = 1.0 - sigr * p.TH + p.TH * c2 * KQ / onepu;
  o.B2s = CQ * onepeta + eta * p.TH * c2 * Hhat / onepu;
  o.B2sing = l * o.AL / (Dd * 12.0);
  T Nbar = yt2 * isqrt(th2 * W2 * K.FOUR3 + iv(1) / iv(6));
  T lamlb = zE - isqrt(sqr(zE) * 4.0 + sqr(B) * om2) - iabs(beta) * 2.0 * K.SQ23 * t - Nbar;
  o.Bm = c * (zeta0 + yt2 * dhat) + eps * lamlb + c * x * r * 3.0;
  o.hx = c * x * (l + 2.0 + x * 3.0) / (x2 * 4.0 + 1.0) - p.xlo;
  // constraints
  T c2a = c2 * a;
  o.con[C_R2] = c2a - x2;
  o.con[C_R3] = alpha;
  // window, lambda_+ form: lambda_+ <= Lam  <=>  (Lam - a3)(Lam - 1) >= 4x^2  (Lam > 1, x > 0)
  T a3 = a + m * 3.0;
  o.con[C_W1] = (p.LW - a3) * (p.LW - 1.0) - x2 * 4.0;
  if (p.now2) setc(o.con[C_W2], iv(1));
  else {
    T L2 = isqrt(onepu * p.LW);
    o.con[C_W2] = (L2 - a3) * (L2 - 1.0) - x2 * 4.0;
  }
  T lam1 = sg * t;
  T lam2 = (q - sg) * t * 0.5;
  T lam3 = (-sg - q) * t * 0.5;
  o.con[C_M1A] = lam1 + beta;
  o.con[C_M1B] = lam3 + beta;
  o.con[C_M2] = alpha * (beta + K.SQ23 * t) - om2;
  o.con[C_ETA] = 1.0 / km1 - eta;
  T Gam = c2 * sqr(1.0 - c2) / ((c2 + 1.0) * (c2 * 4.0 + 1.0));
  o.con[C_GAP] = c2a - x2 - Gam;
  T om = yt * sqW2;
  T bb[4] = {a + m * 3.0, beta + lam1, beta + lam2, beta + lam3};
  T eom = eps * om;
  int n = 0;
  for (int i = 0; i < 4; i++) o.pp[n++] = alpha - eps * bb[i] + eom;
  for (int s1 = 1; s1 <= 3; s1++) {
    T US = alpha + bb[s1];
    for (int i = 0; i < 4; i++) for (int j2 = i + 1; j2 < 4; j2++) o.pp[n++] = US - eps * (bb[i] + bb[j2]) + eom;
  }
  for (int s1 = 1; s1 <= 3; s1++) for (int s2i = s1 + 1; s2i <= 3; s2i++) {
    T US = alpha + bb[s1] + bb[s2i];
    for (int omit = 3; omit >= 0; omit--) {
      T sumT = bb[0] + bb[1] + bb[2] + bb[3] - bb[omit];
      o.pp[n++] = US - eps * sumT + eom;
    }
  }
  o.Dd = val(Dd);
  o.beta = val(beta);
}
