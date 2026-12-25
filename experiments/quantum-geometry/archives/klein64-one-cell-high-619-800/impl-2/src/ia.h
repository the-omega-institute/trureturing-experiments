// ia.h -- interval arithmetic with hardware upward rounding (fesetround(FE_UPWARD) must be active).
// Upper ends are computed directly (rounded up); lower ends as -((-a) op b) (rounded down).
// Square roots: upper end sqrt rounded up, lower end moved one ulp towards 0.
// Any NaN produced is widened to the whole line.
#pragma once
#include <cmath>
#include <cfenv>

static const double INF = HUGE_VAL;
struct I { double lo, hi; };
static inline I iv(double a) { I r = {a, a}; return r; }
static inline I iv2(double a, double b) { I r = {a, b}; return r; }
static inline I whole() { I r = {-INF, INF}; return r; }
static inline double nlo(double v) { return v != v ? -INF : v; }
static inline double nhi(double v) { return v != v ? INF : v; }
static inline double dn_add(double a, double b) { return -((-a) - b); }
static inline double dn_sub(double a, double b) { return -((-a) + b); }
static inline double dn_mul(double a, double b) { return -((-a) * b); }
static inline double dn_div(double a, double b) { return -((-a) / b); }
static inline double mn2(double a, double b) { return a < b ? a : b; }
static inline double mx2(double a, double b) { return a > b ? a : b; }

static inline I operator+(I a, I b) { I r; r.lo = nlo(dn_add(a.lo, b.lo)); r.hi = nhi(a.hi + b.hi); return r; }
static inline I operator-(I a, I b) { I r; r.lo = nlo(dn_sub(a.lo, b.hi)); r.hi = nhi(a.hi - b.lo); return r; }
static inline I operator-(I a) { I r; r.lo = -a.hi; r.hi = -a.lo; return r; }
static inline I operator*(I a, I b) {
  double p1 = nlo(dn_mul(a.lo, b.lo)), p2 = nlo(dn_mul(a.lo, b.hi)), p3 = nlo(dn_mul(a.hi, b.lo)), p4 = nlo(dn_mul(a.hi, b.hi));
  double q1 = nhi(a.lo * b.lo), q2 = nhi(a.lo * b.hi), q3 = nhi(a.hi * b.lo), q4 = nhi(a.hi * b.hi);
  I r; r.lo = mn2(mn2(p1, p2), mn2(p3, p4)); r.hi = mx2(mx2(q1, q2), mx2(q3, q4)); return r;
}
static inline I operator/(I a, I b) {
  if (!(b.lo > 0 || b.hi < 0)) return whole();
  double p1 = nlo(dn_div(a.lo, b.lo)), p2 = nlo(dn_div(a.lo, b.hi)), p3 = nlo(dn_div(a.hi, b.lo)), p4 = nlo(dn_div(a.hi, b.hi));
  double q1 = nhi(a.lo / b.lo), q2 = nhi(a.lo / b.hi), q3 = nhi(a.hi / b.lo), q4 = nhi(a.hi / b.hi);
  I r; r.lo = mn2(mn2(p1, p2), mn2(p3, p4)); r.hi = mx2(mx2(q1, q2), mx2(q3, q4)); return r;
}
static inline I operator+(I a, double b) { return a + iv(b); }
static inline I operator-(I a, double b) { return a - iv(b); }
static inline I operator*(I a, double b) { return a * iv(b); }
static inline I operator+(double b, I a) { return iv(b) + a; }
static inline I operator-(double b, I a) { return iv(b) - a; }
static inline I operator*(double b, I a) { return iv(b) * a; }
static inline I sqr(I a) {
  I r;
  if (a.lo >= 0) { r.lo = nlo(dn_mul(a.lo, a.lo)); r.hi = nhi(a.hi * a.hi); }
  else if (a.hi <= 0) { r.lo = nlo(dn_mul(a.hi, a.hi)); r.hi = nhi(a.lo * a.lo); }
  else { r.lo = 0; r.hi = nhi(mx2(a.lo * a.lo, a.hi * a.hi)); }
  if (r.lo < 0) r.lo = 0;
  return r;
}
// sqrt of a quantity known (mathematically) to be >= 0: lower end clipped at 0.
static inline I isqrt(I a) {
  if (!(a.hi >= 0)) return whole();  // cannot happen for a true nonnegative quantity; makes the test fail
  I r;
  double l = a.lo > 0 ? a.lo : 0.0;
  double s = std::sqrt(l);
  r.lo = s > 0 ? std::nextafter(s, 0.0) : 0.0;
  r.hi = std::sqrt(a.hi);
  return r;
}
static inline I iabs(I a) {
  if (a.lo >= 0) return a;
  if (a.hi <= 0) return -a;
  I r; r.lo = 0; r.hi = mx2(-a.lo, a.hi); return r;
}
static inline I hull(I a, I b) { I r; r.lo = mn2(a.lo, b.lo); r.hi = mx2(a.hi, b.hi); return r; }
static inline I clip0(I a) { if (a.lo < 0) a.lo = 0; if (a.hi < 0) a.hi = 0; return a; }  // for true values >= 0
static inline double mid(I a) { return 0.5 * a.lo + 0.5 * a.hi; }
static inline I rat(long long n, long long d) { return iv((double)n) / iv((double)d); }
static inline I operator/(I a, double b) { return a / iv(b); }
static inline I operator/(double b, I a) { return iv(b) / a; }
