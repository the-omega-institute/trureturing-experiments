// ad.h -- forward-mode automatic differentiation over intervals (value + gradient enclosures).
#pragma once
#include "ia.h"
#ifndef NV
#define NV 7
#endif
struct AD { I v; I d[NV]; };
static inline AD adc(I c) { AD r; r.v = c; for (int i = 0; i < NV; i++) r.d[i] = iv(0); return r; }
static inline AD adc(double c) { return adc(iv(c)); }
static inline AD advar(I x, int k) { AD r = adc(x); r.d[k] = iv(1); return r; }
static inline AD operator+(const AD& a, const AD& b) { AD r; r.v = a.v + b.v; for (int i = 0; i < NV; i++) r.d[i] = a.d[i] + b.d[i]; return r; }
static inline AD operator-(const AD& a, const AD& b) { AD r; r.v = a.v - b.v; for (int i = 0; i < NV; i++) r.d[i] = a.d[i] - b.d[i]; return r; }
static inline AD operator-(const AD& a) { AD r; r.v = -a.v; for (int i = 0; i < NV; i++) r.d[i] = -a.d[i]; return r; }
static inline AD operator*(const AD& a, const AD& b) {
  AD r; r.v = a.v * b.v;
  for (int i = 0; i < NV; i++) r.d[i] = a.d[i] * b.v + a.v * b.d[i];
  return r;
}
static inline AD operator/(const AD& a, const AD& b) {
  AD r; r.v = a.v / b.v;
  for (int i = 0; i < NV; i++) r.d[i] = (a.d[i] - r.v * b.d[i]) / b.v;
  return r;
}
static inline AD operator+(const AD& a, I b) { AD r = a; r.v = a.v + b; return r; }
static inline AD operator+(I b, const AD& a) { return a + b; }
static inline AD operator-(const AD& a, I b) { AD r = a; r.v = a.v - b; return r; }
static inline AD operator-(I b, const AD& a) { AD r; r.v = b - a.v; for (int i = 0; i < NV; i++) r.d[i] = -a.d[i]; return r; }
static inline AD operator*(const AD& a, I b) { AD r; r.v = a.v * b; for (int i = 0; i < NV; i++) r.d[i] = a.d[i] * b; return r; }
static inline AD operator*(I b, const AD& a) { return a * b; }
static inline AD operator/(const AD& a, I b) { AD r; r.v = a.v / b; for (int i = 0; i < NV; i++) r.d[i] = a.d[i] / b; return r; }
static inline AD operator+(const AD& a, double b) { return a + iv(b); }
static inline AD operator+(double b, const AD& a) { return a + iv(b); }
static inline AD operator-(const AD& a, double b) { return a - iv(b); }
static inline AD operator-(double b, const AD& a) { return iv(b) - a; }
static inline AD operator*(const AD& a, double b) { return a * iv(b); }
static inline AD operator*(double b, const AD& a) { return a * iv(b); }
static inline AD operator/(const AD& a, double b) { return a / iv(b); }
static inline AD operator/(double b, const AD& a) { return adc(b) / a; }
static inline AD operator/(I b, const AD& a) { return adc(b) / a; }
static inline AD sqr(const AD& a) {
  AD r; r.v = sqr(a.v);
  I t = a.v * 2.0;
  for (int i = 0; i < NV; i++) r.d[i] = t * a.d[i];
  return r;
}
static inline AD isqrt(const AD& a) {
  AD r; r.v = isqrt(a.v);
  I t = r.v * 2.0;
  for (int i = 0; i < NV; i++) r.d[i] = a.d[i] / t;
  return r;
}
// |a|: generalised (Clarke) gradient hull where the sign is not fixed; callers that need a smooth
// function only use the gradient when the sign is fixed on the box.
static inline AD iabs(const AD& a) {
  if (a.v.lo >= 0) return a;
  if (a.v.hi <= 0) return -a;
  AD r; r.v = iabs(a.v);
  for (int i = 0; i < NV; i++) r.d[i] = hull(a.d[i], -a.d[i]);
  return r;
}
// value clipped below at 0 (true function known to be >= 0 everywhere); gradient unchanged
static inline AD clip0(const AD& a) { AD r = a; r.v = clip0(a.v); return r; }
static inline I val(const AD& a) { return a.v; }
static inline I val(const I& a) { return a; }
