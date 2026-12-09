"""Exact signed-period and complete-crossing diagnostics.

Finite arithmetic supports the written certificate; no analytic supplier,
physical root, or Lean acceptance is certified by this program.
"""

from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import json


checks = {}


def check(name, condition):
    assert condition, name
    checks[name] = checks.get(name, 0) + 1


def psi(x):
    return 2 * (x - x.__floor__()) - 1


def b2(x):
    u = x - x.__floor__()
    return u*u - u + F(1, 6)


def harmonic(n):
    return sum((F(1, k) for k in range(1, n+1)), F(0))


def dsum(n, x):
    return sum((psi(k*x)/k for k in range(1, n+1)), F(0))


def prefix(p, q):
    cs = [F(0)]
    for k in range(1, q+1):
        cs.append(cs[-1] + (psi(F(k*p, q)) if k < q else 0))
    return cs


def sign_sqrt5(a, b):
    if b == 0:
        return (a > 0) - (a < 0)
    if a >= 0 and b > 0:
        return 1
    if a <= 0 and b < 0:
        return -1
    if b > 0:
        return (5*b*b > a*a) - (5*b*b < a*a)
    return (a*a > 5*b*b) - (a*a < 5*b*b)


def enclosure(a, b):
    scale = 10**60
    root = isqrt(5*scale**2)
    lo, hi = F(root, scale), F(root+1, scale)
    if b < 0:
        lo, hi = hi, lo
    display_scale = 10**20
    lower = ((a+b*lo)*display_scale).__floor__()
    upper = ((a+b*hi)*display_scale).__ceil__()
    check("display_lower_enclosure", sign_sqrt5(a-F(lower, display_scale), b) >= 0)
    check("display_upper_enclosure", sign_sqrt5(F(upper, display_scale)-a, -b) >= 0)
    return {"lower_numerator": str(lower), "upper_numerator": str(upper),
            "denominator": str(display_scale)}


period_fixtures = 0
for q in range(2, 49):
    universal = F((q-1)**2//4, q)
    for p in range(1, q):
        if gcd(p, q) != 1:
            continue
        cs = prefix(p, q)
        check("period_zero_mean", cs[q] == cs[q-1] == 0)
        check("universal_prefix_bound", max(map(abs, cs)) <= universal)
        paired = -F(1, q) + sum((psi(F(s*p, q))*(F(1, s)-F(1, q-s))
                                 for s in range(1, (q-1)//2+1)), F(0))
        check("signed_first_period_pairing", paired == dsum(q, F(p, q)))
        for m in range(q):
            bound = F(m*(q-1-m), q)
            check("fixed_length_prefix_bound", -bound <= cs[m] <= bound)
        for j in (1, 2, 4):
            ell = j*q
            nmax = (j+2)*q+1
            h = [harmonic(k) for k in range(nmax//q+1)]
            vals = [F(0)]
            weights = [F(0)]
            for n in range(1, nmax+1):
                vals.append(vals[-1] + psi(F(n*p, q))/n)
                weights.append(weights[-1] + cs[n % q]/(n*(n+1)))
            for n in sorted({ell, ell+1, ell+q//2, ell+q-1,
                             ell+q, ell+q+1, ell+2*q, nmax}):
                k, m = divmod(n, q)
                tail = vals[n]-vals[ell]+(h[k]-h[j])/q
                exact = (cs[m]/n + weights[n-1]-weights[ell]
                         if n > ell else F(0))
                check("exact_incomplete_abel_tail", tail == exact)
                check("one_sided_signed_tail",
                      min(cs)/(ell+1) <= tail <= max(cs)/(ell+1))
                check("universal_quarter_tail", abs(tail) < F(1, 4*j))
                if j == 1:
                    check("one_period_upper",
                          vals[n] <= vals[q] + max(cs)/(q+1)-(h[k]-1)/q)
                period_fixtures += 1
    check("prefix_extremizer_positive", max(prefix(q-1, q)) == universal)
    check("prefix_extremizer_negative", -min(prefix(1, q)) == universal)


crossing_fixtures = 0
for q in range(2, 14):
    for p in (-q-1, 1, q-1, q+1):
        if gcd(p, q) != 1:
            continue
        r = F(p, q)
        for offset in (F(0), F(1, 2*q), F(1, q), F(2, q)):
            x = r+offset
            for delta in (F(1, 32), F(1, q), F(2, q)):
                z = x+delta
                ncut = min(48, max(1, (F(1, 2)/delta).__ceil__()))
                cross, ramp, direct_cross = F(0), F(0), F(0)
                for n in range(1, ncut+1):
                    for k in range((n*x).__floor__()+1, (n*z).__floor__()+1):
                        cross += 2*(z-F(k, n))/(delta*n)
                    direct_cross += F(2*((n*x).__floor__()-(n*r).__floor__()), n)
                    for k in range((n*r).__floor__()+1, (n*z).__floor__()+1):
                        t = F(k, n)
                        w = delta if t <= x else z-t
                        ramp += 2*w/(delta*n)
                check("all_crossing_ramp", ramp == direct_cross+cross)
                check("nonnegative_ramp", ramp >= 0 and cross >= 0)
                check("exact_transport",
                      dsum(ncut, x)-cross == dsum(ncut, r)+2*ncut*(x-r)-ramp)
                secant = sum(((b2(n*z)-b2(n*x))/(n*n*delta)
                               for n in range(1, ncut+1)), F(0))
                check("finite_complete_crossing_source",
                      secant == dsum(ncut, x)+ncut*delta-cross)
                if ncut >= q:
                    cs = prefix(p, q)
                    k = ncut//q
                    cap = (dsum(q, r)+max(cs)/(q+1)
                           -(harmonic(k)-1)/q+2*ncut*(x-r)-ramp)
                    check("paired_signed_certificate", dsum(ncut, x)-cross <= cap)
                crossing_fixtures += 1


golden_samples = []
ns = sorted(set(range(9, 257)) | {511, 512, 1023, 1024, 2048, 4096})
for n in ns:
    p, q = 1, 2
    while q*q < n:
        p, q = p+q, p+2*q
    r = F(p, q)
    check("golden_selected_denominator", q <= n and q*q >= n and q*q < 9*n)
    check("golden_positive_error", sign_sqrt5(-F(1, 2)-r, F(1, 2)) > 0)
    check("golden_small_error",
          sign_sqrt5(F(1, q*q)+F(1, 2)+r, -F(1, 2)) > 0)
    for k in range(1, q+1):
        floor_alpha = (isqrt(5*k*k)-k)//2
        check("golden_no_first_period_crossing", (k*r).__floor__() == floor_alpha)
    cs = prefix(p, q)
    dq = dsum(q, r)
    k = n//q
    cap_a = dq + max(cs)/(q+1)-(harmonic(k)-1)/q-n-2*n*r
    cap_b = n
    check("golden_first_period_bounded", dq < 4)
    check("golden_signed_envelope_bounded",
          sign_sqrt5(F(25, 4)-cap_a, -cap_b) > 0)
    da = sum((-1-F(2*((isqrt(5*j*j)-j)//2)+1, j)
              for j in range(1, n+1)), F(0))
    check("golden_exact_majorization", sign_sqrt5(cap_a-da, cap_b-n) >= 0)
    if n in (9, 64, 256, 1024, 4096):
        golden_samples.append({"N": n, "p": p, "q": q,
                               "Dq": str(dq), "positive_prefix": str(max(cs)),
                               "signed_upper": enclosure(cap_a, cap_b),
                               "actual_DN": enclosure(da, n)})


result = {"status": "passed", "arithmetic": "exact Fraction and Q(sqrt(5))",
          "checks": checks, "assertions": sum(checks.values()),
          "period_fixtures": period_fixtures,
          "crossing_fixtures": crossing_fixtures,
          "golden_cutoffs": len(ns), "golden_samples": golden_samples,
          "scope": "finite arithmetic only; no physical suppliers or Lean verification"}
Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({k: v for k, v in result.items() if k != "golden_samples"}))
