"""Finite rational-period reciprocity and complete-cutoff diagnostics.

All arithmetic and interval endpoints are rational. Constant enclosures use
the artanh logarithm series, Machin's formula and the positive-real
Euler--Maclaurin first-omitted-term bound for the harmonic numbers.
These supporting calculations do not certify physical roots or Lean code.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import gcd
from pathlib import Path
import json


checks = {}


def outward(interval):
    denominator = 2**160
    return (F((interval[0]*denominator).__floor__(), denominator),
            F((interval[1]*denominator).__ceil__(), denominator))


def check(name, assertion):
    assert assertion, name
    checks[name] = checks.get(name, 0) + 1


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(c, a):
    return (c*a[0], c*a[1]) if c >= 0 else (c*a[1], c*a[0])


def point(x):
    return F(x), F(x)


def sub(a, b):
    return add(a, scale(-1, b))


def log_unit(x):
    z = (x-1)/(x+1)
    value = sum((2*z**(2*k+1)/(2*k+1) for k in range(48)), F())
    radius = 2*z**97/(97*(1-z*z))
    return value, value+radius


@lru_cache(None)
def log_interval(x):
    assert x > 0
    e = 0
    while x < 1:
        x *= 2
        e -= 1
    while x > 2:
        x /= 2
        e += 1
    return outward(add(log_unit(x), scale(e, log_unit(F(2)))))


def atan_interval(x, terms):
    value = sum(((-1)**k*x**(2*k+1)/(2*k+1)
                 for k in range(terms)), F())
    next_term = (-1)**terms*x**(2*terms+1)/(2*terms+1)
    return min(value, value+next_term), max(value, value+next_term)


pi = outward(sub(scale(16, atan_interval(F(1, 5), 48)),
                 scale(4, atan_interval(F(1, 239), 16))))


@lru_cache(None)
def harmonic(n):
    return sum((F(1, k) for k in range(1, n+1)), F())


@lru_cache(None)
def harmonic2(n):
    return sum((F(1, k*k) for k in range(1, n+1)), F())


# DLMF 5.11.2, 5.11(ii), with psi(n+1)=H_n-gamma.
gbase = harmonic(64)-F(1, 128)+F(1, 12*64**2)-F(1, 120*64**4)+F(1, 252*64**6)
gamma = sub(point(gbase), log_interval(F(64)))
gamma = outward((gamma[0]-F(1, 240*64**8), gamma[1]))
log_two_pi = (log_interval(2*pi[0])[0], log_interval(2*pi[1])[1])
kappa = outward(sub(log_two_pi, gamma))
check("constant_enclosures", F(3) < pi[0] < pi[1] < F(22, 7))
check("constant_enclosures", F(1, 2) < gamma[0] < gamma[1] < F(2, 3))
check("constant_enclosures", F(1) < kappa[0] < kappa[1] < F(3, 2))
check("pi_square_bound", pi[1]**2 < 10)


def sawtooth(t):
    return 2*(t-t.__floor__())-1


@lru_cache(None)
def period(p, q):
    return sum((F(2*(n*p % q)-q, q*n) for n in range(1, q)), F())


def chain(p, q):
    qs = [q, p]
    while qs[-1] > 1:
        qs.append(qs[-2] % qs[-1])
    return qs


def profile(qs):
    total = point(0)
    q = qs[0]
    for i, (v, w) in enumerate(zip(qs, qs[1:])):
        a = F(w, v)
        main = add(add(log_interval(a), kappa), point(-a))
        total = add(total, scale((-1)**i*F(v, q), main))
    return total


def displayed_interval(interval):
    denominator = 10**20
    return {"lower_numerator":str((interval[0]*denominator).__floor__()),
            "upper_numerator":str((interval[1]*denominator).__ceil__()),
            "denominator":str(denominator)}


fixtures = 0
for q in range(2, 97):
    for p in range(1, q):
        if gcd(p, q) != 1:
            continue
        s = period(p, q)
        a = F(p, q)
        reciprocal = period(q % p, p)
        floor_swap = (2*p-2*a-(2*p-1)*harmonic(q-1)
                      + 2*sum((harmonic(k*q//p) for k in range(1, p)), F()))
        check("finite_floor_swap", s == floor_swap)
        rationalized = (2*p-2*a-(2*p-1)*harmonic(q-1)
                        + 2*sum((harmonic(k*q//p)
                                 + F(2*(k*q % p)-p, 2*k*q)
                                 for k in range(1, p)), F()))
        check("finite_reciprocal_step", s+a*reciprocal == rationalized)
        check("right_hand_integer_hit",
              sum((sawtooth(F(n*p, q))/n for n in range(1, q+1)), F())
              == s-F(1, q))
        check("numerator_reflection", period(q-p, q) == -s)
        error = sub(point(s+a*reciprocal+a), add(log_interval(a), kappa))
        b = a*a*harmonic2(p-1)/4
        lower = -F(1, 2*q)-b
        upper = -F(1, 2*q)+F(1, 6*p)+F(2*p-1, 12*q*q)+b
        check("full_local_error_enclosure", lower < error[0] <= error[1] < upper)
        check("simplified_local_error_enclosure", error[1] < F(1, 6*p)+b)
        qs = chain(p, q)
        m = len(qs)-1
        ratios = sum((F(v, w) for v, w in zip(qs, qs[1:])), F())
        potential = sum((F(w*w, q*v) for v, w in zip(qs, qs[1:])), F())
        check("euclidean_integer_budget", m <= q-1 and ratios <= 2*(q-1))
        check("two_step_square_potential", potential < 1)
        radius = F(m, 2*q)+ratios/(6*q)+pi[1]**2*potential/24
        check("uniform_five_fourths_radius", radius < F(5, 4))
        main = profile(qs)
        check("complete_profile_enclosure", main[0]-radius < s < main[1]+radius)
        check("terminal_exact", period(1, q) == 2-F(2, q)-harmonic(q-1))
        fixtures += 1


rho_fixtures = 0
for d in range(1, 17):
    for n in range(d, 12*d+1):
        t = F(n, d)
        theta = t-t.__floor__()
        rho = sub(point(harmonic(t.__floor__())+(theta-F(1, 2))/t),
                  add(log_interval(t), gamma))
        check("bernoulli_floor_remainder", -1/(8*t*t) < rho[0] <= rho[1] < 1/(8*t*t))
        rho_fixtures += 1


cutoff_fixtures = 0
for q in range(2, 24):
    for p in range(1, q):
        if gcd(p, q) != 1:
            continue
        r = F(p, q)
        c = [F()]
        for n in range(1, q):
            c.append(c[-1]+sawtooth(n*r))
        main = profile(chain(p, q))
        for ncut in (q, q+1, 2*q-1, 3*q+q//2):
            k, rem = divmod(ncut, q)
            exact_tail = (c[rem]/ncut
                          + sum((c[n % q]/(n*(n+1))
                                 for n in range(q+1, ncut)), F())
                          if ncut > q else F())
            direct = sum((sawtooth(n*r)/n for n in range(1, ncut+1)), F())
            check("complete_cutoff_identity",
                  direct == period(p, q)-F(1, q)-(harmonic(k)-1)/q+exact_tail)
            cap = main[1]+F(5, 4)-F(1, q)+max(c)/(q+1)-(harmonic(k)-1)/q
            check("continued_fraction_cutoff_upper", direct < cap)
            cutoff_fixtures += 1


cusp_samples = []
for m in list(range(2, 129)) + [256, 512, 1024]:
    p, q = m, 2*m+1
    main = profile(chain(p, q))
    explicit = add(scale(F(m, q), log_interval(F(m))),
                   add(log_interval(F(m, q)),
                       add(scale(1-F(m, q), kappa), point(F(1-m, q)))))
    check("two_digit_cusp_main", main[0] <= explicit[1] and explicit[0] <= main[1])
    check("two_digit_cusp_growth",
          period(p, q) > scale(F(2, 5), log_interval(F(m)))[1]-F(9, 4))
    if m in (2, 8, 32, 128, 1024):
        cusp_samples.append({"m":m, "S_diagnostic":float(period(p, q)),
                             "profile_interval":displayed_interval(main)})


# The huge examples exercise the logarithmic-size chain, without pretending
# to evaluate the exponentially long literal first-period sum.
large = []
for exponent in (20, 100, 500):
    m = 10**exponent
    qs = chain(m, 2*m+1)
    main = profile(qs)
    check("huge_two_step_chain", qs == [2*m+1, m, 1])
    large.append({"exponent":exponent,"steps":len(qs)-1,
                  "profile_interval":displayed_interval(main),
                  "written_theorem_radius":"5/4"})


result = {"status":"supporting_exact_rational_checks_passed",
          "physical_suppliers_validated":False,"lean_compiled":False,
          "period_fixtures":fixtures,"floor_remainder_fixtures":rho_fixtures,
          "cutoff_fixtures":cutoff_fixtures,"checks":checks,
          "assertions":sum(checks.values()),"cusp_samples":cusp_samples,
          "huge_profile_samples":large}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
