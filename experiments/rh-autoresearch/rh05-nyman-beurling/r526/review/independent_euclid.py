"""Independent finite Euclidean recurrence and error-potential fixtures.

For coprime 0<p<q, a=p/q and r=q mod p, define
  rho(t)=H_floor(t)-log(t)-gamma-(1/2-fract(t))/t.
Then
  S(p,q)=-a*S(r,p)+M(p,q)+2*sum_{k=1}^{p-1}rho(q*k/p),
  M=2*p*(q-1)/q-(2*p-1)*H_(q-1)
    +2*(p-1)*(log(q/p)+gamma)+2*logGamma(p).
The exact rational tests below cancel all log and gamma terms before
comparison. Numerical tests separately exercise the analytic decomposition.

The identity rho(t)=integral_t^infty B1(fract(u))/u^2 du and one integration
by parts give |rho(t)|<=1/(8*t^2), using -1/12<=B2<=1/6. Thus the local
floor remainder has absolute value at most a^2*H2_(p-1)/4.

For a finite Euclid chain let F_j=a_j^2+a_j*F_(j+1), terminal F=0.
Induction gives F_j<1. If a^2+a<=1 this is immediate. Otherwise a>1/2,
the next ratio is b=1/a-1, and the next two induction hypotheses give
F_j<a^2+a*(b^2+b)=a^2+1/a-1<1; the last inequality is
(a-1)*(a^2+a-1)<0. Hence the entire floor remainder is <pi^2/24.

The alternative logarithmic local profile log(a)+log(2*pi)-gamma-a has
the additional remainder -1/(2*q)+2*sigma_p-(2*p-1)*tau_q. Its complete
chain error is <5/6+pi^2/24<5/4. These fixtures do not acquire a bound on
actual physical root pairs, validate their suppliers, or supply Lean proof.
"""

from collections import Counter
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import json

import mpmath as mp


mp.mp.dps = 90
MAX_EXACT = 128
MAX_ANALYTIC = 64
TOL = mp.mpf("1e-75")
checks = Counter()


def check(kind, condition, fixture=None):
    assert condition, (kind, fixture)
    checks[kind] += 1


def mpr(value):
    if isinstance(value, F):
        return mp.mpf(value.numerator) / value.denominator
    return mp.mpf(value)


H = [F(0)]
H2 = [F(0)]
for n in range(1, MAX_EXACT + 1):
    H.append(H[-1] + F(1, n))
    H2.append(H2[-1] + F(1, n * n))


def direct_s(p, q):
    return sum((F(2 * ((n * p) % q) - q, q * n)
                for n in range(1, q)), F(0))


def chain(p, q):
    result = []
    while p:
        result.append((p, q))
        p, q = q % p, p
    check("terminal_01", q == 1)
    return result


def rational_local(p, q):
    # This is M+floor_remainder after symbolic logarithm cancellation.
    return (F(2 * p * (q - 1), q) - (2 * p - 1) * H[q - 1]
            + 2 * sum((H[q * k // p]
                       + F(2 * ((q * k) % p) - p, 2 * q * k)
                       for k in range(1, p)), F(0)))


def full_main(p, q):
    return (mp.mpf(2 * p * (q - 1)) / q - (2 * p - 1) * mpr(H[q - 1])
            + 2 * (p - 1) * (mp.log(mpr(F(q, p))) + mp.euler)
            + 2 * mp.loggamma(p))


def log_main(p, q):
    a = mpr(F(p, q))
    return mp.log(a) + mp.log(2 * mp.pi) - mp.euler - a


def analytic_data(p, q):
    a = mpr(F(p, q))
    sigma = (mp.loggamma(p) - (mp.mpf(p) - mp.mpf("0.5")) * mp.log(p)
             + p - mp.log(2 * mp.pi) / 2)
    tau = mpr(H[q - 1]) - mp.log(q) - mp.euler + mp.mpf(1) / (2 * q)
    er = mp.mpf(0)
    for k in range(1, p):
        t = F(q * k, p)
        fraction = t - t.numerator // t.denominator
        rho = mpr(H[t.numerator // t.denominator]) - mp.log(mpr(t)) - mp.euler
        rho -= mpr(F(1, 2) - fraction) / mpr(t)
        check("rho_bound_numeric", abs(rho) <= mp.mpf(1) / (8 * mpr(t) ** 2) + TOL,
              (p, q, k))
        er += 2 * rho
    b = a * a * mpr(H2[p - 1]) / 4
    total = -mp.mpf(1) / (2 * q) + 2 * sigma - (2 * p - 1) * tau + er
    check("stirling_bounds_numeric", 0 < sigma < mp.mpf(1) / (12 * p), (p, q))
    check("harmonic_bounds_numeric", -mp.mpf(1) / (12 * q * q) < tau < 0, (p, q))
    check("floor_remainder_bound_numeric", abs(er) <= b + TOL, (p, q))
    check("local_total_interval_numeric", -mp.mpf(1) / (2 * q) - b < total
          < mp.mpf(1) / (6 * p) + b, (p, q))
    check("main_profiles_numeric", abs(full_main(p, q) - log_main(p, q)
          - (total - er)) < TOL, (p, q))
    return er, total


S = {(0, 1): F(0)}
L = {}
max_floor = (mp.mpf(0), None)
max_log = (mp.mpf(0), None)
max_potential = (F(0), None)
analytic = {}

for q in range(2, MAX_EXACT + 1):
    for p in range(1, q):
        if gcd(p, q) != 1:
            continue
        key = (p, q)
        a = F(p, q)
        S[key] = direct_s(p, q)
        L[key] = rational_local(p, q)
        reduced = (q % p, p)
        check("exact_local_recurrence", S[key] + a * S[reduced] == L[key], key)
        swapped = (F(2 * p * (q - 1), q) - (2 * p - 1) * H[q - 1]
                   + 2 * sum((H[q * k // p] for k in range(1, p)), F(0)))
        check("exact_floor_swap", S[key] == swapped, key)
        original_dq = sum((F(2 * ((n * p) % q) - q, q * n)
                           for n in range(1, q + 1)), F(0))
        check("original_right_endpoint", original_dq == S[key] - F(1, q), key)
        if p == 1:
            check("exact_terminal", S[key] == 2 - F(2, q) - H[q - 1], key)
        euclid = chain(p, q)
        reconstructed = F(0)
        potential = F(0)
        weight = F(1)
        for j, (pi, qi) in enumerate(euclid):
            check("exact_weight_telescope", weight == F(qi, q), (key, j))
            ai = F(pi, qi)
            reconstructed += (-1) ** j * weight * L[(pi, qi)]
            potential += weight * ai * ai
            if ai * ai + ai <= 1:
                check("potential_small_ratio", ai * ai + ai <= 1, (key, j))
            else:
                bi = 1 / ai - 1
                check("potential_large_ratio", ai > F(1, 2) and bi * bi + bi < 1
                      and ai * ai + ai * (bi * bi + bi) < 1, (key, j))
            weight *= ai
        check("exact_chain_parity", reconstructed == S[key], key)
        check("exact_potential_lt_one", potential < 1, key)
        reverse_potential = F(0)
        for pi, qi in reversed(euclid):
            ai = F(pi, qi)
            reverse_potential = ai * ai + ai * reverse_potential
            check("potential_backward_induction", reverse_potential < 1, (key, pi, qi))
        check("potential_forward_backward", reverse_potential == potential, key)
        if potential > max_potential[0]:
            max_potential = (potential, key)
        m = len(euclid)
        ratio_sum = sum((F(qi, pi) for pi, qi in euclid), F(0))
        check("integer_ratio_bound", all(F(qi, pi) <= qi - pi + 1
              for pi, qi in euclid), key)
        check("coarse_endpoint_sum", F(m, 2 * q) + ratio_sum / (6 * q) < F(5, 6), key)
        if q > MAX_ANALYTIC:
            continue
        er, total = analytic_data(p, q)
        analytic[key] = (er, total)
        check("local_analytic_recurrence_numeric", abs(mpr(S[key])
              + mpr(a * S[reduced]) - full_main(p, q) - er) < TOL, key)
        full_profile = mp.mpf(0)
        log_profile = mp.mpf(0)
        full_error = mp.mpf(0)
        log_error = mp.mpf(0)
        floor_bound = mp.mpf(0)
        log_bound = mp.mpf(0)
        for j, (pi, qi) in enumerate(euclid):
            w = mpr(F(qi, q))
            ai = mpr(F(pi, qi))
            sign = (-1) ** j
            eri, total_i = analytic[(pi, qi)]
            full_profile += sign * w * full_main(pi, qi)
            log_profile += sign * w * log_main(pi, qi)
            full_error += sign * w * eri
            log_error += sign * w * total_i
            bi = ai * ai * mpr(H2[pi - 1]) / 4
            floor_bound += w * bi
            log_bound += w * (mp.mpf(1) / (2 * qi) + mp.mpf(1) / (6 * pi) + bi)
        check("full_profile_reconstruct_numeric", abs(mpr(S[key])
              - full_profile - full_error) < TOL, key)
        check("log_profile_reconstruct_numeric", abs(mpr(S[key])
              - log_profile - log_error) < TOL, key)
        check("full_profile_global_bound_numeric", abs(full_error) <= floor_bound + TOL
              and floor_bound < mp.pi ** 2 / 24, key)
        check("log_profile_global_bound_numeric", abs(log_error) < log_bound
              and log_bound < mp.mpf(5) / 6 + mp.pi ** 2 / 24 < mp.mpf(5) / 4, key)
        if abs(full_error) > max_floor[0]:
            max_floor = (abs(full_error), key)
        if abs(log_error) > max_log[0]:
            max_log = (abs(log_error), key)

result = {
    "scope": {"max_exact_denominator": MAX_EXACT,
              "max_analytic_denominator": MAX_ANALYTIC,
              "decimal_precision": mp.mp.dps},
    "checks": dict(checks),
    "total_assertions": sum(checks.values()),
    "max_exact_potential": {"value": str(max_potential[0]), "p_q": max_potential[1]},
    "max_full_profile_abs_error": {"value": mp.nstr(max_floor[0], 50), "p_q": max_floor[1]},
    "max_log_profile_abs_error": {"value": mp.nstr(max_log[0], 50), "p_q": max_log[1]},
    "analytic_bounds": {"full_profile": "pi^2/24", "log_profile": "5/6+pi^2/24 < 5/4"},
    "evidence_boundary": "Finite exact arithmetic and high-precision fixtures; no actual-root acquisition, physical-supplier validation, or Lean/kernel acceptance.",
}
Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
