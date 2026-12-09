"""Exact joint-source identities and directed complete Bernoulli cusp fixtures.

Finite diagnostics for written mathematics; no original physical root or Lean
acceptance. The complete rational source is regrouped by Hurwitz zeta, with
every infinite term retained. No finite-source extrapolation is used.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, gcd
from pathlib import Path
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 192
COUNTS = Counter()


def check(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(t):
    t = F(t)
    return arb(t.numerator)/t.denominator


def b(t):
    t = F(t) % 1
    return t*t-t+F(1, 6)


def head(t, n):
    return sum((b(k*t)/(k*k) for k in range(1, n+1)), F(0))


def J(value, r, x, z):
    h, delta = x-r, z-x
    return delta*(value(x)-value(r))-h*(value(z)-value(x))


def finite_tests():
    for n in [1, 2, 5, 11]:
        for r in [F(-1), F(-2, 5), F(0), F(1, 3)]:
            for h in [F(1, 7), F(1, 2), F(5, 4)]:
                for delta in [F(1, 13), F(1, 4), F(3, 2)]:
                    x, z = r+h, r+h+delta
                    source = lambda t: head(t, n)
                    walls = F(0)
                    for k in range(1, n+1):
                        for j in range(floor(k*r)+1, ceil(k*z)):
                            t = F(j, k)
                            tent = delta*(t-r) if t <= x else h*(z-t)
                            walls += 2*tent/k
                    check(J(source, r, x, z) == -n*h*delta*(h+delta)+walls,
                          'finite_joint_Peano_tent_including_internal_walls')
                    S = lambda t: t**3-2*t*t+3*t+F(2, 7)
                    # A finite source tests the exact algebra, not the full tail.
                    full = lambda t: head(t, n+7)
                    tail = lambda t: full(t)-source(t)
                    fun = lambda t: S(t)-full(t)
                    cs = -J(S, r, x, z)/delta
                    bn = cs+J(source, r, x, z)/delta
                    dn = (tail(z)-tail(x))/delta
                    residual = fun(r)-bn+h*dn
                    check(residual == (1+h/delta)*fun(x)-h/delta*fun(z)
                          +tail(x)-tail(r), 'same_source_exact_residual_identity')

    for q in range(1, 21):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            c = [2*(F(a*k, q) % 1)-1+int(k % q == 0)
                 for k in range(1, q+1)]
            check(sum(c) == 0, 'centered_rational_period_zero_mean')
            for k in [1, 2, 5]:
                eta = F(1, 2*q*q*k)
                m = floor(1/(q*eta))
                harmonic = sum((F(1, j) for j in range(1, m//q+1)), F(0))
                saw = sum(((2*(F(a*j, q) % 1)-1)/j
                           for j in range(1, m+1)), F(0))
                ac = sum((c[(j-1) % q]/j for j in range(1, m+1)), F(0))
                check(saw == -harmonic/q+ac, 'exact_rational_harmonic_cusp_head')
                check(head(F(a, q)+eta, m)-head(F(a, q), m)
                      == eta*saw+m*eta*eta, 'cusp_head_has_no_unpaid_crossing')
                hq = sum((F(1, j) for j in range(1, q+1)), F(0))
                check(abs(ac) <= hq+F(1, 4), 'complete_centered_harmonic_bound')


@lru_cache(None)
def weights(q):
    return tuple(arb(2).zeta(ball(F(j, q)))/(q*q) for j in range(1, q+1))


@lru_cache(None)
def phi(t):
    t = F(t) % 1
    q = t.denominator
    return sum((ball(b(j*t))*w for j, w in enumerate(weights(q), 1)), arb(0))


def complete_tests():
    rows = []
    p0 = phi(F(0))
    check((p0-arb.pi()**2/36).contains(0), 'complete_integer_source_normalization')
    for s in [128, 512, 2048, 8192]:
        eta = F(1, s)
        log = arb(s).log()
        shift0 = phi(eta)-p0
        check(abs(shift0+ball(eta)*log) < 2*ball(eta), 'complete_integer_cusp_bound')
        for q in [2, 4, 8]:
            delta, n = F(1, q), q//2
            x, z, r = eta, delta+eta, F(-1)
            h = x-r
            shiftq = phi(z)-phi(delta)
            cq = 2*arb(q).log()+arb(17)/4
            check(abs(shiftq+ball(eta/q)*log) < ball(eta)*cq,
                  'complete_rational_cusp_explicit_bound')
            j0 = -phi(delta)+p0
            j1 = ball(delta)*(phi(x)-p0)-ball(h)*(phi(z)-phi(x))
            dj = j1-j0
            check(abs(dj+ball(eta)*log) < ball(eta)*(4*arb(q).log()+14),
                  'complete_joint_determinant_cusp_bound')
            # S=0 fixture. A0 and Aeta are the literal R0-B_N+h D_N;
            # this S is an arithmetic diagnostic, never the physical source.
            a0 = -p0-ball(head(F(0), n)-head(r, n))+(phi(delta)-p0)/ball(delta)
            a1 = -p0-ball(head(x, n)-head(r, n))+ball(h/delta)*(phi(z)-phi(x))
            da = a1-a0
            expected = ball(q-1)*ball(eta)*log
            # Finite heads contribute only a linear error; explicit same-source
            # identity bounds it after retaining the integer-tail correction.
            hn = sum((F(1, j) for j in range(1, n+1)), F(0))
            err = ball(eta)*(q*(4*arb(q).log()+14)+2+ball(hn))
            check(abs(da-expected) < err, 'literal_normalized_residual_cusp_bound')
            check(da > 0, 'complete_correlated_residual_increases')
            check(dj < 0, 'complete_correlated_determinant_decreases')
            rows.append({'q': q, 'N': n, 'eta': str(eta),
                         'J_ratio': (dj/(ball(eta)*log)).str(30),
                         'A_ratio': (da/(ball(eta)*log)).str(30),
                         'asymptotic_J_ratio': -1,
                         'asymptotic_A_ratio': q-1})
    # Independent uniform modulus application, complete rational source.
    for t in [F(0), F(1, 2), F(1, 3), F(-2, 5)]:
        for eta in [F(1, 128), F(1, 512)]:
            omega = ball(eta)*(2+(1/(4*ball(eta))).log())
            check(abs(phi(t+eta)-phi(t)) < omega, 'complete_global_log_modulus')
    return rows


def main():
    finite_tests()
    rows = complete_tests()
    result = {'scope': 'exact finite identities and directed complete rational source; no physical roots or Lean acceptance',
              'supporting_assertions': sum(COUNTS.values()), 'counts': dict(COUNTS),
              'fixtures': rows, 'arithmetic_precision_bits': ctx.prec}
    (Path(__file__).parent/'joint_conditioning.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'assertions': sum(COUNTS.values()), 'fixtures': len(rows)}))


if __name__ == '__main__':
    main()
