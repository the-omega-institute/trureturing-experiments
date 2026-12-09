"""Complete paired Bernoulli drift and correlated endpoint transport.

Directed and exact finite supporting checks for written estimates.  The
polynomial smooth controls below are algebra tests, not original Nyman roots.
Requires Python >= 3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import json
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
checks = Counter()


def ck(test, label):
    assert test, label
    checks[label] += 1


def a(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def frac(x):
    return x - x.numerator // x.denominator


def b(x):
    x = frac(Q(x))
    return x*x-x+Q(1, 6)


def phi(x):
    """Complete rational value by the symmetric reflection identity."""
    x = Q(x)
    p, q = x.numerator, x.denominator
    return arb.pi()**2 * (arb(1)/(36*q*q) + sum(
        (a(b(Q(p*r, q))) / (arb.pi()*r/q).sin()**2
         for r in range(1, q)), arb(0))/(2*q*q))


def drift(p, P, q):
    return arb.pi()/q * sum((
        a(frac(Q(p*r, q))-frac(Q(P*r, q))) *
        (arb.pi()*r/q).cot() for r in range(1, q)), arb(0))


def ell(t):
    return arb(0) if not t else a(t)*(1/a(t)).log()


def omega(t):
    return arb(0) if not t else ell(t)+3*a(t)/2


def physical_P(y):
    y = a(y)
    v = (1000*y+1)/(2001*y+2)
    w = arb(1000)/2001
    c = lambda z: (z.sqrt()+1/z.sqrt())/2
    return (c(w)-c(v))*2*((1000*y+1)*(2001*y+2))**arb('1.5')


def main():
    start = time.monotonic()
    # Literal residue blocks include every residue, not just the units.
    for q in range(2, 23):
        units = [r for r in range(1, q) if gcd(r, q) == 1]
        for p in units:
            for P in units:
                for t in [Q(0), Q(-1, 7), Q(1, 2), Q(8, 5)]:
                    ck(sum((b(Q(p*r, q)+t)-b(Q(P*r, q)+t)
                        for r in range(1, q+1)), Q(0)) == 0,
                        'exact_full_residue_block_cancellation')
                h = Q(1, 3*q*q)
                M = 3*q
                for sgn in (-1, 1):
                    head = sum(((b(Q(n*p, q)+n*sgn*h)-
                        b(Q(n*P, q)+n*sgn*h)-b(Q(n*p, q))+
                        b(Q(n*P, q)))/n**2 for n in range(1, M+1)), Q(0))
                    lin = sgn*h*sum((2*(frac(Q(n*p, q))-
                        frac(Q(n*P, q)))/n for n in range(1, M+1)), Q(0))
                    ck(head == lin, 'exact_no_crossing_head_both_sides')
    # Complete values independently normalize against Hurwitz grouping.
    samples = []
    for q, p, P in [(3, 1, 2), (4, 1, 3), (5, 1, 2),
                    (7, 2, 3), (8, 1, 3), (9, 2, 4)]:
        for num in (p, P):
            val = sum((a(b(Q(num*r, q)))*arb(2).zeta(arb(r)/q)
                for r in range(1, q+1)), arb(0))/(q*q)
            ck(phi(Q(num, q)).overlaps(val), 'complete_hurwitz_normalization')
        d = drift(p, P, q)
        for m in (2, 5):
            for sgn in (-1, 1):
                h = Q(sgn, m*q*q)
                rem = phi(Q(p, q)+h)-phi(Q(P, q)+h)-phi(Q(p, q))+phi(Q(P, q))-d*a(h)
                bound = 28*q*q*a(h*h)
                ck(abs(rem) < bound, 'complete_local_paired_quadratic_remainder')
                samples.append({'q': q, 'p': p, 'P': P, 'h': str(h),
                    'error_over_q_squared_h_squared': str(abs(rem)/(q*q*a(h*h)))})
    # Both original equations can cancel the weight-change residual.  These
    # controls leave that residual explicit and use an untuned smooth S.
    for q, p, P in [(3, 1, 2), (5, 1, 2), (7, 2, 3)]:
        r1, r2 = 1+Q(p, q), 1+Q(P, q)
        delta = r2-r1
        W = physical_P(r2)/physical_P(r1)
        R = W-1
        ck(R > 0, 'literal_physical_weight_order')
        d = drift(p, P, q)
        cq = 2*arb(q).log()+arb(17)/4
        for sgn in (-1, 1):
            h = Q(sgn, 3*q*q)
            for e in [Q(0), h/3, -2*h]:
                x1, x2 = r1+h, r2+h+e
                Y = arb(40)
                S = lambda t: Y*a(t)+7*a(t).sin()
                F = lambda t: S(t)-phi(t)
                D0 = (W*F(r1)-F(r2))/a(delta)
                residual = W*F(x1)-F(x2)
                left = (a(delta)*D0-residual+Y*(R*a(h)-a(e))+
                    R*ell(abs(h))/q-d*a(h))
                right = (14*(W*a(abs(h))+a(abs(h+e)))+R*cq*a(abs(h))+
                    28*q*q*a(h*h)+omega(abs(e)))
                ck(abs(left) < right, 'fixed_weight_full_two_offset_algebra_control')
                if not e:
                    ck(x2-x1 == delta, 'common_offset_forces_exact_rational_gap')
    # Grid radius versus actual-gap allocation; the constants are exact.
    for q in range(3, 130):
        units = [p for p in range(1, q) if gcd(p, q) == 1]
        for p, P in zip(units, units[1:]):
            delta = Q(P-p, q)
            radius = Q(1, 2*q*q)
            ck(radius <= delta*delta/2, 'same_reduced_denominator_squared_gap_domain')
            if q & (q-1) == 0:
                ck(radius <= delta*delta/8, 'dyadic_unit_squared_gap_domain')
        if q % 2:
            ck(Q(1, 2*q*q) == Q(1, q)**2/2, 'sharp_odd_grid_example')
    for A in [100, 1000, 10000]:
        for Y in [Q(1), Q(A, 3), Q(A-16)]:
            theta = Y/(128*A)
            ratio_bound = 67*arb(A)*(-arb(A)).exp()/a(Y)
            ck(ratio_bound < (-arb(A)/2).exp(), 'cusp_tolerance_exponentially_stricter')
            ck(theta <= Q(1, 128), 'same_relative_tolerance_as_original_allocation')
    result = {'assertions': sum(checks.values()), 'by_label': dict(checks),
        'precision_bits': ctx.prec, 'seconds': time.monotonic()-start,
        'complete_pair_controls': samples,
        'scope': 'Supporting complete-source and exact arithmetic controls only; no Lean, original roots, endpoint containment or exclusion.'}
    (HERE/'common_grid_transport.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'complete_pair_controls'}))


if __name__ == '__main__':
    main()
