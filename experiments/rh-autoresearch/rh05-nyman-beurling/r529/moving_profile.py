"""Complete Bernoulli-tail profile and cutoff certificates.

Exact finite arithmetic and Arb enclosures support written analytic
statements. This is not Lean acceptance or a physical root computation.
"""

from collections import Counter
from fractions import Fraction as F
import json
import math
from pathlib import Path
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
COUNTS = Counter()


def check(value, name):
    assert value, name
    COUNTS[name] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def fract(x):
    return x - x.numerator // x.denominator


def b(x):
    u = fract(x)
    return u*u-u+F(1, 6)


def primitive(x):
    u = fract(x)
    return (u**3-F(3, 2)*u*u+u/2)/3


def second_primitive(x):
    u = fract(x)
    return (u**4-2*u**3+u*u-F(1, 30))/12


def b_integral(left, right):
    """Exact-cell antiderivatives enclosed by Arb; finite interval only."""
    total = arb(0)
    a = left
    while a < right:
        k = a.numerator // a.denominator
        z = min(F(k+1), right)
        c = F(k*k+k)+F(1, 6)
        total += ball(z-a)-(2*k+1)*(ball(z)/ball(a)).log()
        total += ball(c)*(1/ball(a)-1/ball(z))
        a = z
    return total


def bernoulli_integral_tail(t):
    """Integral_t^infinity b(u)/u^2 via finite cell + log-Gamma."""
    assert t > 0
    m = math.ceil(t)
    a = arb(m)
    whole = (1/(6*a)+(2*arb.pi()).log()-2*a
             +(2*a-1)*a.log()-2*a.lgamma())
    return b_integral(t, F(m))+whole


def profile(q, theta):
    lower = F(q, 2)
    def term(alpha):
        if not alpha:
            return 1/(6*ball(lower))
        return ball(abs(alpha))*bernoulli_integral_tail(abs(alpha)*lower)
    return (term(theta+1)-term(theta))/q


def leading(q, theta):
    return F(4, q**3)*(primitive(theta*q/2)/theta
                      -primitive((theta+1)*q/2)/(theta+1))


def profile_tests():
    rows = []
    for q in range(1, 81):
        for theta in [F(-7, 3), F(-1), F(-3, 4), F(-1, 2),
                      F(-1, 4), F(0), F(1, 5), F(1), F(3, 2)]:
            value = profile(q, theta)
            check(abs(value) < ball(F(1, 2*q*q)), 'global_profile_range_bound')
            check((value+profile(q, -1-theta)).contains(0), 'profile_reflection')
            if theta == -F(1, 2):
                check(value.contains(0), 'exact_midpoint_zero')
            if theta not in (F(0), F(-1)):
                first = (2*arb(3).sqrt()/(27*q**3)
                         *ball(1/abs(theta)+1/abs(theta+1)))
                radius = F(4, 45*q**4)*(1/theta**2+1/(theta+1)**2)
                check(abs(value) < first, 'nonexceptional_q_cubed_envelope')
                check(abs(value-ball(leading(q, theta))) < ball(radius),
                      'signed_boundary_profile_with_complete_remainder')
            if theta == 0:
                check(value < 0, 'rational_endpoint_negative_sign')
                check(abs(value+ball(F(1, 3*q*q)))
                      < arb(3).sqrt()/(27*q**3), 'exceptional_q_squared_center')
        if q % 2 == 0 and q >= 10:
            plus = F(1)+F(1, 2*q)
            minus = F(1)+F(3, 2*q)
            pos, neg = profile(q, plus), profile(q, minus)
            check(pos > ball(F(1, 180*q**3)), 'positive_moving_profile')
            check(neg < -ball(F(1, 180*q**3)), 'negative_moving_profile')
            check(leading(q, plus) == F(1, 16*q**3)/plus/(plus+1),
                  'positive_quarter_phase_leading_term')
            check(leading(q, minus) == -F(1, 16*q**3)/minus/(minus+1),
                  'negative_quarter_phase_leading_term')
            rows.append({'q': q, 'theta_plus': str(plus), 'theta_minus': str(minus),
                         'I_plus': pos.str(28), 'I_minus': neg.str(28)})

    # Recompute complete integral enclosures without log-Gamma at selected
    # endpoints. The remaining infinite integral is bounded using its
    # periodic primitive, not discarded.
    m = arb(3).sqrt()/108
    for t in [F(1, 4), F(1, 2), F(1), F(5, 4), F(21, 4),
              F(23, 4), F(103, 4), F(105, 4)]:
        stop = F(math.ceil(t)+128)
        finite = b_integral(t, stop)
        remainder = 2*m/ball(stop**2)
        check(abs(bernoulli_integral_tail(t)-finite) < remainder,
              'gamma_tail_vs_finite_cells_with_infinite_remainder')
    return rows


def original_cutoff_tests():
    rows = []
    for q in range(1, 8):
        a = 1 if q > 1 else 0
        check(math.gcd(a, q) == 1, 'reduced_fixture')
        for n in [4, 12, 32]:
            for delta in [F(1, 2*n), F(1, 2*n-1)]:
                check(math.ceil(1/(2*delta)) == n, 'literal_original_cutoff')
                start = n*delta
                check(F(1, 2) <= start < F(1, 2)+delta,
                      'rectangle_lower_endpoint_range')
                for theta in [F(-1), F(-1, 2), F(0), F(1, 3), F(5, 4)]:
                    x = F(a, q)+theta*delta
                    stop = 64*n
                    finite = sum(((b(j*(x+delta))-b(j*x))/(j*j*delta)
                                  for j in range(n+1, stop+1)), F(0))
                    radius = F(1, 4*stop)/delta
                    variation = 2*(abs(theta)+abs(theta+1))+1
                    analytic = delta*(q*variation+F(1, q*q))
                    value = profile(q, theta)
                    check(abs(ball(finite)-value)+ball(radius) < ball(analytic),
                          'complete_literal_tail_inside_original_cutoff_bound')
                    if len(rows) < 12:
                        rows.append({'q': q, 'N': n, 'delta': str(delta),
                                     'theta': str(theta), 'finite_secant': str(finite),
                                     'entire_uncomputed_tail_radius': str(radius),
                                     'profile': value.str(25),
                                     'original_cutoff_radius': str(analytic)})
    return rows


def covering_tests():
    for q in range(1, 200):
        for theta in [F(-2), F(-1), F(-1, 2), F(0), F(1), F(3)]:
            v = 2*(abs(theta)+abs(theta+1))+1
            check(v >= 3, 'variation_floor')
            for delta in [F(1, 12*q**3), F(1, 6*q**3), F(1, 3*q**3)]:
                if delta*q*v < F(1, 2*q*q):
                    check(6*q**3*delta < 1, 'strict_resolution_necessary_condition')
    # Count numerator coverage directly, including nonreduced rationals;
    # this overcounts and therefore remains an admissible upper bound.
    for width in [F(1, 10), F(1, 1000)]:
        lo = F(2, 7)
        for t in [F(1), F(3)]:
            for delta in [F(1, 100), F(1, 10**4), F(1, 10**8)]:
                qmax = 0
                while 6*(qmax+1)**3*delta <= 1:
                    qmax += 1
                actual = 0
                for q in range(1, qmax+1):
                    left = (lo-t*delta)*q
                    right = (lo+width+t*delta)*q
                    actual += max(0, math.floor(right)-math.ceil(left)+1)
                count_bound = ((width+2*t*delta)*qmax*(qmax+1)/2+qmax)
                check(actual <= count_bound, 'finite_rational_cover_count')
    return {'certifiable_profile_requires': '6*q^3*delta < 1',
            'cover_measure_upper':
                '2*T*delta*((W+2*T*delta)*Q*(Q+1)/2+Q)',
            'limit_at_fixed_T_W': '0', 'actual_root_exclusion_claimed': False}


def main():
    profiles = profile_tests()
    cutoffs = original_cutoff_tests()
    cover = covering_tests()
    result = {'scope': 'supporting arithmetic for written mathematics; not Lean',
              'counts': dict(COUNTS), 'assertions': sum(COUNTS.values()),
              'signed_profile_rows': profiles, 'complete_tail_rows': cutoffs,
              'covering_statement': cover, 'physical_roots_verified': False,
              'original_physical_suppliers_compiled': False, 'metric_delta': 0}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'counts': result['counts'], 'assertions': result['assertions']}, indent=2))


if __name__ == '__main__':
    main()
