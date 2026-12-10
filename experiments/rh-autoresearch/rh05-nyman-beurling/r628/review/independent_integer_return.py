"""Independent exact controls and bounded complete-operator evaluations.

The defining source is Phi(x)=sum B2({nx})/n^2. No owner-round output,
oracle answer, physical realization, or Lean acceptance is used here.
The fitted pair below chooses its own level and slope; it is not a pair
at the original fixed M and lambda.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(p, label):
    assert p, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def phi_finite(x, nmax):
    return sum((((n*x % 1)**2 - (n*x % 1) + Q(1, 6))/n**2
                for n in range(1, nmax+1)), Q(0))


def exact_controls():
    # The constant source, including -zeta(2)/24, is annihilated.
    for t in [Q(1, 10), Q(1, 5), Q(2, 9)]:
        check(t**3 - 6*t**3/3 + 2*t*t**2/2 == 0,
              'constant_annihilated')
        for power in range(9):
            original = t**(power+3)*(1-Q(6, power+3)+Q(2, power+2))
            r = 1/t
            transported = (r**(-power-3) - Q(6, power+3)*r**(-power-3)
                           + Q(2, power+2)*r**(-power-3))
            check(original == transported, 'exact_power_transport')
    for nmax in [1, 2, 7, 16]:
        for k in range(4, 12):
            for u in [Q(0), Q(1, 11), Q(1, 3), Q(1, 2), Q(10, 11), Q(1)]:
                check(phi_finite(k+u, nmax) == phi_finite(u, nmax),
                      'integer_cell_and_endpoint_identity')
        # The one-sided derivative jump is -2 sum_{n*x integral} 1/n.
        knots = {Q(j, n) for n in range(1, nmax+1) for j in range(n+1)}
        for x in knots:
            left = right = Q(0)
            for n in range(1, nmax+1):
                u = n*x % 1
                left += (2*u-1)/n if u else Q(1, n)
                right += (2*u-1)/n
            target = -2*sum((Q(1, n) for n in range(1, nmax+1)
                             if (n*x).denominator == 1), Q(0))
            check(right-left == target, 'all_rational_derivative_jumps')
    r = sp.symbols('r', positive=True)
    p, j3, j4 = [sp.Function(s)(r) for s in ['P', 'J3', 'J4']]
    operator = p/r**2 - 6*r*j4 + 2*j3
    derivatives = {sp.diff(j3, r): -p/r**3,
                   sp.diff(j4, r): -p/r**4,
                   sp.diff(j3, r, 2): -sp.diff(p, r)/r**3+3*p/r**4,
                   sp.diff(j4, r, 2): -sp.diff(p, r)/r**4+4*p/r**5}
    check(sp.simplify(sp.diff(operator, r, 2).subs(derivatives)
                      - sp.diff(p, r, 2)/r**2) == 0,
          'complete_operator_second_derivative')


def primitive(r, aa, dd, power):
    if power == 3:
        return r.log()-aa/r-dd/(2*r**2)
    assert power == 4
    return -1/r-aa/(2*r**2)-dd/(3*r**3)


def bounded_j(beta, theta, power, nmax, cutoff):
    """Integrate each polynomial piece by Arb; retain the full infinite tail.

    At integral cutoff L the finite source has a nonnegative periodic
    second primitive K_N<=zeta(4)/192, so its remaining J_p lies in
    [0,p*zeta(4)/(192*(L-theta)^(p+1))].
    """
    assert cutoff.denominator == 1 and cutoff > beta
    total = arb(0)
    for n in range(1, nmax+1):
        start = (n*beta).numerator//(n*beta).denominator
        for j in range(start, n*cutoff.numerator):
            low, high = max(beta, Q(j, n)), Q(j+1, n)
            aa = ball(2*theta-Q(2*j+1, n))
            dd = ball(theta**2-Q(2*j+1, n)*theta
                      + Q(6*j*j+6*j+1, 6*n*n))
            lo, hi = ball(low-theta), ball(high-theta)
            total += primitive(hi, aa, dd, power)-primitive(lo, aa, dd, power)
    upper = power*arb(4).zeta()/(192*ball(cutoff-theta)**(power+1))
    total += arb(upper.upper()/2, upper.upper()/2)
    return total


def bounded_r(beta, theta, nmax, cutoff):
    r = ball(beta-theta)
    j3 = bounded_j(beta, theta, 3, nmax, cutoff)
    j4 = bounded_j(beta, theta, 4, nmax, cutoff)
    out = ball(phi_finite(beta, nmax))/r**3-6*j4+2*j3/r
    # The omitted n-tail can be centered by its B2-range midpoint.
    # Its centered norm is <=1/(8N), and R has norm <=4*t^3.
    radius = (1/(2*nmax*r**3)).upper()
    return out+arb(0, radius)


def h(t, b):
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    return t*(c-t.log())+t*t/(2*b)


def complete_fitted_pair():
    # Coprime (q,B)=(1,7), theta=1/7; both roots are in the required strip.
    theta, b = Q(1, 7), 7
    beta_a, beta_b = Q('5.02'), Q('5.01')
    a0, b0 = 1/(beta_a-theta), 1/(beta_b-theta)
    a, bb = ball(a0), ball(b0)
    nmax, cutoff = 128, Q(24)
    ra = bounded_r(beta_a, theta, nmax, cutoff)
    rb = bounded_r(beta_b, theta, nmax, cutoff)
    lam = (rb-ra-h(bb, b)+h(a, b))/(bb-a)
    m = ra-h(a, b)-lam*a
    check(Q('0.0879') < a0 < b0 < Q('0.2219'), 'fitted_pair_root_strip')
    # These residual enclosures contain zero by the exact definitions of M,lambda.
    za = m+lam*a+h(a, b)-ra
    zb = m+lam*bb+h(bb, b)-rb
    check(za.contains(0) and zb.contains(0), 'two_complete_equations_enclosed')
    # Exact divided-equation identity, with e=0; every integral remains present.
    ga, gb = ra/a, rb/bb
    identity = (ga-gb)/ball(beta_a-beta_b)-m
    identity -= (ball(beta_a-theta)/ball(beta_b-theta)).log()/ball(beta_a-beta_b)
    identity += a*bb/(2*b)
    check(identity.contains(0), 'common_level_secant_complete_operator')
    # Complete integer-point sign bounds from the nonnegative primitive.
    r5 = ball(5-theta)
    lo = arb(2).zeta()/(6*r5**2)-arb(4).zeta()/(8*r5**4)
    hi = arb(2).zeta()/(6*r5**2)+arb(4).zeta()/(32*r5**4)
    check(lo > 0 and hi > lo, 'whole_operator_integer_sign_bounds')
    return {'theta': str(theta), 'B': b, 'a': str(a0), 'b': str(b0),
            'beta_a': str(beta_a), 'beta_b': str(beta_b),
            'complete_source_M_enclosure': m.str(30, more=True),
            'complete_source_lambda_enclosure': lam.str(30, more=True),
            'lambda_certified_positive': bool(lam > 0),
            'M_certified_negative': bool(m < 0),
            'integer_complete_G_lower': lo.str(30, more=True),
            'integer_complete_G_upper': hi.str(30, more=True),
            'n_cutoff': nmax, 'beta_integration_cutoff': str(cutoff),
            'infinite_beta_tail_retained': True,
            'infinite_n_tail_retained': True,
            'original_fixed_level_used': False,
            'original_root_pair_constructed': False,
            'original_root_pair_excluded': False,
            'physical_realization_verified': False,
            'Lean_acceptance_claimed': False}


if __name__ == '__main__':
    exact_controls()
    result = complete_fitted_pair()
    result['input_head'] = '700398bbdd5ea6cbbb801fd5186c0d3f0d4350d8'
    result['assertions'] = dict(COUNTS)
    result['total_assertions'] = sum(COUNTS.values())
    (HERE/'independent_integer_return.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
