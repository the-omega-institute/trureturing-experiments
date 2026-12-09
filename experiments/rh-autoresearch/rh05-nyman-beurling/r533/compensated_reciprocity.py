"""Certified finite checks of compensated BBLS pullback and smoothing bounds.

The literal Bernoulli series is enclosed by rational-residue Hurwitz sums.
Independent finite-cell integration checks the reciprocal smoothing kernel.
These are supporting calculations, not Lean or physical-root certificates.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import floor, gcd
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(30000)
ctx.prec = 192
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def b(x):
    x = F(x)
    v = x-floor(x)
    return v*v-v+F(1, 6)


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


@lru_cache(None)
def phi(x):
    x = F(x) % 1
    q = x.denominator
    return sum((ball(b(r*x))*arb(2).zeta(ball(F(r, q)))
                for r in range(1, q+1)), arb(0))/q**2


def intercept_tail(p, q, n, m):
    return sum((ball(b(F(p*(m+r), q))-b(F(p*(m+r)+n, q)))
                * arb(2).zeta(ball(F(m+r, q)))
                for r in range(1, q+1)), arb(0))/q**2


def vassiounine(p, q):
    return sum((ball(F((k*p) % q, q))
                * (arb.pi()*k/q).cot() for k in range(1, q)), arb(0))


def smooth_head(r, h, terms, stop):
    """2/delta is deliberately excluded; h=c*delta may be negative."""
    total = arb(0)
    cells = 0
    for j in range(1, terms+1):
        u, c = j*r, j*h
        lo, hi = sorted((u+c, u+c*stop))
        nodes = [F(1), stop]
        for k in range(floor(lo)-1, floor(hi)+2):
            y = (k-u)/c
            if 1 < y < stop:
                nodes.append(y)
        nodes = sorted(set(nodes))
        for left, right in zip(nodes, nodes[1:]):
            mid = (left+right)/2
            v = u-floor(u+c*mid)
            d2, d1, d0 = c*c, c*(2*v-1), v*v-v+F(1, 6)
            value = -ball(d2)*ball(right/left).log()
            value += ball((3*d2-d1)*(1/left-1/right))
            value += ball((3*d1-d0)/2*(left**-2-right**-2))
            value += ball(d0*(left**-3-right**-3))
            total += value/(j*j)
            for x in [(2*left+right)/3, (left+2*right)/3]:
                check(b(u+c*x) == d2*x*x+d1*x+d0,
                      'literal_quadratic_source_on_cell')
                w = (3-x)/x**4
                expected = (-d2/x+(3*d2-d1)/x**2
                            +(3*d1-d0)/x**3+3*d0/x**4)
                check(w*b(u+c*x) == expected,
                      'exact_smoothing_integrand_polynomial')
            cells += 1
    return total, cells


def fixture(a, q, n, delta, c, terms=64, stop=F(12)):
    t, sign = abs(c), 1 if c > 0 else -1
    p = pow(a, -1, q) if q > 1 else 0
    p_signed = sign*p
    omega, tau = F(p_signed, q), 1/(q*q*t*delta)
    xi, factor = omega+tau, q**3*delta**2*t**3
    m = floor(q*t*n*delta)
    prefix = sum(((b(j*xi)-b(j*omega))/j**2
                  for j in range(1, m+1)), F(0))
    literal = ball(factor)*(phi(xi)-sum((ball(b(j*xi))/(j*j)
                                  for j in range(1, m+1)), arb(0))
                      -sum((ball(b(F(p_signed*(m+r)+n, q)))
                            * arb(2).zeta(ball(F(m+r, q)))
                            for r in range(1, q+1)), arb(0))/q**2)
    raw_prefix = sum(((b(j*xi)-b(j*omega+F(n, q)))/j**2
                      for j in range(1, m+1)), F(0))
    compensation = intercept_tail(p_signed, q, n, m)
    raw = ball(factor)*(phi(xi)-phi(omega)
                  +intercept_tail(p_signed, q, n, 0)-ball(raw_prefix))
    reduced = ball(factor)*(phi(xi)-phi(omega)-ball(prefix)+compensation)
    check(raw.overlaps(literal), 'complete_atom_vs_unreduced_compensation')
    check(reduced.overlaps(literal), 'complete_atom_vs_compensated_increment_prefix')
    check(factor*(q*tau)**3 == 1/delta, 'exact_reciprocal_cubic_coefficient')
    head, cells = smooth_head(F(a, q), c*delta, terms, stop)
    smooth = 2*head/ball(delta)
    polynomial = ball(delta*t*t)*(-ball(t*delta).log()
                 +arb.pi()*vassiounine(p_signed, q)
                 +(2*arb.pi()).log()-arb.const_euler()-1)-ball(F(t, 2*q))
    predicted = phi(F(a, q)+c*delta)/ball(delta)-smooth+polynomial
    predicted += ball(factor)*(compensation-ball(prefix))
    # Source-series integration by parts, with the periodic B3 primitive.
    source_radius = 57/(512*arb(3).sqrt()*ball(t*delta**2*terms**2))
    # Full finite-source tail beyond stop, bounded by zeta(2)/6.
    direct_integration_radius = arb(2).zeta()/(3*ball(delta)) * ball(F(1, 2*stop**2)-1/stop**3)
    primitive_integration_radius = (arb(3).zeta()/(9*arb(3).sqrt()*ball(t*delta**2))
                                    * ball((stop-3)/stop**4))
    integration_radius = min(direct_integration_radius, primitive_integration_radius)
    radius = source_radius+integration_radius
    check((predicted+arb(0, radius)).contains(literal),
          'BBLS_pullback_inside_independent_finite_cell_enclosure')
    check(radius < ball(F(1, 20)), 'finite_cell_enclosure_width_below_one_twentieth')
    return {'a': a, 'q': q, 'N': n, 'delta': str(delta), 'c': str(c),
            'M': m, 'source_terms': terms, 'stop': str(stop), 'cells': cells,
            'literal_atom': literal.str(28), 'predicted_center': predicted.str(28),
            'source_series_radius': source_radius.str(16),
            'direct_integration_tail_radius': direct_integration_radius.str(16),
            'primitive_integration_tail_radius': primitive_integration_radius.str(16),
            'integration_tail_radius': integration_radius.str(16),
            'total_radius': radius.str(16)}


def intercept_checks():
    for q in range(1, 18):
        for p in range(q):
            if gcd(p, q) != 1:
                continue
            for n in [0, 1, q//2, q, q+1]:
                values = [b(F(p*j, q))-b(F(p*j+n, q))
                          for j in range(1, q+1)]
                check(sum(values) == 0, 'exact_intercept_zero_mean')
                prefixes = [F(0)]
                for v in values:
                    prefixes.append(prefixes[-1]+v)
                spread = max(prefixes)-min(prefixes)
                check(spread <= F(q, 8), 'exact_periodic_prefix_range')
                for m in [0, 1, q-1, q+2]:
                    value = intercept_tail(p, q, n, m)
                    bound = spread/F((m+1)**2)
                    check(abs(value) < ball(bound)+arb('1e-45'),
                          'complete_Hurwitz_intercept_tail_inside_Abel_bound')
                    if n % q == 0:
                        check(value.contains(0) and spread == 0,
                              'divisible_intercept_vanishes')


def primitive_checks():
    for k in range(1, 1000):
        x = F(k, 1000)
        B3 = x**3-F(3, 2)*x*x+F(1, 2)*x
        check(B3*B3 <= F(1, 432), 'exact_Bernoulli_three_supremum_squared')
        check(3*x*x-3*x+F(1, 2) == 3*b(x),
              'exact_Bernoulli_primitive_derivative')
    check(F(14, 27)+F(1, 54) == F(29, 54), 'kernel_absolute_integral')
    check(2+2*F(1, 256) == F(257, 128), 'kernel_derivative_total_variation')
    check(2*(2+F(257, 128))/36 == F(57, 256),
          'smoothing_tail_constant_before_cube_sum')


def decade(x):
    k = len(str(x.numerator))-len(str(x.denominator))
    return k-(x < F(10)**k)


def physical_diagnostic():
    source = HERE.parent/'r529/review/scale_review.json'
    data = json.loads(source.read_text())
    a, q = map(int, data['minimum_fraction'])
    delta = F(*map(int, data['physical_phase_width']))
    t = F(1, 2)
    tau = 1/(q*q*t*delta)
    n = -(-delta.denominator//(2*delta.numerator))
    m = floor(q*t*n*delta)
    # Coarse rational bounds, using 1/sqrt(3)<=1.
    target = F(1, 2*q*q)
    new_square_requirement = F(57, 512*t*delta**2)/target
    old_requirement = F(29, 162*delta)/target
    check(0 < tau < F(1, 2), 'saved_physical_nearest_integer_is_zero')
    return {'scope': 'box-width diagnostic, not an acquired physical endpoint pair',
            'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
            'q_digits': len(str(q)), 'delta_decade': decade(delta),
            'q_squared_delta': ball(q*q*delta).str(50), 'tau': ball(tau).str(50),
            'prefix_M_decade': decade(F(m)),
            'target_radius_decade': decade(target),
            'coarse_quadratic_source_requirement_K_squared_decade': decade(new_square_requirement),
            'coarse_linear_source_requirement_K_decade': decade(old_requirement)}


def main():
    primitive_checks()
    intercept_checks()
    fixtures = [(0, 1, 3, F(1, 4), F(1)),
                (0, 1, 3, F(1, 4), F(-1)),
                (1, 2, 2, F(1, 4), F(1)),
                (1, 2, 5, F(1, 4), F(-1)),
                (2, 5, 1, F(1, 4), F(1)),
                (2, 5, 7, F(1, 4), F(-1)),
                (3, 7, 5, F(1, 6), F(1, 2)),
                (3, 7, 9, F(1, 6), F(-1, 2))]
    rows = [fixture(*args) for args in fixtures]
    result = {'scope': 'written-mathematics checks, not Lean or root acquisition',
              'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values()),
              'fixtures': rows, 'physical_diagnostic': physical_diagnostic()}
    result['total_assertions'] = sum(COUNTS.values())
    result['assertions'] = dict(COUNTS)
    (HERE/'compensated_reciprocity.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
