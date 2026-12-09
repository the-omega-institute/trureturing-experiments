"""Finite certificates for the literal shared Bernoulli tail.

Exact rational finite tests and Arb enclosures support the accompanying
analytic proof. Infinite-tail claims use the stated positive remainder
bound; physical roots and Lean acceptance are outside this program's scope.
"""

from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx

ctx.prec = 192
COUNTS = Counter()


def check(value, key):
    assert value, key
    COUNTS[key] += 1


def frac(t):
    return t - t.numerator // t.denominator


def b2(t):
    u = frac(t)
    return u * u - u + F(1, 6)


def phi(m, t):
    return sum((b2(n * t) / (n * n) for n in range(1, m + 1)), F(0))


def omega(m, k, t):
    return sum((frac(n * t) * (1 - frac(n * t)) / (n * n)
                for n in range(m + 1, k + 1)), F(0))


def ball(t):
    t = F(t)
    return arb(t.numerator) / t.denominator


def exact_tests():
    shifts = [F(a, q) for q in range(1, 10) for a in range(-q, q + 1)]
    for t in shifts:
        for s in [F(0), F(1, 13), F(1, 2), F(7, 5), F(-2, 3)]:
            u = frac(s)
            check(abs(b2(t + s) - b2(t)) <= u * (1 - u),
                  'one_frequency_exact_modulus')
            check(b2(0) - b2(s) == u * (1 - u),
                  'one_frequency_integer_attainment')

    for m in [0, 1, 3, 8]:
        k = m + 23
        for h in [F(1, 31), F(1, 3), F(1), F(7, 3)]:
            for delta in [F(1, 127), F(1, 7), F(2, 3), F(3)]:
                d = h + delta
                lam, weight = h / d, delta / d
                bound = omega(m, k, h) + h / delta * omega(m, k, delta)
                for x in [F(-2), F(-2, 7), F(0), F(5, 13), F(1)]:
                    r, z = x - h, x + delta
                    e = lambda u: phi(k, u) - phi(m, u)
                    theta = e(x) - e(r) - h * (e(z) - e(x)) / delta
                    chord = e(x) - lam * e(z) - weight * e(r)
                    check(chord == weight * theta, 'stable_barycentric_identity')
                    check(abs(theta) <= bound, 'literal_shared_tail_envelope')
                    check(abs(chord) <= weight * bound,
                          'literal_stable_tail_envelope')
                    if x.denominator == 1:
                        check(theta == bound, 'literal_joint_attainment')

                    # A coherent finite polynomial S supplies both source values.
                    S = lambda u: F(7, 9) + F(5, 11) * u + u * u / 17
                    f = lambda u: S(u) - phi(k, u)
                    cs = (h * (S(z) - S(r)) - d * (S(x) - S(r))) / delta
                    cp = ((phi(m, x) - phi(m, r))
                          - h * (phi(m, z) - phi(m, x)) / delta)
                    complete = cs + cp + theta
                    check(complete - f(r) == (h * f(z) - d * f(x)) / delta,
                          'complete_source_residual_identity')
                    stable = weight * (f(r) - cs - cp)
                    check(stable - chord == f(x) - lam * f(z),
                          'root_certificate_with_exact_same_tail')


def cq(q):
    a = arb(q) / 2
    if q % 2 == 0:
        integral = ((2 * arb.pi()).log() - 2 * a
                    + (2 * a - 1) * a.log() - 2 * a.lgamma())
    else:
        integral = ((2 * arb.pi()).log() - 2 * a - 1 / (4 * a)
                    + 2 * a * a.log() - 2 * (a + arb(1) / 2).lgamma())
    return -integral / q


def moving_cutoff_tests():
    rows = []
    for q in range(1, 9):
        c = cq(q)
        check(c > 0, 'positive_rational_limit')
        check(c < arb(1) / (2 * q * q), 'rational_limit_upper')
        check(abs(c - arb(1) / (3 * q * q))
              < arb(3).sqrt() / (27 * q**3), 'mean_with_primitive_error')
        for n in [8, 32, 128, 512]:
            # Independent complete-tail enclosure: finite literal sum and
            # the range bound for EVERY omitted n, without deleting the tail.
            delta, x = F(1, 2 * n), F(1, q)
            stop = 128 * n
            finite = arb(0)
            for j in range(n + 1, stop + 1):
                value = (b2(j * (x + delta)) - b2(j * x)) / (j * j * delta)
                finite += ball(value)
            radius = ball(F(1, 4 * stop) / delta)
            interval = finite + arb(0, radius.upper())
            rate = ball(F(3 * q, 2 * n))
            check(interval.overlaps(-c + arb(0, rate.upper())),
                  'rational_limit_vs_complete_literal_enclosure')
            if q == 1:
                rate = ball(F(3, 4 * n))
                check(interval.overlaps(-c + arb(0, rate.upper())),
                      'integer_total_variation_rate')
                # A finite candidate limit could fail this entire interval
                # check; an overlapping interval alone does not prove a limit.
                check((finite + radius).upper() < 0,
                      'integer_nonzero_complete_tail')
            rows.append({'q': q, 'N': n, 'finite_terms': stop - n,
                         'complete_secant_enclosure': interval.str(25),
                         'limit_cq': c.str(25), 'analytic_rate': rate.str(20)})
    check(cq(1).overlaps(arb(3) / 2 - arb.pi().log()),
          'integer_closed_form')
    return rows


def original_input_readout():
    prior = Path(__file__).resolve().parent.parent / 'r519'
    source = json.loads((prior / 'review/signed.json').read_text())
    smooth = json.loads((prior / 'smooth.json').read_text())
    anchor = arb(source['F'])
    debit = arb(source['one_point_transport_radius'])
    log10_y = arb(smooth['log10_Y'])
    # These are diagnostics of the saved complete suppliers, not new
    # evaluations of F, S, the common source, or any physical root pair.
    return {'saved_anchor_F': anchor.str(24),
            'saved_transport_D': debit.str(24),
            'saved_log10_Y': log10_y.str(30),
            'nominal_anchor_relative_radius': (anchor.rad() / abs(anchor)).str(20),
            'all_four_source_debits': source['all_four_source_debits'],
            'fresh_physical_acquisition': False,
            'actual_roots_verified': False}


def main():
    exact_tests()
    rows = moving_cutoff_tests()
    result = {'scope': 'supporting finite arithmetic; handwritten analytic result, not Lean',
              'counts': dict(COUNTS), 'assertions': sum(COUNTS.values()),
              'moving_cutoff_rows': rows,
              'original_source_readout': original_input_readout(),
              'physical_realization_compiled': False,
              'root_pair_exclusion_or_uniqueness_claimed': False}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'assertions': result['assertions'], 'counts': result['counts'],
                      'integer_limit': cq(1).str(30)}, indent=2))


if __name__ == '__main__':
    main()
