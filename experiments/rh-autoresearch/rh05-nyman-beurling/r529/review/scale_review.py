"""Exact physical-phase and smallest-denominator checks for the saved root box.

Only r519 and earlier inputs are consumed. Written conditional mathematics;
this checks arithmetic, not the inherited physical analytic suppliers.
"""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import re
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNTS = Counter()


def check(p, label):
    assert p, label
    COUNTS[label] += 1


def read(name):
    return json.loads((ROOT / name).read_text())


def rational(x):
    return [str(x.numerator), str(x.denominator)]


def ball_endpoints(s):
    match = re.fullmatch(r"\[([^ ]+) \+/- ([^ ]+)\]", s)
    assert match, s
    center, radius = map(F, match.groups())
    return center - radius, center + radius


def ceil_fraction(x):
    return -((-x.numerator) // x.denominator)


def decade(x):
    """Return k with the exact certificate 10**k <= x < 10**(k+1)."""
    assert x > 0
    k = len(str(x.numerator)) - len(str(x.denominator))
    power = F(10) ** k
    if x < power:
        k -= 1
        power /= 10
    elif x >= 10 * power:
        k += 1
        power *= 10
    check(power <= x < 10 * power, 'exact_decade')
    return k


def cube_root_floor(n):
    assert n >= 1
    value = 1 << ((n.bit_length() + 2) // 3)
    while True:
        new_value = (2 * value + n // (value * value)) // 3
        if new_value >= value:
            break
        value = new_value
    check(value**3 <= n < (value + 1)**3, 'exact_cube_root')
    return value


def simplest(lo, hi):
    """Return a minimum-denominator fraction and its strict Farey bracket."""
    assert 0 < lo <= hi < 1
    a, b, c, d = 0, 1, 1, 0
    steps = 0
    while True:
        steps += 1
        p, q = a + c, b + d
        if p * lo.denominator < lo.numerator * q:
            # Largest k with (a+k*c)/(b+k*d) strictly below lo.
            numerator = lo.numerator * b - lo.denominator * a
            denominator = lo.denominator * c - lo.numerator * d
            k = (numerator - 1) // denominator
            assert k >= 1
            a, b = a + k * c, b + k * d
        elif p * hi.denominator > hi.numerator * q:
            # Largest k with (c+k*a)/(d+k*b) strictly above hi.
            numerator = hi.denominator * c - hi.numerator * d
            denominator = hi.numerator * b - hi.denominator * a
            k = (numerator - 1) // denominator
            assert k >= 1
            c, d = c + k * a, d + k * b
        else:
            mediant = F(p, q)
            check(b * c - a * d == 1, 'strict_Farey_determinant')
            check(F(a, b) < lo <= mediant <= hi, 'strict_left_and_inside')
            check(d == 0 or hi < F(c, d), 'strict_right')
            check(q == b + d and mediant.denominator == q,
                  'minimal_denominator_sum')
            return mediant, (a, b, c, d), steps


def finite_tests():
    for denominator in range(3, 31):
        for low in range(1, denominator - 1):
            lo, hi = F(low, denominator), F(low + 1, denominator)
            result, _, _ = simplest(lo, hi)
            for q in range(1, result.denominator):
                check(ceil_fraction(lo * q) > (hi * q).numerator // (hi * q).denominator,
                      'finite_smallest_denominator_bruteforce')
    # Check the algebraic certificate behind the unbounded denominator claim.
    for a, b, c, d in ((0, 1, 1, 1), (2, 7, 1, 3), (3, 8, 2, 5)):
        assert b * c - a * d == 1
        for j in range(1, 12):
            for k in range(1, 12):
                p, q = a * j + c * k, b * j + d * k
                check(q == d * (p * b - a * q) + b * (c * q - p * d),
                      'Farey_denominator_identity')
    # Finite counterchecks of the two-integration profile constants.
    def P(x):
        x -= x.numerator // x.denominator
        return (x**3 - F(3, 2) * x**2 + x / 2) / 3

    for q in range(10, 1001, 2):
        for offset, sign in ((1, 1), (3, -1)):
            theta = 1 + F(offset, 2 * q)
            phase = F(offset, 4)
            check(P(theta * q / 2) == P((theta + 1) * q / 2) == sign / F(64),
                  'exact_even_denominator_profile_phase')
            leading = 4 * (P(theta * q / 2) / theta -
                           P((theta + 1) * q / 2) / (theta + 1)) / q**3
            remainder = F(4, 45 * q**4) * (theta**-2 + (theta + 1)**-2)
            check(sign * leading - remainder >= F(1, 180 * q**3),
                  'opposite_profile_signed_margins')


def main():
    finite_tests()
    inp = read('r519/review/input.json')
    saved = read('r519/review/signed.json')
    chart = read('r502/input.json')
    corridor = read('r514/transport_cell.json')
    check(saved['input_sha256'] == hashlib.sha256(
        (ROOT / 'r519/review/input.json').read_bytes()).hexdigest(),
        'saved_complete_root_box_input_binding')
    for field in ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'):
        check(inp[field] == chart[field], 'unchanged_original_chart')
    check((inp['b'], inp['d'], inp['sigma']) == (1000, 2001, 1),
          'unchanged_original_parent')
    qc, rc, pn, pv, mi = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, r = map(int, saved['appended_odd_prefix_matrix'])
    check(pp * q - p * r == -1, 'surviving_odd_chart_determinant')
    check(pv * qc - pn * rc == 1, 'original_physical_chart_determinant')
    zlo, zhi = ball_endpoints(saved['necessary_appended_odd_root_parameter'])
    check(0 < zlo < zhi < 1, 'saved_full_root_parameter_box')

    def h(z):
        return (p + pp * z) / (q + r * z)

    def y(x):
        return mi + (pn + pv * x) / (qc + rc * x)

    chartlo, charthi = h(zhi), h(zlo)
    clo, chi = [F(*(int(v) for v in pair)) for pair in
                corridor['certificates'][1]['corridor']]
    check(clo < chartlo < charthi < chi, 'inside_original_corridor')
    full_lo, full_hi = y(chartlo), y(charthi)
    check(full_lo < full_hi, 'physical_order')
    integer = full_lo.numerator // full_lo.denominator
    check(full_hi.numerator // full_hi.denominator == integer,
          'one_physical_phase_cell')
    lo, hi = full_lo - integer, full_hi - integer
    width = hi - lo
    s0, s1 = qc * q + rc * p, qc * r + rc * pp
    check(width == (zhi - zlo) / ((s0 + s1 * zlo) * (s0 + s1 * zhi)),
          'exact_complete_physical_width')
    anchor = F(int(inp['s_num']), int(inp['s_den']))
    check(y(anchor) == F(int(inp['y_num']), int(inp['y_den'])),
          'literal_saved_full_physical_anchor')
    check(y(anchor) - (y(anchor).numerator // y(anchor).denominator) ==
          F(int(inp['A']), int(inp['S'])), 'literal_Bernoulli_phase')

    candidate, bracket, steps = simplest(lo, hi)
    a, b, c, d = bracket
    known = [(candidate, bracket)]

    def shortest(left, right):
        for value, farey in known:
            aa, bb, cc, dd = farey
            if (F(aa, bb) < left <= value <= right and
                    (dd == 0 or right < F(cc, dd))):
                check(bb * cc - aa * dd == 1 and value.denominator == bb + dd,
                      'reused_exact_Farey_certificate')
                return value, farey, 0
        answer, farey, iterations = simplest(left, right)
        known.append((answer, farey))
        return answer, farey, iterations

    result = {
        'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'scope': 'exact arithmetic on the unchanged saved conditional root box; no roots or uniqueness established; separation rows are box-resolution diagnostics and do not assert an admissible actual root pair',
        'source_coordinate': 'fractional part of full physical y, not chart z or chart c',
        'profile_resolution_necessary_condition': 'N > 3*q^3 for the stated BV radius to be smaller than any possible profile center, for Delta=1/(2*N)',
        'general_cutoff_resolution_necessary_condition': '6*q^3*Delta < 1, including N=ceil(1/(2*Delta))',
        'general_cutoff_secant_error': 'Delta*(q*V(theta)+q^(-2))',
        'profile_resolution_sufficient_condition': 'N > (1/4+h*q*V(theta)/2)/(h*m), if |I_q(theta)| >= m > 0 has a uniform sign',
        'z_box': [rational(zlo), rational(zhi)],
        'physical_phase_box': [rational(lo), rational(hi)],
        'physical_phase_width': rational(width),
        'physical_phase_width_decade': decade(width),
        'minimum_fraction': rational(candidate),
        'minimum_denominator_decade': decade(F(candidate.denominator)),
        'Farey_bracket': [[str(a), str(b)], [str(c), str(d)]],
        'Farey_steps': steps,
        'minimality_proof': 'For a/b < p/q < c/d and b*c-a*d=1, q=d*(p*b-a*q)+b*(c*q-p*d)>=b+d.',
        'tests': [],
        'input_sha256': {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in ('r519/review/input.json', 'r519/review/signed.json',
                                      'r502/input.json', 'r514/transport_cell.json')},
    }
    with localcontext() as context:
        context.prec = 24
        result['physical_phase_width_decimal'] = str(Decimal(width.numerator) / Decimal(width.denominator))
        result['minimum_denominator_decimal'] = str(+Decimal(candidate.denominator))
    for T in (1, 2, 10, 100):
        for subdivisions in (0, 1, 18, 100, 1000, 1425, 1500, 2000):
            delta = width / 10**subdivisions
            N = ceil_fraction(1 / (2 * delta))
            approx, neighbours, iterations = shortest(lo - T * delta, hi + T * delta)
            qmin = approx.denominator
            threshold = 3 * qmin**3
            ratio = F(N, threshold)
            root_argument = 1 / (6 * delta)
            Q = cube_root_floor(root_argument.numerator // root_argument.denominator)
            count_upper = (width + 2 * T * delta) * Q * (Q + 1) / 2 + Q
            covered_fraction_upper = 2 * T * delta * count_upper / width
            # This only tests existential location inside the enlarged whole box.
            # Its validity does not locate either actual root at this approximant.
            result['tests'].append({
                'T': T, 'Delta_divides_box_width_by_power10': subdivisions,
                'row_scope': 'box-resolution diagnostic, not an acquired or admissible actual pair',
                'Delta_decade': decade(delta), 'N_decade': decade(F(N)),
                'minimum_approximant_denominator_decade': decade(F(qmin)),
                'N_over_3qmin_cubed_decade': decade(ratio),
                'stated_BV_resolution_necessary_condition_passes': N > threshold,
                'general_cutoff_necessary_condition_passes': 6 * qmin**3 * delta < 1,
                'all_point_coverage_fraction_upper_decade': decade(covered_fraction_upper),
                'coverage_upper_below_one': covered_fraction_upper < 1,
                'cover_denominator_cap_decade': decade(F(Q)),
                'qmin': str(qmin), 'steps': iterations,
            })
    for T in (1, 2, 10, 100):
        approx, _, _ = shortest(lo - T * width, hi + T * width)
        qfloor = approx.denominator
        boundary = F(1, 6 * qfloor**3)
        check(boundary < width, 'necessary_scale_below_candidate_width')
        result.setdefault('uniform_coarse_scale_obstructions', []).append({
            'T': T, 'q_floor': str(qfloor),
            'necessary_Delta_below_decade': decade(boundary),
            'box_width_over_boundary_decade': decade(width / boundary),
            'scope': 'No x anywhere in the saved box can meet the BV center-resolution requirement with |x-a/q|<=T*Delta when boundary<=Delta<=box width, also at the original ceiling cutoff.',
        })
    result['counts'] = dict(COUNTS)
    result['assertions'] = sum(COUNTS.values())
    out = HERE / 'scale_review.json'
    out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ('physical_phase_width_decade',
        'minimum_denominator_decade', 'Farey_steps', 'assertions')}))
    for row in result['tests']:
        if row['T'] == 1:
            print(json.dumps({k: v for k, v in row.items() if k not in ('qmin', 'steps')}))
    print('saved', out)


if __name__ == '__main__':
    main()
