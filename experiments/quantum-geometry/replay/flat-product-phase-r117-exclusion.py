"""Check the R117 strict full-record 279-shot exclusion."""
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import comb
from pathlib import Path
from runpy import run_path
import argparse
import json
import re
import sys

HERE = Path(__file__).resolve().parent
CAPTURE = HERE / 'phase-r117-exclusion-captures' / '5279212500.txt'
CAPTURE_SHA = '8c32de354f7784fe92059799da2b19c4cfbbfc860d53a401e908bc84034bebe9'
REFERENCE_UNITS = 5279212500
TARGET_UNITS = 5279212439
STRICT_LOWER = F('0.050000000000082171')
SOURCES = {
    'flat-product-phase-final-class-shift.py': '37ed2d59a3ee51e0169887b0d114240f9771c51fd8406ca5a0f938ea91c0ac03',
    'flat-product-phase-final-class-shift.cpp': '4e5ab8de840cd93717495e538fb4f079a11bf6769cdbec6ad3e3bdf1172b669a',
    'flat-product-phase-product-converse.py': 'e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397',
    'phase-r115-captures/final-class-shift.txt': '15c89b5764fb65a4c0f911f081abdd5b424e240315e3ffed60694c9eb97f09f2',
}


def load_r116():
    for name, expected in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    return run_path(str(HERE / 'flat-product-phase-final-class-shift.py'))


def render(x, decimals=20):
    with localcontext() as context:
        context.prec = decimals + 10
        return format(Decimal(x.numerator)/Decimal(x.denominator), f'.{decimals}f')


def rounded_down(x, scale=10**18):
    return F(x*scale//1, scale)


def comparison_rows(a, b, radius, reference):
    assert 0 < radius < reference < b
    delta = reference - radius
    p = (a-radius, b+radius, 1-a-b)
    q = (a-reference, b+reference, 1-a-b)
    last_p = (b-radius, b, 1-2*b+radius)
    last_q = (b-reference, b+delta, 1-2*b+radius)
    for row in (p, q, last_p, last_q):
        assert min(row) > 0 and sum(row) == 1

    # In the shared row, repeated equal ratios combine into one knot.
    for other_p, other_q in (
        ((F(1),), (F(1),)),
        ((2*a-radius, 2*b+radius, 1-2*(a+b)),
         (2*a-reference, 2*b+reference, 1-2*(a+b))),
    ):
        knots = {y/x for x, y in (*zip(p, q), *zip(other_p, other_q))}
        for t in knots:
            assert sum(max(y-t*x, 0) for x, y in zip(p, q)) >= sum(
                max(y-t*x, 0) for x, y in zip(other_p, other_q)
            )
    return p, q, last_p, last_q


def likelihood_transfer(r116, direct):
    n, den, limit = (r116[key] for key in ('PREFIX', 'DEN', 'LIMIT'))
    radius, reference = F(TARGET_UNITS, den), F(REFERENCE_UNITS, den)
    lower = F(direct['uniform_risk_lower_exact'])
    rows = comparison_rows(r116['A'], r116['B'], radius, reference)
    scaled = tuple(tuple(x*den for x in row) for row in rows)
    assert all(sum(row) == den and all(x.denominator == 1 for x in row) for row in scaled)
    p, q, last_p, last_q = (tuple(map(int, row)) for row in scaled)
    assert p[2] == q[2] and last_p[2] == last_q[2] and 0 < q[0] < p[0] and 0 < p[1] < q[1]
    threshold = F(q[0],p[0])**27 * F(q[1],p[1])**19
    powers, tail = (r116[key] for key in ('powers', 'binomial_tail'))
    mass_p = mass_q = states = ties = tie_p = tie_q = 0
    for u, v in zip(last_p, last_q):
        for i in range(n + 1):
            remaining = n - i
            left = threshold.denominator * powers(q[0])[i] * v
            right = threshold.numerator * powers(p[0])[i] * u

            def compare(j):
                return left*powers(q[1])[j] - right*powers(p[1])[j]

            lo, hi = -1, remaining+1
            while hi-lo > 1:
                middle = (lo+hi)//2
                if compare(middle) > 0:
                    hi = middle
                else:
                    lo = middle
            prefix_p = comb(n, i)*powers(p[0])[i]*u
            prefix_q = comb(n, i)*powers(q[0])[i]*v
            states += remaining+1-hi
            mass_p += prefix_p*tail(remaining, hi, p[1], p[2])
            mass_q += prefix_q*tail(remaining, hi, q[1], q[2])
            if lo >= 0 and compare(lo) == 0:
                ties += 1
                tie_p += prefix_p*comb(remaining,lo)*powers(p[1])[lo]*powers(p[2])[remaining-lo]
                tie_q += prefix_q*comb(remaining,lo)*powers(q[1])[lo]*powers(q[2])[remaining-lo]
    denominator = den**(n+1)
    assert threshold*tie_p == tie_q > 0
    assert F(mass_q,denominator) < lower < F(mass_q+tie_q,denominator)
    bound = F(mass_p,denominator) + (lower-F(mass_q,denominator))/threshold
    strict = rounded_down(bound)
    assert limit < strict == STRICT_LOWER < bound
    # Direct exact comparison on individual lattice weights, independent
    # of the monotone boundary and binomial-tail recurrence.
    tally = [0, 0, 0, 0, 0, 0]
    total_p = total_q = 0
    for i in range(n+1):
        for j in range(n-i+1):
            k = n-i-j
            coefficient = comb(n,i)*comb(n-i,j)
            base_p, base_q = (coefficient*powers(row[0])[i]*powers(row[1])[j]*powers(row[2])[k]
                              for row in (p,q))
            for u,v in zip(last_p,last_q):
                pm, qm = base_p*u, base_q*v
                total_p += pm
                total_q += qm
                cmp = qm*threshold.denominator - pm*threshold.numerator
                if cmp > 0:
                    tally[0] += pm
                    tally[1] += qm
                    tally[2] += 1
                elif cmp == 0:
                    tally[3] += pm
                    tally[4] += qm
                    tally[5] += 1
    assert (states, ties, 3*comb(n+2,2)) == (77531, 1, 117180)
    assert total_p == total_q == denominator
    assert tally == [mass_p, mass_q, states, tie_p, tie_q, ties]
    return {
        'raw_tv': str(radius),
        'ppm': render(radius*10**6, 8),
        'risk_strict_lower': render(strict, 18),
        'strict_margin_over_1_over_20': str(strict-limit),
        'risk_fraction_exact': str(bound),
        'reference_raw_tv': str(reference),
        'reference_risk_lower': str(lower),
        'rows_scaled_by_10_to_14': [p, q, last_p, last_q],
        'threshold_formula': '(Q0[0]/P0[0])^27 * (Q0[1]/P0[1])^19',
        'threshold': str(threshold),
        'denominator': f'{den}^{n+1}',
        'strict_tail_P_numerator': str(mass_p),
        'strict_tail_Q_numerator': str(mass_q),
        'tie_P_numerator': str(tie_p),
        'tie_Q_numerator': str(tie_q),
        'strict_tail_states': states,
        'tie_states': ties,
        'total_states': 3*comb(n+2,2),
        'full_exact_enumeration_agrees': True,
    }


def direct_enclosure(r116, capture):
    units = REFERENCE_UNITS
    assert sha256(capture.read_bytes()).hexdigest() == CAPTURE_SHA
    n, den, limit, grid, unit = (r116[key] for key in ('PREFIX', 'DEN', 'LIMIT', 'GRID', 'U'))
    a, b, stay = (r116[key] for key in ('A','B','STAY'))
    radius = F(units, den)
    assert 0 < radius <= r116['REFERENCE'] < b < a
    assert 0 < b+radius < a-radius < a
    header, *lines = capture.read_text(encoding='ascii').splitlines()
    high = int(4*den*a/2)
    assert header == (
        f'selective=1 high={high-units},{high-units},{high-2*units} '
        f'denominator={4*den} grid={grid} caps=17,17,17,17,17,22 '
        'states=104472312 impossible_geometry_states=721'
    )
    horizons = []
    for line in lines:
        fields = re.fullmatch(
            r'h=(\d+) root_floor=(\d+) risk_grid_numerator_ceiling=(\d+) root_hex=(0x[0-9a-f.]+p[+-]\d+)',line)
        h, floor, complement, hex_root = fields.groups()
        v = F(float.fromhex(hex_root))
        assert 0 <= v <= 1 and int(floor) == v*grid//1 and int(complement) == grid-int(floor)
        horizons.append(int(h))
    assert horizons == [50, 100, 150, 200, 250, n, n+1]
    # The R116 rounding and path bounds hold uniformly in this parameter range.
    assert 4*F(1,grid)+2*unit < F(5,grid)
    coarse = F(5+5*n,grid)
    term = a*(1+2*coarse+unit)+unit/16
    assert coarse < F(1,100) and term < F(1,8)
    assert 2*term+unit/8 < F(1,4) and 4*term+unit/2 < F(1,2)
    assert 1+coarse+4*term+unit/2 < 2
    rounding = 2*(a+b)*unit+4*unit/16+2*unit/8+unit/4+unit
    assert rounding < F(9,4)*unit < F(1,grid)
    survival = 1-F(4*n,grid)/stay
    bound = survival*(1-v-F(5,grid)-n*F(9,4)*unit)/2
    assert bound == F(1077503010323743914679058489703, 21550060203879899825443954491392)
    assert 0 < survival < 1 and limit < bound
    strict = rounded_down(bound)
    assert limit < strict < bound
    return {
        'raw_tv': str(radius),
        'ppm': render(radius*10**6,8),
        'root_hex': hex_root,
        'root_reliability_binary64_exact': str(v),
        'terminal_error_bound': str(F(5,grid)),
        'prefix_per_step_error_bound': str(F(9,4)*unit),
        'path_survival_factor': str(survival),
        'uniform_risk_lower_exact': str(bound),
        'risk_strict_lower': render(strict,18),
        'strict_margin_over_1_over_20': str(strict-limit),
        'capture_sha256': sha256(capture.read_bytes()).hexdigest(),
        'states': 104472312,
        'paid_shots': n+1,
    }


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    # Exact lattice fractions have at most 5000 decimal digits here.
    if hasattr(sys, 'set_int_max_str_digits'):
        sys.set_int_max_str_digits(8000)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--capture', type=Path, default=CAPTURE)
    args = parser.parse_args()
    r116 = load_r116()
    with redirect_stdout(sys.stderr):
        r116['check_model']()
    direct = direct_enclosure(r116, args.capture)
    result = likelihood_transfer(r116, direct)
    print(json.dumps({'reference': direct, 'exclusion': result}, indent=2))



if __name__ == '__main__':
    main()
