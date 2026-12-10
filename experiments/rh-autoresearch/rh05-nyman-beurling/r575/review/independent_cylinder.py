"""Independent exact-cylinder and original-box controls for the full source.

Consumes only pre-round original inputs and this reviewer's own complete
rational evaluator. No producer code or r575 producer result is imported.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from math import floor
import hashlib
import json
import sys

from flint import arb, ctx
from independent_reciprocity import phi, ball, outer

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNTS = Counter()
M = arb.pi() ** 2 / 36
KAPPA = (2 * arb.pi()).log() - arb.const_euler()


def ck(ok, name):
    assert ok, name
    COUNTS[name] += 1


def read(p):
    return json.loads(p.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def continuants(digits):
    pp, p, qp, q = 1, 0, 0, 1
    for a in digits:
        pp, p, qp, q = p, a * p + pp, q, a * q + qp
    return pp, p, qp, q


def finite_controls():
    results = []
    for digits in ([2], [1, 3], [2, 1, 2], [1, 1, 1], [3, 2, 5], [2, 2, 2, 2]):
        pp, p, qp, q = continuants(digits)
        for left_tail, right_tail in ((Q(1, 4), Q(1, 2)), (Q(1, 5), Q(2, 3)), (Q(3, 5), Q(4, 5))):
            def point(x):
                return Q(p + pp * x, q + qp * x)
            a, b = sorted([point(left_tail), point(right_tail)])
            delta = b - a
            xa, xb = left_tail, right_tail
            wa, wb = Q(1, q + qp * xa), Q(1, q + qp * xb)
            wmin, wmax = min(wa, wb), max(wa, wb)
            ck(abs(xa - xb) == delta / (wmin * wmax), 'exact_tail_interval_jacobian')
            ck(wmax <= Q(1, q) and qp <= q, 'exact_endpoint_weight_denominator_bound')
            ck(qp * wmax * wmax <= Q(1, q), 'exact_suffix_coefficient_debit')
            ck(wmin * wmin / wmax <= Q(1, q), 'exact_suffix_phase_debit')
            for endpoint in (a, b):
                x, w, sw = endpoint, Q(1), Q(0)
                qprev, qnow = 0, 1
                for digit in digits:
                    ck(floor(1 / x) == digit, 'same_literal_cylinder_endpoint')
                    ck(qprev * w <= 1, 'prefix_continuant_weight_bound')
                    sw += w
                    w *= x
                    x = 1 / x - digit
                    qprev, qnow = qnow, digit * qnow + qprev
                ck(sw < 4, 'complete_prefix_weight_mass')
            debit = arb(2 * q).log() + 4 * KAPPA + 4 + 44 * M
            rhs = debit + (-ball(delta).log() + ball(Q(3, 2)) + 3 * M) / q
            actual = abs(phi(b) - phi(a)) / ball(delta)
            ck(actual < rhs, 'complete_rational_cylinder_secant')
            results.append({'digits': digits, 'gap': str(delta), 'actual_secant': outer(actual),
                            'bound': outer(rhs)})
    return results


def actual_original_bound():
    paths = {
        'original': ROOT / 'r519/input.json',
        'geometry': ROOT / 'r519/anchor_exclusion.json',
        'root_box': ROOT / 'r573/original_root.json',
        'old_prefix': ROOT / 'r560/finite_wilton.json',
        'original_slope': ROOT / 'r558/joint_supplier.json',
    }
    inp, geom, box, old, slope = (read(paths[k]) for k in paths)
    ck(sha(paths['original']) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'fixed_original_input')
    p, pp, q, qp = map(int, geom['surviving_root_candidate_odd_chart']['matrix'])
    base = Q(253213163, 1337468359)
    inner = (1 + base) / (2 + base)
    terminal = (p + pp * inner) / (q + qp * inner)
    integer = int(inp['chart_integer'])
    star = integer + (int(inp['chart_P']) + int(inp['chart_Pprev']) * terminal) / (int(inp['chart_q']) + Q(int(inp['chart_r'])) * terminal)
    radius = Q(1, 2 * star.denominator ** 2)
    endpoints = [star + Q(v['offset_R']) * radius - integer for v in box['outward_signed_boundary_points']]
    lo, hi = sorted(endpoints)
    expected = old['original_band']['digits'] + box['common_cf_after_stage2765']
    digits = []
    while lo > 0:
        low, high = 1 / hi, 1 / lo
        a, b = floor(low), floor(high)
        if a != b:
            break
        digits.append(a)
        lo, hi = low - a, high - a
    ck(digits == expected, 'unchanged_exact_original_common_digits')
    ck(len(digits) == 2779, 'actual_original_common_stage')
    pp, p, qp, q = continuants(digits)
    Y = arb(slope['physical']['fresh_Y_ball_absolute_precision_retained'])
    prefix_debit = arb(2 * q).log() + 4 * KAPPA + 4 + 44 * M
    threshold = q * (Y - 14 - prefix_debit) - ball(Q(3, 2)) - 3 * M
    ck(threshold > arb('5.70836') * arb(10) ** 4063, 'outward_complete_original_gap_barrier')
    ck(threshold > arb('4.15045') * arb(10) ** 4063, 'strict_improvement_over_previous_outward_barrier')
    return {
        'input_sha256': {k: sha(v) for k, v in paths.items()},
        'common_stage': len(digits), 'full_q_sha256': hashlib.sha256(str(q).encode()).hexdigest(),
        'log10q': outer(arb(q).log() / arb(10).log()), 'threshold': outer(threshold),
        'ratio_to_previous_outward': outer(threshold / (arb('4.15045') * arb(10) ** 4063)),
        'literal_cutoff': 'N=ceil(1/(2*Delta)), retained unchanged and unused by this complete-source estimate',
        'root_exclusion_claimed': False,
    }


def main():
    controls = finite_controls()
    original = actual_original_bound()
    result = {
        'status': 'supporting_checks_passed_not_Lean_verified',
        'source_sha256': sha(Path(__file__)),
        'evaluator_sha256': sha(HERE / 'independent_reciprocity.py'),
        'assertion_counts': dict(COUNTS), 'assertions_total': sum(COUNTS.values()),
        'finite_controls': controls, 'original': original,
        'exact_bound': '|Phi(z)-Phi(y)|/Delta <= log(2*q_j)+4*kappa+4+44*M+(log(1/Delta)+3/2+3*M)/q_j',
        'scope': 'Conditional on the unchanged inherited physical source identity, smooth slope and original root box; no signed center acquisition or root exclusion. Producer code/results unread.'
    }
    (HERE / 'independent_cylinder.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'assertions': result['assertions_total'], 'counts': dict(COUNTS),
                      'stage': original['common_stage'], 'threshold': original['threshold']}))


if __name__ == '__main__':
    main()
