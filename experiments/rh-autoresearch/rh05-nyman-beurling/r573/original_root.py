"""Propagate the refined SAME source to the original physical root interval.

All root conclusions retain the inherited reconstruction and slope suppliers.
Finite head acquisition does not bound the complete descendant tail.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
counts = Counter()


def check(value, label):
    assert value, label
    counts[label] += 1


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def exact(x):
    return F(str(x.fmpq()))


def outer(x, digits=100):
    return [x.lower().str(digits), x.upper().str(digits)]


def floor(x):
    return x.numerator//x.denominator


def omega(x):
    return x*(-x.log()+arb(3)/2)


def common_cf(low, high):
    digits = []
    while low > 0:
        left, right = 1/high, 1/low
        a, b = floor(left), floor(right)
        if a != b:
            return digits, [a, b]
        digits.append(a)
        low, high = left-a, right-a
    return digits, None


def main():
    ctx.prec = 22000
    inp = read(ROOT/'r519/input.json')
    sm = read(ROOT/'r519/smooth.json')
    geo = read(ROOT/'r519/anchor_exclusion.json')
    inherited = read(ROOT/'r558/joint_supplier.json')['physical']
    saved = read(ROOT/'r560/finite_wilton.json')['original_band']
    old_geometry = read(ROOT/'r563/denominator_discrepancy.json')['physical']
    source = read(HERE/'incremental_source.json')
    check(source['input_sha256'] == sm['input_sha256'] == sha(ROOT/'r519/input.json'), 'same_original_input')
    check(source['program_sha256'] == sha(HERE/'incremental_source.py'), 'actual_completed_source_program')
    check((inp['b'], inp['d'], inp['sigma']) == (1000, 2001, 1), 'same_fixed_height_parameters')
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    F_anchor = smooth-arb(source['complete_source'])+arb(0, green)
    Y = arb(inherited['fresh_Y_ball_absolute_precision_retained'])
    yc = F(int(inp['y_num']), int(inp['y_den']))
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
                              ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, qp = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])
    check(pv*qc-pn*rc == 1, 'original_physical_chart_determinant')

    def coordinate(s):
        z = (1+s)/(2+s)
        v = (p+pp*z)/(q+qp*z)
        return integer+(pn+pv*v)/(qc+rc*v)

    star = coordinate(F(253213163, 1337468359))
    radius_star = F(1, 2*star.denominator**2)
    I = [star+6*radius_star, star+14*radius_star]
    for endpoint in [yc, *I]:
        check(abs(arb(sm['original_window_coordinate'])+Y*ball(endpoint-yc)) < 1,
              'entire_original_supplier_segment')
    delta0 = ball(star-yc)
    check(0 < delta0 < 1, 'original_anchor_transport_positive_and_small')
    F_star = F_anchor+Y*delta0+arb(0, (14*delta0+omega(delta0)).upper())
    modulus_slope = -ball(6*radius_star).log()+arb(3)/2
    check(Y.lower() > 14+modulus_slope, 'positive_root_tube_denominator')
    offset_low = -F_star.upper()/(Y.upper()+14+modulus_slope)
    offset_high = -F_star.lower()/(Y.lower()-14-modulus_slope)
    lowR = (offset_low/ball(radius_star)).lower()
    highR = (offset_high/ball(radius_star)).upper()
    check(arb(6) < lowR < highR < 14, 'all_root_tube_inside_inherited_box')
    low = star+exact(lowR)*radius_star
    high = star+exact(highR)*radius_star
    check(high-low < F(1, 10**16)*radius_star, 'preregistered_original_root_contraction')
    digits, next_range = common_cf(low-integer, high-integer)
    check(digits[:2765] == saved['digits'], 'same_original_common_prefix')
    check(digits[2765:2767] == [34, 17], 'same_previously_acquired_extension')
    check(len(digits) > 2767, 'new_original_common_digits_acquired')
    old_width = arb(old_geometry['conditional_band_width_R'][1])
    factor = old_width/(highR-lowR)
    signs = []
    # Two outward rational points are independently signed under the same
    # uniform transport, not assigned as an actual pair of roots.
    denominator = 10**30
    for upper in [False, True]:
        offset = F(floor(exact(highR if upper else lowR)*denominator)+(1 if upper else -1), denominator)
        z = star+offset*radius_star
        dz = ball(abs(z-yc))
        value = F_anchor+Y*ball(z-yc)+arb(0, (14*dz+omega(dz)).upper())
        check(value > 0 if upper else value < 0, 'actual_outward_physical_sign')
        signs.append({'offset_R': str(offset), 'F': outer(value), 'sign': 1 if upper else -1})

    pp, p, qp, q = 1, 0, 0, 1
    stages, candidates = [], []
    for index, digit in enumerate(digits, 1):
        pp, p, qp, q = p, digit*p+pp, q, digit*q+qp
        if index < 2765 or index % 2 != 1:
            continue
        check(pp*q-p*qp == -1, 'same_ordered_odd_center')
        tail = lambda x: (p-x*q)/(x*qp-pp)
        t0, t1 = sorted((tail(low-integer), tail(high-integer)))
        check(0 < t0 < t1 < 1, 'actual_odd_tail_joint_box')
        maxlog = -ball(t0).log()
        check(maxlog < 1000, 'resolved_original_odd_stage_not_giant_log')
        vlo, vhi = 1/t1, 1/t0
        if index >= 2767:
            stages.append({'stage': index, 'denominator_bits': q.bit_length(),
                           'xi': [outer(ball(t0))[0], outer(ball(t1))[1]],
                           'V': [outer(ball(vlo))[0], outer(ball(vhi))[1]],
                           'log_inverse_xi_upper': maxlog.upper().str(100)})
        if vlo >= 16:
            candidates.append((index, p, pp, q, qp, vlo, vhi))

    phase = None
    # Acquire a finite head in an actual common cylinder. This is distinct
    # from acquiring the unknown later giant-log stage.
    for index, p, pp, q, qp, vlo, vhi in reversed(candidates):
        K = 256
        walls = [floor(h*vlo) for h in range(1, K+1)]
        if any(floor(h*vhi) != wall for h, wall in enumerate(walls, 1)):
            continue
        constant = sum((F(2*wall+1, h) for h, wall in enumerate(walls, 1)), F())
        H = sum((F(1, h) for h in range(1, K+1)), F())
        slo, shi = 2*K*vlo-constant, 2*K*vhi-constant
        check(-H <= slo < shi <= H, 'acquired_joint_actual_finite_head')
        nearest = lambda v: min(v-floor(v), floor(v)+1-v)
        # The fractional endpoint ranges stay within one integer cell, and
        # distance to Z is concave on this cell.
        dmin = min(nearest(vlo), nearest(vhi))
        check(dmin > 0, 'original_common_endpoint_distance_positive')
        upper_A = ball(vhi+F(qp, q))
        # Under the unchanged two-root hypothesis, log(1/Delta)>T_min.
        # The existing complete tail term is exactly 1/[4K(qA)^3 Delta].
        T_min = arb(166)*arb(10)**4053
        log_other = 3*(arb(q)*upper_A).log()+(8*Y).log()
        check(log_other < 20000, 'complete_tail_resolution_constant')
        check((2*arb(10)**6*q*upper_A).log() < T_min,
              'all_million_heads_fully_active_at_literal_cutoff')
        check((256*arb(q)*upper_A).log() < T_min,
              'all_interval_prefix_reachability_with_cutoff_defect')
        check(T_min-log_other-(arb(10)**6).log() > (2*Y).log(),
              'fixed_million_head_tail_dominates_target')
        cmax = 1/(arb(q)*ball(vlo+F(qp, q)))
        H_max = 1+(arb(10)**6).log()
        interval_abs = (ball(vhi).log()+2)/q+cmax*(H_max+5)
        check(arb(q).log()+interval_abs < Y, 'certificate_distance_below_twice_target')
        phase = {'stage': index, 'K': K,
                 'V': [outer(ball(vlo))[0], outer(ball(vhi))[1]],
                 'S_K_joint_box': [outer(ball(slo))[0], outer(ball(shi))[1]],
                 'distance_both_endpoints_to_integers_lower': ball(dmin).lower().str(100),
                 'head_formula': 'S_K=K*(V+W)-sum_(h<=K)(2*floor(hV)+1)/h',
                 'head_walls_fixed_throughout_all_root_box': True,
                 'log_tail_resolution_subtraction_upper': log_other.upper().str(100),
                 'tail_precision_requirement': 'For E_tail<=2Y, log(K)>166*10^4053-20000.',
                 'all_fixed_heads_K_le_1000000_leave_certificate_nonexcluding': True,
                 'later_forced_responsible_center_acquired': False}
        break

    result = {'scope': 'actual original-source acquisition conditional on inherited analytic suppliers; not Lean',
              'program_sha256': sha(Path(__file__)), 'new_source_sha256': sha(HERE/'incremental_source.json'),
              'input_sha256': sha(ROOT/'r519/input.json'),
              'F_anchor': outer(F_anchor), 'F_secondary_center': outer(F_star),
              'complete_Green_radius': green.str(100),
              'all_original_root_offsets_R': [lowR.str(100), highR.str(100)],
              'root_box_width_R': outer(highR-lowR), 'contraction_over_r563': outer(factor),
              'outward_signed_boundary_points': signs,
              'common_cf_length': len(digits), 'common_cf_after_stage2765': digits[2765:],
              'first_unresolved_next_digit_range': next_range,
              'resolved_odd_stages': stages, 'forced_odd_stage_lower': stages[-1]['stage']+2,
              'acquired_actual_finite_head': phase,
              'fixed_T0_and_both_original_root_equations_preserved': True,
              'literal_cutoff': 'ceil(1/(2*Delta)) for the actual same original root pair',
              'original_root_uniqueness_proved': False, 'later_responsible_center_acquired': False,
              'Lean_verification_claimed': False, 'verified_metric_delta': 0,
              'assertions': dict(counts), 'total_assertions': sum(counts.values())}
    (HERE/'original_root.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
