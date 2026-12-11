#!/opt/homebrew/opt/python@3.12/libexec/bin/python3
"""Independent R722 conditional collar review; exact rationals and Arb.

Only the explicit bounded historical inputs below are read. No producer R722
artifact, evaluator, subprocess, build, network, oracle, or agent is used.
The written universal proof is in the output, separate from diagnostics.
"""

from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import random
import sys
import time

import flint
from flint import arb, ctx, fmpq


BASE = Path('/Users/macstudio/omega/trureturing-experiments/experiments/rh-autoresearch/rh05-nyman-beurling')
OUT = BASE / 'r722/review'
PYTHON = '/opt/homebrew/opt/python@3.12/libexec/bin/python3'
COMMIT = '3c0eb75954dc2c24892b29257643a1d595121b61'
PRECISION = 26000
INPUTS = {
    'r611/native_child.json': (131072, '05f6af98603a6edfad00f3348201615beb1c637e1fa973da5e7cfa09c3117b98'),
    'r721/review/cutoff_review.json': (65536, '1e83efa289f969cf4f558e46abe43c44a6c986210d7356dbb5c587f60cd8139e'),
    'r519/input.json': (32768, 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'),
    'r519/smooth.json': (8192, '173329cd467b6550b3886fcb77ff2aa78d4a028dc927cd2072de883f08aee298'),
    'r558/joint_supplier.json': (16384, '25522e8ad0bba43c53de71ea0cff1a2314a09a63ad7a1c48ddef18c46726e8c3'),
    # Read as text only to identify the original coordinate/window convention.
    'r519/anchor_acquisition.py': (16384, '3ee463073c47d4e2c0a0b0a564180a0084d4c357a8a30c626285dfb868dc3fcd'),
    'r513/signed_source.py': (8192, '32c124acdcc4c2ad945a0b50afc4c212ce918aa22a539a23e6b2b17e78d3ccda'),
    'r503/transport.py': (16384, 'c138238636332dd75a6bcef737fee4006bbc5fb7e41b766b1393d4aaed9dc568'),
}


def rational_record(q):
    q = Q(q)
    return {'numerator': str(q.numerator), 'denominator': str(q.denominator)}


def ball(q):
    q = Q(q)
    return arb(fmpq(q.numerator, q.denominator))


def exact_arb_endpoint(a):
    """An exact rational representation of an exact dyadic Arb endpoint."""
    assert a.is_exact()
    m, e = a.man_exp()
    m, e = int(m), int(e)
    return Q(m * (1 << e)) if e >= 0 else Q(m, 1 << (-e))


def outward_decimal(q, upper, digits=80):
    """Round a rational OUTWARDS to a finite exact decimal, without floats."""
    q = Q(q)
    if not q:
        return {'coefficient': '0', 'power_of_ten': 0, 'display': '0'}, Q(0)
    n, d = abs(q.numerator), q.denominator
    order = len(str(n)) - len(str(d))
    if (Q(n, d) < (Q(10 ** order) if order >= 0 else Q(1, 10 ** (-order)))):
        order -= 1
    place = order - digits + 1
    unit = Q(10 ** place) if place >= 0 else Q(1, 10 ** (-place))
    scaled = q / unit
    k = -((-scaled.numerator) // scaled.denominator) if upper else scaled.numerator // scaled.denominator
    rounded = k * unit
    s = str(abs(k))
    sign = '-' if k < 0 else ''
    display = f'{sign}{s[0]}.{s[1:]}e{place + len(s) - 1:+d}'
    return {'coefficient': str(k), 'power_of_ten': place, 'display': display}, rounded


def periodic_b2(x):
    x = Q(x)
    t = x - x.numerator // x.denominator
    return t*t - t + Q(1, 6)


def main():
    started = time.perf_counter()
    assert sys.version_info[:2] == (3, 12)
    assert Path(sys.executable).resolve() == Path(PYTHON).resolve()
    sys.set_int_max_str_digits(100000)
    ctx.prec = PRECISION
    counts = Counter()

    def check(name, condition):
        if not condition:
            raise AssertionError(name)
        counts[name] += 1

    def bounds(a):
        lo, hi = exact_arb_endpoint(a.lower()), exact_arb_endpoint(a.upper())
        lr, lq = outward_decimal(lo, False)
        ur, uq = outward_decimal(hi, True)
        check('outward_exact_decimal_endpoint', lq <= lo <= hi <= uq)
        return {'arb_enclosure': a.str(80), 'exact_decimal_lower': lr,
                'exact_decimal_upper': ur}

    data, hashes, byte_sizes, historical_text = {}, {}, {}, {}
    for name, (limit, expected_hash) in INPUTS.items():
        path = BASE / name
        check('bounded_input_size', path.stat().st_size <= limit)
        raw = path.read_bytes()
        actual_hash = hashlib.sha256(raw).hexdigest()
        check('pinned_dependency_hash', actual_hash == expected_hash)
        hashes[name] = actual_hash
        byte_sizes[name] = len(raw)
        if name.endswith('.json'):
            data[name] = json.loads(raw)
        else:
            historical_text[name] = raw.decode()

    check('historical_normalized_coordinate_definition',
          "'original_window_coordinate':(Y*(y-(Y-alpha))).str(80)" in historical_text['r513/signed_source.py'])
    check('historical_convex_window_definition',
          "'W': '|Y*(y-z0)|<=1'" in historical_text['r503/transport.py']
          and 'z0 = Y-alpha' in historical_text['r503/transport.py'])
    check('r519_acquisition_inherits_original_coordinate',
          "ROOT/'r513/signed_source.py'" in historical_text['r519/anchor_acquisition.py'])

    native = data['r611/native_child.json']
    previous = data['r721/review/cutoff_review.json']
    original = data['r519/input.json']
    smooth = data['r519/smooth.json']
    physical = data['r558/joint_supplier.json']['physical']
    check('retained_original_input_digest', native['input_sha256'] == hashes['r519/input.json'] == smooth['input_sha256'])
    for name in ['r611/native_child.json', 'r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json']:
        check('previous_review_dependency_identity', previous['dependency_sha256'][name] == hashes[name])
    check('both_original_equations_retained', native['both_original_equations_and_literal_N_preserved'] is True
          and previous['both_original_equations_retained'] is True)
    check('literal_N_preserved', previous['literal_N'] == 'ceil(1/(2*physical_gap))'
          and previous['literal_N_changed'] is False)
    check('original_height_and_moving_parameters',
          (original['b'], original['d'], original['sigma']) == (1000, 2001, 1)
          and previous['fixed_T0_changed'] is False)
    check('original_smooth_floor_preserved', smooth['smooth_floor'] == previous['smooth_floor_retained']
          and smooth['smooth_floor_places'] == previous['smooth_floor_places'])
    check('twenty_allowance_occurrences_exactly_once', len(previous['all_twenty_occurrences']) == 20
          and all(v == 1 for v in previous['all_twenty_occurrences'].values()))
    check('sixteen_unmodified_allowance_strings_retained', len(previous['other_sixteen_exact_strings']) == 16
          and set(previous['other_sixteen_exact_strings']) < set(previous['all_twenty_occurrences']))
    for value in previous['other_sixteen_exact_strings'].values():
        check('retained_sixteen_allowance_positive', arb(value) > 0)
    signed_names = set(previous['all_twenty_occurrences']) - set(previous['other_sixteen_exact_strings'])
    check('four_complete_signed_replacements_identified', signed_names == {
        'left', 'omitted_r632_cutoff_increment', 'omitted_r608_cutoff_increment', 'omitted_r602_cutoff_increment'})
    check('no_prior_pair_or_uniform_claim_imported', previous['original_pair_excluded'] is False
          and previous['uniform_region_sign_claimed'] is False and previous['conditional_single_parent_point_only'] is True)

    c = native['centers'][-1]
    q, qp = int(c['q']), int(c['qprev'])
    r = Q(*map(int, c['r']))
    U0 = r*q
    U1 = (U0*qp+1)/q
    check('integral_native_homogeneous_coordinates', U0.denominator == U1.denominator == 1)
    U0, U1 = int(U0), int(U1)
    a, b, cc, d = 166884076, 34305871, 2768313, 569074
    D, E = a*q+b*qp, cc*q+d*qp
    P, R = a*U0+b*U1, cc*U0+d*U1
    check('positive_full_chart_coefficients', min(q, qp, D, E) > 0)
    check('coefficient_matrix_unimodular', a*d-b*cc == 1)
    check('native_chart_determinant', U0*qp-U1*q == -1)
    check('physical_chart_determinant_minus_one', P*E-R*D == -1)
    delta = Q(1, 16384)
    vl, vr = 1-delta, 1+delta
    A = D+E

    def x(v):
        v = Q(v)
        return Q(P*v+R, D*v+E)

    x1, xlo, xhi = x(1), x(vr), x(vl)
    check('whole_collar_denominator_positive', D*vl+E > 0)
    check('physical_endpoint_order', xlo < x1 < xhi)
    check('unchanged_native_parent', Q(b+d, a+cc) == Q(previous['native_parent_w'])
          and previous['shift60_u'] == '1' and previous['shift61_used'] is False)
    H = delta/(A*(A-D*delta))
    Hright = delta/(A*(A+D*delta))
    check('supremum_formula_attained_at_left_v', xhi-x1 == H)
    check('right_endpoint_displacement_formula', x1-xlo == Hright)
    check('correct_supremum_side', H > Hright > 0)
    check('uncancelled_full_denominator_formula', H == Q(1, A*(16384*A-D))
          and Hright == Q(1, A*(16384*A+D)))
    check('modulus_domain_exact', 0 < H <= 1)

    y = Q(int(original['y_num']), int(original['y_den']))
    Y = arb(physical['fresh_Y_ball_absolute_precision_retained'])
    check('positive_retained_height_scale', Y > 1)
    z_y = arb(smooth['original_window_coordinate'])
    displacement_at_parent = Y*ball(x1-y)
    zlo = z_y+Y*ball(xlo-y)
    zhi = z_y+Y*ball(xhi-y)
    normalized_union = zlo.union(zhi)
    check('entire_normalized_window_via_monotone_endpoints', normalized_union > -1 and normalized_union < 1)
    check('anchor_inside_same_convex_window', z_y > -1 and z_y < 1)

    hb = ball(H)
    derivative_bound = Y+1+5/Y
    smooth_osc = derivative_bound*hb
    phi_osc = hb*(arb(3)/2-hb.log())
    budget_ball = smooth_osc+phi_osc
    # This EXACT dyadic endpoint is a conservative bound for every oscillation.
    budget_upper = budget_ball.upper()
    check('complete_oscillation_budget_positive', budget_upper > 0 and phi_osc > 0)
    check('physical_modulus_monotone_domain', hb > 0 and hb < 1)
    M = 1 // H
    check('physical_harmonic_cutoff_exact', M <= 1/H < M+1)
    check('complete_infinite_tail_integral_bound', Q(1, 4*M) <= H/2)
    check('physical_harmonic_head_log_bound', ball(M).log() <= -(hb.log()).lower())

    point_lo, point_hi = map(arb, previous['parent_bounds'])
    point_lower, point_upper = point_lo.lower(), point_hi.upper()
    check('complete_input_point_strictly_negative', point_lower < point_upper < 0
          and previous['parent_sign'] == -1)
    uniform_lower_ball = point_lower-budget_upper
    uniform_upper_ball = point_upper+budget_upper
    uniform_lower, uniform_upper = uniform_lower_ball.lower(), uniform_upper_ball.upper()
    check('uniform_negative_with_outward_rounding', uniform_lower < uniform_upper < 0)
    check('oscillation_strictly_smaller_than_point_margin', budget_upper < -point_upper)

    # Arithmetic consistency of the inherited complete point construction.
    # This is NOT a fresh proof of the old anchor transport or Green supplier.
    scale = 10**int(smooth['smooth_floor_places'])
    C_lo = ball(Q(int(smooth['smooth_floor']), scale))
    C_hi = ball(Q(int(smooth['smooth_floor'])+1, scale))
    Jlo, Jhi = map(arb, previous['complete_source_bounds'])
    check('complete_source_endpoints_ordered', Jlo < Jhi)
    inherited_pad = arb(previous['transport_error_used']).upper()+arb(previous['complete_Green_error_used']).upper()
    reassembled_lo = C_lo-Jhi+displacement_at_parent-inherited_pad
    reassembled_hi = C_hi-Jlo+displacement_at_parent+inherited_pad
    check('inherited_point_contains_directed_metadata_reassembly',
          reassembled_lo > point_lower and reassembled_hi < point_upper)

    # Independent exact-rational chart diagnostics. The analytic monotonicity
    # proof above, rather than these samples, covers all real v in the collar.
    samples = {Q(1)+delta*Q(j, 128) for j in range(-128, 129)}
    rng = random.Random(722)
    for j in range(256):
        denominator = rng.randrange(1, 1 << 31)
        numerator = rng.randrange(-denominator, denominator+1)
        samples.add(Q(1)+delta*Q(numerator, denominator))
    max_sample_displacement = Q(0)
    for v in sorted(samples):
        den = D*v+E
        xv = x(v)
        dx = xv-x1
        check('sample_positive_full_denominator', den > 0)
        check('sample_exact_signed_chart_displacement', dx == -(v-1)/(A*den))
        check('sample_exact_supremum_bound', abs(dx) <= H)
        check('sample_exact_physical_interval', xlo <= xv <= xhi)
        check('sample_native_chart_composition', xv == Q(U0+U1*Q(b*v+d, a*v+cc), q+qp*Q(b*v+d, a*v+cc)))
        check('sample_exact_inverse_chart', Q(R-E*xv, D*xv-P) == v)
        max_sample_displacement = max(max_sample_displacement, abs(dx))
    check('sample_attains_true_supremum', max_sample_displacement == H)

    # Boundary diagnostics for the proof's two ingredients and actual finite
    # partial sums supplemented by an ENTIRE infinite-tail range bound.
    # No such finite sum is used for the physical collar or the point value.
    steps = {Q(1, 2**j) for j in range(9)}
    for m in [1, 2, 3, 7, 16, 31, 64, 127]:
        center, eps = Q(1, m), Q(1, 32*m*m)
        steps.update(h for h in [center-eps, center, center+eps] if 0 < h <= 1)
    positions = [Q(-3, 2), Q(-1, 100), Q(0), Q(1, 100), Q(1, 2), Q(99, 100), Q(1), Q(7, 3)]
    K = 256
    boundary_cases = 0
    worst_ratio = arb(0)
    for h in sorted(steps):
        m = 1 // h
        check('boundary_floor_cutoff', m <= 1/h < m+1)
        check('boundary_floor_lower_bound', m >= 1/(2*h))
        tail_cap = Q(1, 4*m)
        check('boundary_entire_tail_cap', tail_cap <= h/2)
        harmonic = sum((Q(1, n) for n in range(1, m+1)), Q(0))
        check('boundary_harmonic_log_bound', ball(harmonic) < 1+ball(1/h).log()+arb('1e-100'))
        mod = ball(h)*(arb(3)/2-ball(h).log())
        envelope = ball(h*harmonic+tail_cap)
        check('boundary_complete_head_tail_within_target', envelope < mod)
        for position in positions:
            for sign in [-1, 1]:
                step = sign*h
                db2 = abs(periodic_b2(position+step)-periodic_b2(position))
                check('boundary_periodic_B2_slope_and_range', db2 <= min(h, Q(1, 4)))
                finite = Q(0)
                for n in range(1, K+1):
                    term = periodic_b2(n*(position+step))-periodic_b2(n*position)
                    check('boundary_each_weighted_term_bound', abs(term) <= min(n*h, Q(1, 4)))
                    finite += term/Q(n*n)
                # This cap covers every n>K; it is not a truncated Phi claim.
                diagnostic_complete_cap = ball(abs(finite)+Q(1, 4*K))
                check('boundary_partial_sum_plus_entire_tail', diagnostic_complete_cap < mod)
                ratio = diagnostic_complete_cap/mod
                if ratio > worst_ratio:
                    worst_ratio = ratio
                boundary_cases += 1

    signed_replacements = {
        'left': previous['retained_R718_signed_left'],
        'omitted_r632_cutoff_increment': previous['retained_R719_signed_R632'],
        'omitted_r608_cutoff_increment': previous['retained_R720_signed_R608'],
        'omitted_r602_cutoff_increment': {k: previous[k] for k in [
            'signed_head', 'complete_tail_bounds', 'complete_tail_sign',
            'complete_geometric_remainder', 'complete_integral_remainder']},
    }
    check('every_occurrence_retained_in_output',
          set(previous['other_sixteen_exact_strings']) | set(signed_replacements) == set(previous['all_twenty_occurrences']))

    result = {
        'round': 722,
        'verdict': 'PASS: conditional written universal root-free collar and directed arithmetic',
        'claim': 'For every real v with |v-1|<=1/16384, F(x(v))<0, subject to the retained point, source identity and derivative/window hypotheses.',
        'independence': {
            'producer_r722_files_read_before_result': [],
            'producer_r722_files_read_at_all': [],
            'historical_python_sources_executed': False,
            'other_agents_or_oracle_calls': False,
            'Lean_builds_or_git_commits': False,
            'write_targets': [str(OUT/'collar_review.py'), str(OUT/'collar_review.json')],
            'original_read_only_repository_commit_supplied_by_user': COMMIT,
            'original_commit_source_realization_verified': False,
            'source_scope': 'Eight pinned bounded historical files; old signed-tail calculations accepted from independent r721 review, not recomputed.',
        },
        'runtime': {'python': sys.version.split()[0], 'python_executable': PYTHON,
                    'python_flint': flint.__version__, 'Arb_precision_bits': PRECISION},
        'dependency_sha256': hashes,
        'dependency_bytes': byte_sizes,
        'inherited_r721_dependency_sha256_not_reread': previous['dependency_sha256'],
        'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'conditional_hypotheses': [
            'The complete original F equals G-Phi, with Phi(x)=sum_{n>=1} B2({n*x})/n^2 and B2(t)=t^2-t+1/6; the normalization is essential.',
            'On the original convex W={x: |Y*(x-(Y-alpha))|<=1}, G is differentiable and |G_prime|<=Y+1+5/Y.',
            'The retained absolute-precision Y ball contains the original positive fixed-height scale Y.',
            'The retained original_window_coordinate ball contains Y*(y-(Y-alpha)) for exactly the original rational y.',
            'The independent r721 complete parent_bounds enclose F(x(1)); all twenty occurrences, signed replacements, both original equations and literal original-pair N remain valid as retained.',
        ],
        'written_universal_proof': {
            'B2_periodic_slope_and_range': [
                'On [0,1], B2_prime(t)=2*t-1 lies in [-1,1]. B2(0)=B2(1), so its periodic extension is continuous.',
                'Partition any finite real segment at its finitely many integer crossings and sum the Lipschitz bounds; |B2({s})-B2({t})|<=|s-t| globally, including crossings.',
                'The exact range on a period is [-1/12,1/6], hence also |B2({s})-B2({t})|<=1/4.',
            ],
            'complete_Phi_modulus': [
                '|B2|<=1/6 implies uniform absolute convergence of the entire defining series by comparison with sum 1/(6*n^2); differences pass to the full infinite series.',
                'For 0<h<=1 and |s-t|<=h, each weighted difference is <=min(h/n,1/(4*n^2)). Set M=floor(1/h)>=1.',
                'The harmonic head is <=h*H_M<=h*(1+log M)<=h*(1+log(1/h)), using H_M<=1+integral_1^M dt/t.',
                'The ENTIRE tail n=M+1,...,infinity is <=(1/4)*sum_{n>M}1/n^2<=(1/4)*integral_M^infinity dt/t^2=1/(4*M).',
                'For t=1/h>=1, floor(t)>=t/2 (separate 1<=t<2 and t>=2), so 1/(4*M)<=h/2.',
                'Thus |Phi(s)-Phi(t)|<=h*(3/2+log(1/h)). For h=0 the difference is zero. No terminal or uncomputed infinite tail is discarded.',
                'm_prime(h)=1/2+log(1/h)>0 on (0,1]; hence the same bound at the supremum H controls every smaller physical displacement.',
            ],
            'exact_physical_supremum': [
                'The homogeneous integer coordinates satisfy U0*qprev-U1*q=-1. The coefficient matrix determinant is 1, giving P*E-R*D=-1 exactly.',
                'D,E>0 and v>=1-delta>0 make every literal denominator D*v+E positive. x_prime(v)=-1/(D*v+E)^2, so x is strictly decreasing.',
                'Writing A=D+E gives x(1+t)-x(1)=-t/[A*(A+D*t)] with BOTH full physical denominators retained.',
                'For t>=0, t/[A*(A+D*t)] is increasing; for t=-s<=0, s/[A*(A-D*s)] is increasing in s. The left-v endpoint has the larger displacement.',
                'The exact attained supremum is H=delta/[A*(A-D*delta)]=1/[A*(16384*A-D)], attained at v=1-delta; the other endpoint has Hright=1/[A*(16384*A+D)].',
            ],
            'entire_original_window': [
                'Use z(x)=Y*(x-(Y-alpha))=z_y+Y*(x-y), with z_y supplied by r519/smooth.json. Subtract the exact rational y BEFORE Arb conversion.',
                'The two directed endpoint balls z(x(1+delta)), z(x(1-delta)) both lie strictly between -1 and 1. Y>0 and x monotone imply the entire collar lies in W.',
                'The segment joining x(1) and any collar point stays in the same convex W, so the retained derivative bound applies throughout that segment.',
            ],
            'uniform_negative_interval': [
                '|G(x(v))-G(x(1))|<=(Y+1+5/Y)*H by the mean value bound on the convex original window.',
                '|F(x(v))-F(x(1))|<=(Y+1+5/Y)*H+H*(3/2+log(1/H))=:B by F=G-Phi and the complete modulus.',
                'Take the OUTWARD dyadic upper endpoint B_plus of the Arb enclosure of B. If L,U are the outward endpoints of the complete retained point enclosure, every collar value lies in [L-B_plus,U+B_plus].',
                'The directed upper endpoint of U+B_plus is strictly negative. This proves the claim for ALL real v in the closed collar, conditional on the stated original hypotheses.',
            ],
        },
        'exact_chart': {
            'native_center_stage': c['stage'], 'native_center_r': c['r'],
            'q': str(q), 'qprev': str(qp), 'U0': str(U0), 'U1': str(U1),
            'coefficient_matrix': [[a, b], [cc, d]],
            'D': str(D), 'E': str(E), 'P': str(P), 'R': str(R),
            'determinant': -1, 'delta': rational_record(delta),
            'v_interval': [rational_record(vl), rational_record(vr)],
            'x1': rational_record(x1), 'physical_interval': [rational_record(xlo), rational_record(xhi)],
            'literal_denominators_unreduced': {
                'at_v_left': {'numerator': str(D*16383+E*16384), 'denominator': '16384'},
                'at_v_one': {'numerator': str(A), 'denominator': '1'},
                'at_v_right': {'numerator': str(D*16385+E*16384), 'denominator': '16384'},
                'all_v': 'D*v+E, with full physical D and E recorded above',
            },
            'supremum_physical_displacement': rational_record(H),
            'opposite_endpoint_displacement': rational_record(Hright),
            'harmonic_split_M_floor_one_over_H': str(M),
            'entire_tail_integral_upper': rational_record(Q(1, 4*M)),
        },
        'directed_bounds': {
            'physical_supremum_H': bounds(hb),
            'log_one_over_H': bounds(-hb.log()),
            'Y_times_H': bounds(Y*hb),
            'derivative_allowance_beyond_Y_times_H': bounds((1+5/Y)*hb),
            'G_oscillation': bounds(smooth_osc),
            'complete_Phi_modulus': bounds(phi_osc),
            'complete_oscillation_budget': bounds(budget_ball),
            'budget_outward_dyadic_upper': bounds(budget_upper),
            'point_lower_endpoint': bounds(point_lower),
            'point_upper_endpoint': bounds(point_upper),
            'uniform_lower_endpoint': bounds(uniform_lower),
            'uniform_upper_endpoint': bounds(uniform_upper),
            'negative_uniform_margin': bounds(-uniform_upper),
            'budget_over_point_negative_margin': bounds(budget_ball/(-point_upper)),
            'normalized_window_left_physical_endpoint': bounds(zlo),
            'normalized_window_right_physical_endpoint': bounds(zhi),
            'normalized_window_union': bounds(normalized_union),
            'normalized_window_margin_to_boundary': bounds(1-abs(normalized_union)),
            'parent_displacement_from_original_y_times_Y': bounds(displacement_at_parent),
            'metadata_reassembly_lower': bounds(reassembled_lo),
            'metadata_reassembly_upper': bounds(reassembled_hi),
        },
        'retained_complete_point_evidence': {
            'parent_bounds_literal': previous['parent_bounds'],
            'complete_source_bounds_literal': previous['complete_source_bounds'],
            'finite_grid_retained': previous['finite_grid_retained'],
            'finite_serialized_radius_retained': previous['finite_serialized_radius_retained'],
            'all_twenty_occurrences': previous['all_twenty_occurrences'],
            'other_sixteen_exact_strings': previous['other_sixteen_exact_strings'],
            'four_complete_signed_replacements': signed_replacements,
            'complete_Green_error_used': previous['complete_Green_error_used'],
            'transport_error_used': previous['transport_error_used'],
            'original_y': rational_record(y),
            'original_window_coordinate_literal': smooth['original_window_coordinate'],
            'fresh_Y_ball_absolute_precision_retained': physical['fresh_Y_ball_absolute_precision_retained'],
            'both_original_equations_retained_as_hypotheses': True,
            'original_equations_rederived_or_source_verified_in_this_review': False,
            'literal_N': previous['literal_N'],
            'literal_N_scope': 'N is the original same-pair gap cutoff; do not replace physical_gap by the collar radius H or by a normalized/chart gap.',
            'both_full_pair_denominators': 'For any original pair in this chart, abs(x(v2)-x(v1))=abs(v2-v1)/[(D*v1+E)*(D*v2+E)]. Keep both literal full denominators.',
            'native_parent_w': previous['native_parent_w'],
            'shift60_u': previous['shift60_u'], 'shift61_used': False,
            'metadata_reassembly_status': 'Arithmetic consistency only; old complete source/Green/transport hypotheses remain inherited, not freshly established.',
        },
        'diagnostics_not_universal_proof': {
            'exact_chart_sample_count': len(samples),
            'uniform_grid_sample_count': 257,
            'additional_seeded_rational_samples_requested': 256,
            'random_seed': 722,
            'chart_checks_per_sample': 6,
            'sample_max_displacement_equals_exact_supremum': True,
            'modulus_step_count': len(steps),
            'modulus_steps_exact': [rational_record(h) for h in sorted(steps)],
            'modulus_positions_exact': [rational_record(p) for p in positions],
            'modulus_boundary_case_count': boundary_cases,
            'finite_terms_per_boundary_example': K,
            'complete_difference_tail_cap_after_K': rational_record(Q(1, 4*K)),
            'worst_diagnostic_complete_cap_over_modulus': bounds(worst_ratio),
            'physical_Phi_or_old_tails_recomputed': False,
            'scope': 'Exact rational chart samples, periodic B2 crossings, reciprocal-cutoff boundaries, and finite sums WITH complete tail caps are diagnostics; the written real-variable proof is universal.',
        },
        'missing_same_pair_location_alternative': {
            'original_pair_excluded': False,
            'collar_physical_set': 'C=[x(1+delta),x(1-delta)]',
            'required_missing_statement': 'For every remaining admissible ORIGINAL SAME PAIR (s,t), with both original equations and the original literal N, prove s in C OR t in C; alternatively rule out every case in which BOTH avoid C.',
            'explicit_unresolved_cases_for_s_less_than_t_in_W': [
                's<t<x(1+delta): both original roots lie below the physical collar.',
                'x(1-delta)<s<t: both original roots lie above the physical collar.',
                's<x(1+delta)<x(1-delta)<t: the same pair straddles the entire root-free collar.',
            ],
            'explanation': 'A root-free interval can lie strictly between two roots, or away from both. The collar proves neither the same-pair location alternative nor uniqueness, nor exclusion of the original pair. Points at the collar endpoints are already excluded.',
        },
        'rejected_shortcuts': {
            'finite_tail_omission': 'REJECT: all n>M in Phi are bounded by the entire integral tail; all twenty point-source occurrences are inherited intact.',
            'replaced_denominator': 'REJECT: use (D*v1+E)*(D*v2+E), not q, q^2, a normalized denominator or a cancelled symbolic stand-in.',
            'shift61': 'REJECT: the imported complete point is exactly native parent v=1, retained shift60_u=1; no shift61 substitution is made.',
            'weak_fake_Lean_wrapper': 'REJECT: an arithmetic Boolean, opaque hypothesis wrapper, unproved supplier or finite sample theorem is not a Lean realization of the original analytic source, universal modulus or collar.',
        },
        'evidence_levels': {
            'conditional_written_universal_proof': True,
            'directed_Arb_arithmetic_and_exact_rational_diagnostics': True,
            'Lean_kernel_acceptance_claimed': False,
            'original_analytic_source_realization_verified': False,
            'unconditional_RH_or_original_pair_exclusion_claimed': False,
            'limitation': 'This is a complete conditional written collar proof and numerical review, not a new original-source or Lean realization; inherited suppliers and both original equations are not re-proved here.',
        },
    }
    result['checks'] = dict(sorted(counts.items()))
    result['total_checks'] = sum(counts.values())
    result['seconds'] = time.perf_counter()-started
    command = f'{PYTHON} -B {OUT}/collar_review.py'
    result['verification_command'] = command
    result['successful_completion_exit_code'] = 0
    # Only the two requested artifacts are ever written. No temporary report.
    (OUT/'collar_review.json').write_text(json.dumps(result, indent=2, ensure_ascii=True)+'\n')
    print('PASS conditional uniform collar; original pair NOT excluded; Lean/source realization NOT established')
    print('H =', hb.str(28))
    print('complete oscillation budget =', budget_ball.str(28))
    print('uniform outward interval = [', uniform_lower.str(28), ',', uniform_upper.str(28), ']')
    print(f'checks={result["total_checks"]}; exact_chart_samples={len(samples)}; modulus_boundary_cases={boundary_cases}')
    print(f'exit=0; seconds={result["seconds"]:.3f}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
