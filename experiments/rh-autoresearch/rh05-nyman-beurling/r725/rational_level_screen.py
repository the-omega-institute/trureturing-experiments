"""Conditional complete rational-level screening for the literal Bernoulli source.

Requires Python >=3.12 and python-flint. Infinite-series and physical-source
bridges remain written mathematical premises. Arb checks only finite suppliers.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()


def ck(p, label):
    assert p, label
    C[label] += 1


def ab(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator


def st(x):
    return x.str(120, more=True)


def rd(p):
    return json.loads((ROOT / p).read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def bern(x):
    u = x - x.numerator // x.denominator
    return u*u-u+Q(1, 6)


def scalar_diagnostics():
    ctx.prec = 512
    branches = Counter()
    for b in [1, 2, 7, 19]:
        for a in map(Q, ['-20', '-2', '0', '1/4', '2']):
            logstar = b*ab(a)-1
            star = logstar.exp()
            for ratio in map(Q, ['1/32', '1/2', '1', '2', '128']):
                T = star*ab(ratio)
                if ratio <= 1:
                    bound = T*((-T.log())/b+ab(a))
                    branches['endpoint'] += 1
                else:
                    bound = star/b
                    branches['interior'] += 1
                for fraction in map(Q, ['1/1024', '1/7', '1/2', '3/4']):
                    t = T*ab(fraction)
                    value = t*((-t.log())/b+ab(a))
                    if ratio*fraction == 1:
                        ck(abs(value-bound) < star*arb('1e-100'),
                           'scalar_envelope_equality_at_interior_maximum')
                    else:
                        ck(value < bound, 'complete_scalar_envelope_in_both_regimes')
                ck(abs(star*((-star.log())/b+ab(a))-star/b) < star*arb('1e-100'),
                   'critical_value_exact_identity_diagnostic')
                ck(abs((-star.log()-1)/b+ab(a)) < arb('1e-100'),
                   'stationary_derivative_identity_diagnostic')
    # Independent small exact heads, including integer seams and negative r.
    for b in [1, 2, 3, 5, 8, 13]:
        for a in [-b-1, 0, 1, b-1, b+1]:
            r = Q(a, b)
            B = r.denominator
            for K in [2, 3, 7, 31]:
                t = Q(1, B*K)
                head = Q(0)
                for n in range(1, K+1):
                    u = n*r - (n*r).numerator // (n*r).denominator
                    s = Q(1) if n % B == 0 else 2*u-1
                    direct = (bern(n*r)-bern(n*(r-t)))/(n*n*t)
                    ck(direct == s/n-t, 'exact_rational_left_head_with_seams')
                    head += direct
                cap = Q(1, 4*K*t)
                cb = 3*arb(B)/2+((2*arb(B)).log()+1)/B
                ck(abs(ab(head)-(-ab(t).log())/B)+ab(cap) < cb,
                   'complete_cusp_radius_contains_finite_head_and_whole_tail_cap')
    return dict(branches)


def physical_instance():
    ctx.prec = 60000
    point = rd('r721/signed_cutoff_tail.json')
    prev = rd('r723/left_window.json')
    source = rd('r696/refined_source.json')
    for obj in [point, prev, rd('r724/signed_secant.json')]:
        for p, digest in obj['dependency_sha256'].items():
            ck(sha(ROOT/p) == digest, 'fixed_inherited_suppliers')
    components = source['error_components']
    ck(len(components) == 20 and components == point['all_twenty_original_components'],
       'all_twenty_original_occurrences_byte_exact')
    signed = ['left', 'omitted_r632_cutoff_increment',
              'omitted_r608_cutoff_increment', 'omitted_r602_cutoff_increment']
    ck(set(signed) | set(point['sixteen_untargeted_components']) == set(components)
       and not set(signed) & set(point['sixteen_untargeted_components']),
       'four_signed_and_sixteen_other_occurrences_exactly_once')
    ck(point['finite_radius_retained'] == source['serialized_finite_radius']
       and point['reverse_conversion_explicit_radius_retained'] == source['reverse_conversion_explicit_radius'],
       'finite_and_reverse_conversion_radii_retained')
    ck(point['both_original_equations_retained'] and point['both_anchored_errors_retained']
       and point['literal_N'] == 'ceil(1/(2Delta))' and not point['shift61_used'],
       'same_original_pair_N_anchors_chart')
    native = rd('r611/native_child.json')['centers'][-1]
    q, q0 = int(native['q']), int(native['qprev'])
    U0 = Q(*map(int, native['r']))*q
    ck(U0.denominator == 1, 'native_numerator_exact')
    U0 = int(U0)
    U1, rem = divmod(U0*q0+1, q)
    ck(rem == 0 and U1*q-U0*q0 == 1, 'original_unimodular_chart')
    D, E = 166884076*q+34305871*q0, 2768313*q+569074*q0
    P, R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
    ck(D > 0 and E > 0 and P*E-R*D == -1, 'full_chart_negative_orientation')
    x = lambda v: (P*Q(v)+R)/(D*Q(v)+E)
    Y = arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(Y.rad() < 1 and Y > arb('4e2631'), 'original_absolute_precision_Y')
    m, M = Y-1-5/Y, Y+1+5/Y
    diameter = 2/Y
    inp = rd('r519/input.json')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    sc = arb(rd('r519/smooth.json')['original_window_coordinate'])
    flo, fhi = map(arb, point['complete_parent_level_bounds'])
    rows = []
    for v in map(Q, ['7/8', '6/7', '17/20', '4/5', '169/200']):
        r = x(v)
        B = r.denominator
        ck(B == D*v.numerator+E*v.denominator, 'reduced_full_physical_denominator')
        d = r-x(1)
        ck(d == (1-v)/((D*v+E)*(D+E)) > 0,
           'exact_full_denominator_positive_displacement')
        ds = ab(d)
        omega = ds*(arb(3)/2-ds.log())
        upper = fhi+M*ds+omega
        lower = flo+m*ds-omega
        coord = sc+Y*ab(r-yc)
        ck(-arb('.072') < coord < -arb('.071'), 'actual_anchor_in_original_W')
        cb = 3*arb(B)/2+((2*arb(B)).log()+1)/B
        logstar = B*(cb-m)-1
        logallow = logstar-arb(B).log()
        ck(diameter < arb(1)/(2*B), 'entire_left_W_inside_rational_cusp_domain')
        ck(logstar < diameter.log(), 'complete_scalar_maximum_is_interior')
        row = {'v': str(v), 'denominator_digits': len(str(B)),
               'autocorrelation_denominator_digits': len(str(((1000*r+1)/(2001*r+2)).denominator)),
               'denominator_sha256': hashlib.sha256(str(B).encode()).hexdigest(),
               'exact_displacement_sha256': hashlib.sha256(str(d).encode()).hexdigest(),
               'physical_displacement': st(ds), 'window_coordinate': st(coord),
               'complete_transport_lower': st(lower.lower()),
               'complete_transport_upper': st(upper.upper()),
               'negative_level_certified': bool(upper < 0),
               'log_complete_cusp_allowance': st(logallow),
               'log_critical_t': st(logstar)}
        if upper < 0:
            eps = -upper.upper()
            ck(logallow < eps.log(), 'complete_cusp_allowance_below_actual_negative_margin')
            row['certified_margin'] = st(eps)
            row['log_margin'] = st(eps.log())
        rows.append(row)
    chosen = rows[2]
    ck(chosen['v'] == '17/20' and chosen['negative_level_certified'], 'chosen_actual_rational_level_strictly_negative')
    ck(arb(chosen['complete_transport_upper']) < arb('-1.40146406287098e-297'),
       'outward_decimal_actual_level_bound')
    ck(arb(chosen['log_complete_cusp_allowance']) < arb('-1e4095'),
       'symbolic_full_cusp_allowance_less_than_exp_minus_1e4095')
    ck(arb('-1e4095') < arb('1e-300').log(), 'cusp_allowance_less_than_1e_minus_300')
    ck(arb(chosen['complete_transport_upper'])+arb('1e-300') < arb('-1.40046406287098e-297'),
       'uniform_outward_screen_bound')
    # Unsigned modulus is a reusable, already sufficient comparison route.
    ck(arb(1)/2-m < arb('1e-300').log(), 'unsigned_complete_modulus_already_suffices_at_same_anchor')
    ck(not rows[3]['negative_level_certified'] and not rows[4]['negative_level_certified'],
       'closer_levels_not_acquired_by_this_transport')
    edge = x(Q(17, 20))
    for v in map(Q, ['1/10', '4/5', '17/20', '7/8', '1', '2']):
        ck(x(v)-edge == -(v-Q(17,20))/((D*v+E)*(D*Q(17,20)+E)),
           'exact_root_side_identity_with_full_denominators')
        ck((x(v) <= edge) == (v >= Q(17,20)), 'strict_legal_chart_side')
    retained = {k:point[k] for k in [
        'complete_parent_level_bounds', 'left_center_retained', 'left_radius_retained',
        'r632_center_retained', 'r632_radius_retained', 'r608_center_retained',
        'r608_radius_retained', 'complete_signed_cutoff_bounds', 'finite_radius_retained',
        'reverse_conversion_explicit_radius_retained', 'retained_gap_barrier',
        'sixteen_untargeted_components', 'literal_N']}
    return {'anchor_rows': rows, 'chosen_v': '17/20', 'Y': st(Y), 'm': st(m),
            'M': st(M), 'whole_W_diameter': st(diameter),
            'all_twenty_original_components': components, 'signed_occurrences': signed,
            'retained_point_data': retained,
            'conditional_covered_set': 'W intersect (-infinity,x60(17/20)]',
            'uniform_outward_upper': '-1.40046406287098e-297',
            'conditional_original_root_side': '0 < l < h < 17/20',
            'both_original_equations_retained': True, 'both_anchored_errors_retained': True,
            'full_denominators_retained': True, 'shift61_used': False,
            'gap_barrier_needed_for_screen': False,
            'cusp_exponential_materialized': False,
            'rational_screen_needed_for_same_anchor_sign_exclusion': False}


def main():
    branches = scalar_diagnostics()
    physical = physical_instance()
    deps = ['r724/signed_secant.json', 'r723/left_window.json',
            'r721/signed_cutoff_tail.json', 'r696/refined_source.json',
            'r611/native_child.json', 'r558/joint_supplier.json',
            'r519/input.json', 'r519/smooth.json']
    out = {'scope': 'conditional written complete actual-rational-level screen',
           'scalar_branches_exercised': branches, 'physical': physical,
           'dependency_sha256': {p: sha(ROOT/p) for p in deps},
           'program_sha256': sha(Path(__file__)), 'checks': dict(C),
           'total_checks': sum(C.values()), 'physical_source_realization_verified': False,
           'Lean_acceptance_claimed': False, 'original_pair_excluded': False,
           'verified_milestone_delta': 0}
    (HERE/'rational_level_screen.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'checks': out['total_checks'], 'anchors': [
        {k:r[k] for k in ['v', 'negative_level_certified', 'complete_transport_upper',
                         'denominator_digits', 'log_complete_cusp_allowance']}
        for r in physical['anchor_rows']], 'covered': physical['conditional_covered_set']}, indent=2))


if __name__ == '__main__':
    main()
