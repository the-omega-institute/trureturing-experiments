"""Complete historical right-tail refinement and original shift59 consumer.

Conditional analytic source and same-root suppliers remain premises.
No signed acquisition, Lean build, or kernel acceptance occurs here.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
INPUT = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
SOURCE = 'b500acdcf746283f6168c498ab2750b04347ed1c4ad427cb26bb9624f422b62f'
MAIN = '8603a6cfdc0acb80be1c1a397df2ef00b04aba4f'


def ck(v, key):
    assert v, key
    C[key] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def st(x, digits=180): return x.str(digits, more=True)
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def tight(x):
    mid = x.mid().str(1000, radius=False, more=True)
    rad = abs(x-arb(mid)).upper()
    radius = (rad*(1+arb('1e-80'))).str(100, radius=False, more=True)
    ck(arb(radius) > rad, 'serialization_radius_includes_midpoint_conversion')
    encoded = '['+mid+' +/- '+radius+']'
    ck(arb(encoded).contains(x), 'complete_ball_serialized_outward')
    return encoded


def W(j):
    T = (arb(j)/360).exp()
    return 5*T**3*(-T).exp()/(17280*(1-(-T).exp())**2)


def R(j):
    T = (arb(j)/360).exp()
    ck(T > 3, 'tail_envelope_decreasing_domain')
    return 5*(-T).exp()*(T*T+2*T+2)/(192*(1-(-T).exp())**2)


def main():
    paths = ['r519/input.json', 'r694/refined_source.json',
        'r695/shift59_return.json', 'r695/right_head_tail_proposal.json',
        'r643/refined_source.json', 'r645/refined_source.json',
        'r657/refined_source.json', 'r519/smooth.json',
        'r558/joint_supplier.json', 'r611/native_child.json',
        'r664/twenty_eight_integral_return.json']
    pins = {p: sha(ROOT/p) for p in paths}
    inp, old, prior, proposal, mesh1, mesh2, cut = map(rd, paths[:7])
    ck(pins[paths[0]] == INPUT == old['input_sha256'], 'literal_original_input')
    ck(pins[paths[1]] == SOURCE == prior['source_sha256'], 'unchanged_complete_R694_input')
    ck(proposal['dependency_sha256'][paths[1]] == SOURCE, 'proposal_same_original_source')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
        (496, 512, '1/360', '3*pi/8'), 'full_global_source_parameters')
    ck(mesh1['old_even_weight'] == mesh2['old_even_weight'] == '1/2',
       'two_literal_half_weight_mesh_refinements')
    ck(mesh1['right'] == 1176 and mesh2['right'] == 2352 and
       mesh1['K_bits'] == mesh2['K_bits'] == 488, 'actual_right_coset_K488')
    ck(cut['old_K_bits'] == 488 and cut['K_bits'] == 496 and cut['last_j'] < 0,
       'separate_K488_to_K496_difference_tail')
    ck(old['error_components']['source'] == cut['error_components']['source'],
       'separate_cutoff_increment_retained')
    ck(old['error_components']['right'] == mesh2['error_components']['right'],
       'historical_complete_right_component')
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(abs(aq) < 1, 'original_physical_coefficient_range')

    # Finite symbolic checks accompany the written uniform tail argument.
    x, T = s.symbols('x T', real=True, positive=True)
    b2, b3 = x*x-x+s.Rational(1, 6), x**3-3*x*x/2+x/2
    for v in [0, 1, s.Rational(1, 2)]:
        ck(abs(b2.subs(x, v)) <= s.Rational(1, 6), 'B2_extrema')
    for v in [0, 1, (3-s.sqrt(3))/6, (3+s.sqrt(3))/6]:
        ck(abs(b3.subs(x, v)) < s.Rational(1, 8), 'B3_extrema')
    ck(Q(1, 6)+Q(1, 24) == Q(5, 24), 'uniform_n_ge_one_coefficient_cap')
    ck(Q(5, 24)*Q(1, 720) == Q(5, 17280), 'half_factor_and_weight_one_over_360')
    ck(Q(5, 17280)*90 == Q(5, 192), 'same_coset_density90')
    envelope = T**3*s.exp(-T)/(1-s.exp(-T))**2
    ck(s.simplify(T*s.diff(envelope, T)/envelope-
        (3-T-2*T/(s.exp(T)-1))) == 0, 'exact_log_envelope_derivative')
    ck(s.simplify(s.diff(-s.exp(-T)*(T*T+2*T+2), T)-
        T*T*s.exp(-T)) == 0, 'full_infinite_integral_primitive')
    ctx.prec = 60000
    oldcap, head, remainder = R(2352), W(2356), R(2356)
    candidate = head+remainder
    ck(arb(old['error_components']['right']).contains(oldcap), 'saved_R2352_reproduced')
    ck(0 < candidate < arb('1.110738213237522e-297') < oldcap,
       'entire_omitted_tail_strictly_improved')
    ck(candidate.overlaps(arb(proposal['proposed_complete_right_bound'])),
       'proposed_full_head_plus_tail_reproduced')
    # These finite checks are supplemental, not a substitute for the integral proof.
    for j in range(2356, 2440, 4):
        ck(W(j+4) < W(j), 'actual_coset_envelope_decreases')
        ck(W(j+4)+R(j+4) < R(j), 'one_more_head_preserves_complete_remainder')

    errors = dict(old['error_components'])
    errors['right'] = st(candidate.upper())
    ck(len(errors) == 20, 'all_twenty_analytic_components')
    for key, value in errors.items():
        ck(arb(value) > 0, 'each_analytic_component_positive')
        if key != 'right':
            ck(value == old['error_components'][key], 'other_nineteen_strings_byte_identical')
    finite = arb(old['finite_grid'])
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    raw = finite+arb(0, analytic.upper())
    encoded = tight(raw)
    # Only the current serialization is unioned into its own reconstruction.
    # The superseded source is used below solely as a nesting comparison.
    effective = raw.union(arb(encoded))
    oldanalytic = sum((arb(v).upper() for v in old['error_components'].values()), arb(0))
    oldeffective = (finite+arb(0, oldanalytic.upper())).union(arb(old['complete_source']))
    ck(oldeffective.contains(effective), 'same_entire_source_strictly_nested')
    source = dict(old)
    source['inherited_signed_acquisition_sha256'] = source.pop('acquisition_sha256')
    source.update({'scope': 'conditional complete source with historical right head-plus-tail bound',
        'program_sha256': sha(Path(__file__)), 'previous_source_sha256': SOURCE,
        'replacement_components': ['right'],
        'replacement_kind': 'complete unsigned first-head plus infinite strict remainder',
        'error_components': errors, 'analytic_radius': st(analytic),
        'complete_source': encoded, 'source_arithmetic_bits': 60000,
        'new_signed_nodes': 0, 'new_indices_added': 0, 'signed_added_block': '0',
        'historical_integrand_K_bits': 488, 'global_integrand_K_bits': 496,
        'historical_right_last_included_j': 2352, 'first_strict_omitted_j': 2356,
        'right_coset_index_step': 4, 'right_coset_coordinate_spacing': '1/90',
        'first_head_absolute_cap': st(head), 'complete_after_head_tail': st(remainder),
        'old_coarse_complete_source_unioned_into_fine': False,
        'verified_metric_delta': 0})
    for key in ['finite_grid', 'serialized_finite_radius', 'raw_finite_radius',
                'reconstructed_R630_parts', 'reconstruction_stages',
                'reverse_conversion_explicit_radius', 'full_infinite_source_tail_retained',
                'literal_N_changed', 'fixed_T0_changed']:
        ck(source[key] == old[key], 'original_finite_and_reverse_uncertainty_byte_identical')
    ck('baseline_reverse_conversion_allowance' in source['reconstructed_R630_parts'],
       'explicit_reverse_conversion_leaf')
    (HERE/'refined_source.json').write_text(json.dumps(source, indent=2)+'\n')

    sm, phy, native, barrier = map(rd, paths[7:])
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    B, H = 5*q+q0, Q(34*q+7*q0, 5*q+q0)
    beta, ac = 29675+77057*H, 1759243+4568222*H
    D13, P13 = 2768313*q+569074*q0, 2768313*U0+569074*U1
    D59, P59 = 164115763*q+33736797*q0, 164115763*U0+33736797*U1
    phys = lambda v: Q(P59*v+P13, D59*v+D13)
    tf = lambda v: (4568222*v+77057)/(ac*v+beta)
    inv = lambda t: (77057-ab(beta)*t)/(ab(ac)*t-4568222)
    ck(U1*q-U0*q0 == 1 and P59*D13-P13*D59 == -1, 'negative_physical_orientation')
    ck(4568222*beta-77057*ac == -1, 'negative_supplier_derivative')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    ck(Q(int(inp['A']), int(inp['S'])) == yc % 1, 'same_original_source_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'both_full_original_physical_coefficient_denominators')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'absolute_4037_place_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
        sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())

    def level(point, supplier=effective):
        d = ab(point-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*d < 1, 'same_original_fixed_T0_window')
        transport = abs(d)*(arb(31)/2-abs(d).log())
        return smooth-supplier+Y*d+arb(0, green)+arb(0, transport.upper())

    parent = phys(Q(1))
    Dparent = D59+D13
    nativew = Q(34305871, 166884076)
    ck(parent == (U0+U1*nativew)/(q+q0*nativew), 'original_shift59_parent')
    previous, value = level(parent, oldeffective), level(parent)
    ck(previous.contains(0) and previous.contains(value), 'old_parent_contains_refined_level')
    for observed, saved in zip([previous.lower(), previous.upper()], prior['parent_level_bounds']):
        ck(abs(observed-arb(saved)) < arb('1e-470'), 'unmodified_old_parent_reproduced')
    ck(value < 0 and value.upper() < arb('-3.766e-297'), 'complete_original_parent_strictly_negative')
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    dp = 5*arb(Dparent)/Y
    Up = arb(Dparent)*(Y-2-5/Y-arb(Dparent).log())+2*arb(Dparent).log()-c-1
    Kp = -2*arb(Dparent).log()+c+arb(2).log()+dp+1
    ck(dp < arb(1)/4 and Up+Kp > 1, 'original_parent_straddle_domain')
    window = Up+(2*arb(Dparent)).log()-(Up+Kp).log()
    magnitude = -(abs(value)/2).log()
    ck(magnitude < window, 'complete_parent_no_straddling')

    alpha = Q(5*U0+U1, B)
    fa = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    aa = ((-fa.upper()-2*E2)*arb(B)**2/Y).lower()
    bb = ((-fa.lower()+2*E2)*arb(B)**2/Y).upper()
    ck(ab(ac)*aa-4568222 > 0 and ab(ac)*bb-4568222 > 0, 'entire_inverse_band_pole_free')
    vl, vu = inv(bb), inv(aa)
    oldlo, oldhi = map(arb, prior['actual_shifted_return_band'])
    ck(oldlo < vl < vu < oldhi, 'independently_inverted_complete_band_nested')
    ck(0 < vl < vu < 1, 'both_original_shift59_roots_below_one')
    lam0 = arb(B)*(Y-2-arb(B).log())
    ck((ab(ac)*ab(prior['safe_shifted_return_band'][0])+ab(beta))*lam0 > 2**47,
       'same_root_K59_strict_decrease_threshold_retained')
    nextlo, nexthi = vl/(1-vl), vu/(1-vu)
    ck(0 < nextlo < nexthi, 'licensed_complete_shift60_chart')
    D60, P60 = D59+D13, P59+P13
    ck(P60*D13-P13*D60 == -1, 'shift60_negative_orientation')
    for k in range(1, 33):
        u = Q(k, 7)
        v = u/(1+u)
        ck(phys(v) == Q(P60*u+P13, D60*u+D13), 'same_original_physical_point_in_next_chart')
        ck(tf(v) == (4645279*u+77057)/((1788918+4645279*H)*u+beta),
           'same_original_supplier_argument_in_next_chart')
        ck(59+1/v == 60+1/u, 'same_original_V14')
    for l, h in [(Q(1, 4), Q(1, 2)), (Q(1, 3), Q(3, 4)), (Q(2, 3), Q(5, 6))]:
        gap = phys(l)-phys(h)
        ck(0 < gap < Q(1, 2), 'positive_original_physical_gap')
        ck(h-l == gap*(D59*l+D13)*(D59*h+D13), 'both_full_physical_denominators')
        ck(tf(l)-tf(h) == B*B*gap, 'original_physical_supplier_gap')
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(Q(1, 2) <= N*gap < 1, 'literal_physical_N')
        terminal = Q(1, 4*N*(h-l))
        ck(terminal*(D59*l+D13)*(D59*h+D13) == Q(1, 4)/(N*gap),
           'same_physical_terminal_tail_invariant')
    ck(prior['retained_necessary_gap_log_lower'] == barrier['necessary_gap_log_lower'] and
       arb(barrier['necessary_gap_log_lower']) > arb('3.57218044054884e4094'),
       'stronger_inherited_gap_barrier_retained')
    for path, digest in pins.items():
        ck(sha(ROOT/path) == digest, 'all_fixed_inputs_unchanged')
    out = {'scope': 'conditional complete original shift59 parent after right-tail refinement',
        'fixed_main_input': MAIN, 'program_sha256': sha(Path(__file__)), 'dependency_sha256': pins,
        'input_sha256': INPUT, 'old_source_sha256': SOURCE,
        'new_complete_source_sha256': sha(HERE/'refined_source.json'),
        'updated_error_components_sha256': hashlib.sha256(json.dumps(errors, sort_keys=True).encode()).hexdigest(),
        'right_complete_bound': errors['right'], 'right_unsigned_saving': st(oldcap-candidate),
        'head_bound': st(head), 'strict_after_head_remainder': st(remainder),
        'parent_return_v': '1', 'parent_native_w': str(nativew),
        'parent_physical_denominator_digits': len(str(Dparent)),
        'parent_original_H_denominator_digits': len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'old_parent_level_bounds': [st(previous.lower()), st(previous.upper())],
        'parent_level_bounds': [st(value.lower()), st(value.upper())],
        'parent_level': tight(value), 'parent_sign': -1, 'parent_contains_zero': False,
        'parent_straddle_excluded': True, 'parent_straddle_log_window_lower': st(window.lower()),
        'parent_straddle_log_magnitude_upper': st(magnitude.upper()),
        'actual_original_t_band': [st(aa), st(bb)],
        'actual_shift59_return_band': [st(vl.lower()), st(vu.upper())],
        'licensed_next_shift60_band': [st(nextlo.lower()), st(nexthi.upper())],
        'next_shift60_native_parent': str(Q(34874945, 169652389)),
        'actual_same_root_side_of_parent': -1,
        'analytic_radius': st(analytic), 'finite_radius': source['serialized_finite_radius'],
        'reverse_conversion_radius': source['reverse_conversion_explicit_radius'],
        'necessary_gap_log_lower': barrier['necessary_gap_log_lower'],
        'finite_grid_unchanged': True, 'other_nineteen_strings_unchanged': True,
        'all_twenty_allowances_retained': True, 'superseded_source_unioned_into_candidate': False,
        'both_original_equations_retained': True, 'literal_N_changed': False, 'fixed_T0_changed': False,
        'integral_terms_retained': 30, 'raw_offsets_retained': 14,
        'physical_realization_verified': False, 'original_pair_excluded': False,
        'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ['right_complete_bound', 'parent_level_bounds',
        'actual_shift59_return_band', 'licensed_next_shift60_band', 'analytic_radius',
        'finite_radius', 'total_assertions']}, indent=2))


if __name__ == '__main__': main()
