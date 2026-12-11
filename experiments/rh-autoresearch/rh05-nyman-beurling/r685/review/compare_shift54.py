"""Compare independently implemented finite shift54 support and tail proposal.

Python >=3.12, python-flint 0.8.0 and SymPy. Inputs follow this file.
This certifies neither the infinite physical realization nor a Lean theorem.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROUND = HERE.parent
ROOT = ROUND.parent
SEALED = 'bfc00da7a5aba87b63b0d0f23ea2e87b26289951905359d4fcbf9ad83a5fae5e'
C = Counter()


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text())
def ck(x, label):
    assert x, label
    C[label] += 1
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x): return x.str(180, more=True)


def main():
    ctx.prec = 60000
    p = read(ROUND/'shift54_return.json')
    i = read(HERE/'independent_shift54.json')
    proposal = read(HERE/'independent_shift54_proposal.json')
    ck(sha(HERE/'independent_shift54.py') == SEALED == i['program_sha256'],
       'sealed_independent_source_binding')
    ck(sha(ROUND/'shift54_return.py') == p['program_sha256'], 'producer_source_binding')
    ck(sha(HERE/'independent_shift54_proposal.py') == proposal['program_sha256'],
       'independent_proposal_source_binding')
    for result in (p, i, proposal):
        for path, digest in result['dependency_sha256'].items():
            ck(sha(ROOT/path) == digest, 'actual_input_bindings')
    ck(p['numerator_chain'] == i['numerator_chain'], 'all_fifteen_numerators_match')
    ck(p['safe_shifted_return_band'] == i['safe_shift54_band'], 'same_outward_safe_rectangle')
    for broad, narrow in zip(p['actual_shifted_return_band'], i['actual_shift54_band']):
        ck(arb(broad).contains(arb(narrow)), 'independent_original_root_endpoints_contained')
    for broad, narrow in zip(p['original_t_band'], i['physical_t_band']):
        ck(arb(broad).contains(arb(narrow)), 'independent_original_t_endpoints_contained')
    for key in ('sharp_joint_lambda_coefficient', 'literal_N_tail_upper',
                'complete_analytic_radius', 'parent_straddle_log_window_lower'):
        ck(arb(p[key]).contains(arb(i[key])), 'independent_directed_quantity_contained')
    for a, b in zip(p['parent_level_bounds'], i['parent_level_bounds']):
        ck(arb(a).contains(arb(b)), 'independent_complete_parent_endpoints_contained')
    ck(p['parent_level_contains_zero'] and i['parent_level_contains_zero'],
       'next_parent_has_no_verified_sign')
    ck(Q(p['complete_K54_derivative_debit']) == Q(i['complete_derivative_bound'])
       == Q(52776558133653, 2) < 2**45, 'same_complete_derivative_estimate')
    ck(p['K54_derivative_error_bound'] == i['K54_derivative_error_bound'] == 2**45,
       'same_derivative_ceiling')
    ck(p['explicit_common_M_endpoint_debit'] == i['explicit_common_M_endpoint_debit']
       == '9012/343', 'explicit_original_same_M_debit')
    for key in ('integral_terms', 'raw_offsets', 'physical_orientation',
                'all_twenty_allowances_retained', 'original_pair_excluded',
                'Lean_acceptance_claimed', 'parent_physical_denominator_digits',
                'parent_original_H_denominator_digits'):
        ck(p[key] == i[key], 'same_mathematical_scope')
    ck(p['next_parent_native_w'] == i['parent_native_w'] == '31460501/153042511',
       'literal_original_next_parent_coordinate')
    src = read(ROOT/'r684/refined_source.json')
    ck(len(src['error_components']) == 20, 'all_twenty_analytic_allowances')
    for v in src['error_components'].values(): ck(arb(v) > 0, 'every_allowance_positive')
    ck(hashlib.sha256(json.dumps(src['error_components'], sort_keys=True).encode()).hexdigest()
       == p['error_components_sha256'], 'all_current_allowance_strings_byte_exact')
    ck(arb(p['actual_finite_radius']).contains(arb(i['finite_radius'])),
       'full_serialized_finite_radius_preserved')
    spec = spec_from_file_location('independent_shift54', HERE/'independent_shift54.py')
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    L, U = map(Q, p['safe_shifted_return_band'])
    pairs = mod.ordered(L, U)
    low = [-1, None, 0, None, -2, None, -1, None, -2, None, 0, None, -4, None]
    high = [None, 1, None, 1, None, 1, None, 1, None, 1, None, 0, None, 1]
    Cphi = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    debit = arb(0)
    costs = []
    for j, ((d, e), lo, hi) in enumerate(zip(pairs, low, high)):
        ck(0 < d < e, 'ordered_complete_ratio_pair')
        if j < 13:
            ck(3*d > e, 'first_thirteen_single_sign_kernels')
        else:
            ck(3*d < e and ab(Q(56, 27)*e**3/(e-d)) < 8*ab(e)**2,
               'complete_terminal_kernel_split')
        if lo is not None: ck(ab(d).log()+1-c-ab(e) > lo, 'oriented_gsec_lower')
        if hi is not None:
            ck(-c < hi if j == 13 else ab(e).log()+1-c-ab(d) < hi, 'oriented_gsec_upper')
        chosen = -lo if j % 2 == 0 else hi
        costs.append(chosen+8*Cphi*ab(e)**2)
        debit = ab(e/d**2)*(debit+costs[-1])
    ck(debit.overlaps(arb(p['finite_joint_debit'])), 'complete_recursive_oriented_debit')
    ck(debit < arb(i['absolute_recursive_debit']), 'independent_absolute_debit_is_conservative')
    for actual, saved in zip(costs[1:], p['secant_costs_2_through_14']):
        ck(actual.overlaps(arb(saved)), 'every_retained_recursive_cost')
    ck(arb(p['necessary_gap_log_lower']).contains(arb(i['independent_necessary_gap_lower'])),
       'independent_gap_bound_inside_serialized_ball')
    ck(p['retained_necessary_gap_log_lower'] == i['retained_necessary_gap_log_lower']
       and arb(p['necessary_gap_log_lower']) < arb(i['retained_necessary_gap_log_lower']),
       'stronger_inherited_barrier_preserved')
    v,H,k,lam=sp.symbols('v H k lam',positive=True)
    K,DK,Phi0,smooth,integral=sp.symbols('K DK Phi0 smooth integral')
    s=k+1/v
    A13=(29675+77057*H)*s+8418+21859*H
    Ak=v*A13
    literal=3*v**2*(K-Phi0)-v*DK+smooth+integral
    correct=-v*(DK-A13*lam)+3*v**2*(K-Phi0)+smooth+integral
    wrong=-v*(DK+A13*lam)+3*v**2*(K-Phi0)+smooth+integral
    ck(sp.expand(correct-literal-Ak*lam)==0,
       'uniform_correct_signed_lambda_coefficient')
    ck(sp.expand(wrong-literal-Ak*lam+2*Ak*lam)==0,
       'opposite_signed_lambda_bracket_differs_by_twice_Ak_lambda')
    ck(sp.diff(correct,Phi0)==-3*v**2,
       'constant_Phi0_derivative_term_retained')
    ell=max(abs(ab(L).log()).upper(),abs(ab(U).log()).upper())
    generic=2*ab(U)**2+ab(U)*2**42+(2*ell+3)*ab(U)+ab(Q(1,2))+4/ab(L)
    ck(generic<ab(Q(52776558133653,2)), 'general_actual_return_derivative_envelope_below_coarse_bound')
    ck(arb(p['uniform_derivative_debit_evaluated']).contains(generic), 'independent_uniform_derivative_value_contained')
    ck(p['uniform_derivative_bound']=='2*U^2+U*R+(2*max(abs(log L),abs(log U))+3)*U+1/2+4/L',
       'uniform_derivative_formula_has_all_terms')
    candidate = p['next_signed_node_candidate']
    selected=proposal['selected_candidate']
    ck(candidate['indices']==selected['indices']==[-27567,-27566]
       and candidate['weight']=='1/360' and candidate['nodes']==2, 'precise_two_node_proposal')
    ck(candidate['component']==selected['component']=='omitted_r606_cutoff_increment',
       'same_original_single_replacement_component')
    for key in ('old_bits','new_bits','C2','C3'):
        ck(candidate[key]==selected[key], 'exact_historical_stage_budget_and_cutoff')
    ck(candidate['old_last_j']==selected['current_last_j']==-27568,
       'first_unacquired_node_preserved')
    ck(candidate['coordinates']==[str(Q(j,90)) for j in candidate['indices']],
       'exact_original_historical_coordinates')
    picked=selected['comparisons'][-1]
    for value, independent in (
        (candidate['old_complete_tail'], selected['old_tail']),
        (candidate['new_complete_tail'], picked['remaining_tail']),
        (candidate['unsigned_radius_saving'], picked['unsigned_saving']),
        (candidate['unsigned_margin_over_parent_upper'], picked['margin'])):
        ck(arb(value).contains(arb(independent)), 'independent_full_tail_proposal_contained')
    ck(arb(selected['comparisons'][0]['unsigned_saving'])<arb(p['single_radius_separation_threshold'])
       <arb(picked['unsigned_saving']), 'two_nodes_first_meet_full_upper_threshold')
    ck(all(not z['single_stage_unsigned_separation_possible'] or z['minimal_nodes']>=2
       for z in proposal['candidates']), 'minimum_two_nodes_among_seven_tested_stages')
    ck(arb(candidate['new_complete_tail'])<arb('8.65819267221798e-296')
       and arb(candidate['unsigned_margin_over_parent_upper'])>arb('2.72462145049637e-296'),
       'displayed_tail_and_margin_directed_bounds')
    ck(not candidate['actual_signed_nodes_acquired'] and not candidate['parent_sign_proved']
       and not proposal['source_changed'], 'unsigned_proposal_not_source_acquisition')
    result = {'scope': 'same-family finite comparison; infinite source, reciprocity and original suppliers remain premises',
              'program_sha256': sha(Path(__file__)), 'independent_source_sha256': SEALED,
              'producer_source_sha256': sha(ROUND/'shift54_return.py'),
              'producer_result_sha256': sha(ROUND/'shift54_return.json'),
              'independent_result_sha256': sha(HERE/'independent_shift54.json'),
              'independent_proposal_source_sha256': sha(HERE/'independent_shift54_proposal.py'),
              'independent_proposal_result_sha256': sha(HERE/'independent_shift54_proposal.json'),
              'complete_oriented_debit': st(debit), 'general_actual_derivative_envelope':st(generic), 'original_pair_excluded': False,
              'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
              'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'comparison_shift54.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                      'complete_oriented_debit': result['complete_oriented_debit']}, indent=2))


if __name__ == '__main__': main()
