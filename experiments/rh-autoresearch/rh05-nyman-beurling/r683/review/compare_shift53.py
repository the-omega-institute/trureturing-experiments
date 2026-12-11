"""Compare independently implemented finite shift53 support and tail proposal.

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

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROUND = HERE.parent
ROOT = ROUND.parent
SEALED = '0b98d211b03b452bd2668eb41c4d8826d101fce248a5ba4ec77b2fa15139b6bb'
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
    p = read(ROUND/'shift53_return.json')
    i = read(HERE/'independent_shift53.json')
    proposal = read(HERE/'independent_shift53_proposal.json')
    ck(sha(HERE/'independent_shift53.py') == SEALED == i['program_sha256'],
       'sealed_independent_source_binding')
    ck(sha(ROUND/'shift53_return.py') == p['program_sha256'], 'producer_source_binding')
    ck(sha(HERE/'independent_shift53_proposal.py') == proposal['program_sha256'],
       'independent_proposal_source_binding')
    for result in (p, i, proposal):
        for path, digest in result['dependency_sha256'].items():
            ck(sha(ROOT/path) == digest, 'actual_input_bindings')
    ck(p['numerator_chain'] == i['numerator_chain'], 'all_fifteen_numerators_match')
    ck(p['safe_shifted_return_band'] == i['safe_shift53_band'], 'same_outward_safe_rectangle')
    for broad, narrow in zip(p['actual_shifted_return_band'], i['actual_shift53_band']):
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
    ck(Q(p['complete_K53_derivative_debit']) == Q(i['complete_derivative_bound'])
       == Q(589338232507811, 2) < 2**49, 'same_complete_derivative_estimate')
    ck(p['K53_derivative_error_bound'] == i['K53_derivative_error_bound'] == 2**49,
       'same_derivative_ceiling')
    ck(p['explicit_common_M_endpoint_debit'] == i['explicit_common_M_endpoint_debit']
       == '9012/343', 'explicit_original_same_M_debit')
    for key in ('integral_terms', 'raw_offsets', 'physical_orientation',
                'all_twenty_allowances_retained', 'original_pair_excluded',
                'Lean_acceptance_claimed', 'parent_physical_denominator_digits',
                'parent_original_H_denominator_digits'):
        ck(p[key] == i[key], 'same_mathematical_scope')
    ck(p['next_parent_native_w'] == i['parent_native_w'] == '30891427/150274198',
       'literal_original_next_parent_coordinate')
    src = read(ROOT/'r682/refined_source.json')
    ck(len(src['error_components']) == 20, 'all_twenty_analytic_allowances')
    for v in src['error_components'].values(): ck(arb(v) > 0, 'every_allowance_positive')
    ck(hashlib.sha256(json.dumps(src['error_components'], sort_keys=True).encode()).hexdigest()
       == p['error_components_sha256'], 'all_current_allowance_strings_byte_exact')
    ck(arb(p['actual_finite_radius']).contains(arb(i['finite_radius'])),
       'full_serialized_finite_radius_preserved')
    spec = spec_from_file_location('current_shift53', ROUND/'shift53_return.py')
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    L, U = map(Q, p['safe_shifted_return_band'])
    pairs = mod.pairs(L, U)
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
    candidate = p['next_three_node_candidate']
    ck(candidate['indices'] == [-29671, -29670, -29669]
       and candidate['weight'] == '1/360', 'precise_three_node_proposal')
    # The independent post-seal implementation computes the same entire tail.
    selected = proposal['node_count_comparison'][2]
    ck(proposal['selected_nodes'] == candidate['indices']
       and proposal['replacement_component'] == candidate['component'],
       'same_precise_acquisition_proposal')
    for value, independent in (
        (candidate['old_complete_tail'], proposal['old_complete_tail']),
        (candidate['new_complete_tail'], selected['complete_tail']),
        (candidate['unsigned_radius_saving'], selected['unsigned_saving']),
        (candidate['unsigned_margin_over_parent_upper'], selected['unsigned_margin'])):
        ck(arb(value).overlaps(arb(independent)), 'independent_full_tail_proposal_matches')
    ck(not candidate['actual_signed_nodes_acquired'] and not candidate['parent_sign_proved'],
       'unsigned_proposal_not_source_acquisition')
    result = {'scope': 'same-family finite comparison; infinite source, reciprocity and original suppliers remain premises',
              'program_sha256': sha(Path(__file__)), 'independent_source_sha256': SEALED,
              'producer_source_sha256': sha(ROUND/'shift53_return.py'),
              'producer_result_sha256': sha(ROUND/'shift53_return.json'),
              'independent_result_sha256': sha(HERE/'independent_shift53.json'),
              'independent_proposal_source_sha256': sha(HERE/'independent_shift53_proposal.py'),
              'independent_proposal_result_sha256': sha(HERE/'independent_shift53_proposal.json'),
              'complete_oriented_debit': st(debit), 'original_pair_excluded': False,
              'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
              'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'comparison_shift53.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                      'complete_oriented_debit': result['complete_oriented_debit']}, indent=2))


if __name__ == '__main__': main()
