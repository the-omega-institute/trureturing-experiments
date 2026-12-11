"""Compare two finite shift52 implementations and the complete next-node budget.

Python >=3.12, python-flint 0.8.0 and SymPy are required; install with
python -m pip install python-flint==0.8.0 sympy. Paths follow this file.
This is a shared-Arb, same-family audit, not physical realization or Lean.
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
SEALED = '7bbee37883f09596e9ae01954323efea62715d627257ad83370dc2ad90bd87c4'
COUNT = Counter()

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(p, label):
    assert p, label
    COUNT[label] += 1

def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator

def st(x): return x.str(180, more=True)
def read(p): return json.loads(p.read_text())

def main():
    ctx.prec = 60000
    independent = HERE/'independent_shift52.py'
    producer = ROUND/'shift52_return.py'
    i = read(HERE/'independent_shift52.json')
    p = read(ROUND/'shift52_return.json')
    ck(sha(independent) == SEALED == i['program_sha256'], 'sealed_independent_source')
    ck(sha(producer) == p['program_sha256'], 'current_producer_source_binding')
    for paths in (i['input_sha256'], p['dependency_sha256']):
        for path, digest in paths.items():
            ck(sha(ROOT/path) == digest, 'all_actual_inputs_bound')
    ck(p['fixed_main_input'] == i['fixed_main_input'] == '054ed5803a2c8a75a6722ee644ddaba59e24be6f',
       'same_read_only_main_snapshot')
    ck(p['numerator_chain'] == i['numerator_chain'], 'all_fifteen_numerators')
    ck(p['safe_shifted_return_band'] == i['safe_band'], 'same_outward_safe_rectangle')
    for broad, narrow in zip(p['actual_shifted_return_band'], i['actual_band']):
        ck(arb(broad).contains(arb(narrow)), 'independent_whole_root_endpoints_contained')
    ck(arb(p['sharp_joint_lambda_coefficient']).contains(arb(i['sharp_joint_coefficient'])),
       'independent_sharp_coefficient_contained')
    ck(Q(p['complete_K52_derivative_debit']) == Q(i['derivative_error_rational'])
       == Q(2330964650913059, 200) < 2**44, 'complete_exact_derivative_debit')
    ck(p['K52_derivative_error_bound'] == i['K52_derivative_error_bound'] == 2**44,
       'same_derivative_ceiling')
    ck(Q(p['explicit_common_M_endpoint_debit']) == Q(9012, 343) < 49,
       'explicit_original_endpoint_E0_debit')
    ck(i['both_original_equations_retained'] and i['actual_interval_only']
       and not p['supplier_rectangle_extension_claimed'], 'original_two_root_supplier_scope')
    for key in ('all_twenty_allowances_retained', 'integral_terms', 'raw_offsets',
                'literal_N_changed', 'fixed_T0_changed', 'physical_realization_verified',
                'original_pair_excluded', 'Lean_acceptance_claimed', 'verified_metric_delta'):
        ck(p[key] == i[key], 'same_conditional_scope')
    src = read(ROOT/'r680/refined_source.json')
    ck(len(src['error_components']) == 20, 'all_twenty_current_allowances')
    for value in src['error_components'].values():
        ck(arb(value) > 0, 'each_complete_allowance_positive')
    ck(hashlib.sha256(json.dumps(src['error_components'], sort_keys=True).encode()).hexdigest()
       == p['error_components_sha256'], 'all_twenty_strings_exact')
    spec = spec_from_file_location('current_shift52', producer)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    L, U = map(Q, p['safe_shifted_return_band'])
    pairs = m.pairs(L, U)
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    low = [-1,None,0,None,-2,None,-1,None,-2,None,0,None,-4,None]
    high = [None,1,None,1,None,1,None,1,None,1,None,0,None,1]
    debit = arb(0)
    costs = []
    for j, ((d,e), lo, hi, coarse) in enumerate(zip(pairs,low,high,i['absolute_integer_g_bounds'])):
        ck(0 < d < e, 'complete_ordered_pair')
        if j < 13:
            ck(3*d > e, 'first_thirteen_kernel_signs')
        else:
            ck(3*d < e and ab(Q(56,27)*e**3/(e-d)) < 8*ab(e)**2,
               'last_complete_reciprocal_split')
        if lo is not None:
            ck(ab(d).log()+1-c-ab(e) > lo, 'actual_oriented_g_lower')
        if hi is not None:
            ck(-c < hi if j == 13 else ab(e).log()+1-c-ab(d) < hi,
               'actual_oriented_g_upper')
        chosen = -lo if j % 2 == 0 else hi
        ck(chosen <= coarse, 'oriented_cost_bounded_by_independent_integer_cost')
        cost = chosen+8*C*ab(e)**2
        costs.append(cost)
        debit = ab(e/d**2)*(debit+cost)
    ck(debit.overlaps(arb(p['finite_joint_debit'])), 'complete_oriented_debit_recomputed')
    ck(debit < arb(i['coarse_joint_debit']), 'independent_absolute_debit_conservative')
    for exact, saved in zip(costs[1:],p['secant_costs_2_through_14']):
        ck(exact.overlaps(arb(saved)), 'each_complete_recursive_cost')
    ck(arb(p['necessary_gap_log_lower']).contains(arb(i['necessary_gap_log_lower'])),
       'independent_gap_lower_inside_serialized_ball')
    ck(arb(p['retained_necessary_gap_log_lower']) > arb(p['necessary_gap_log_lower']),
       'stronger_inherited_barrier_retained')
    ck(arb(p['literal_N_tail_upper']).contains(arb(i['literal_N_tail_upper'])),
       'physical_N_tail_matches')
    for broad,narrow in zip(p['parent_level_bounds'], i['parent_level_bounds']):
        ck(arb(broad).contains(arb(narrow)), 'independent_complete_parent_endpoint_contained')
    ck(p['parent_level_contains_zero'] and i['parent_contains_zero'], 'no_next_parent_sign')
    ck(p['next_parent_native_w'] == i['parent_native_w'] == '30322353/147505885', 'same_native_parent')
    for key, expected in (('parent_physical_denominator_digits',1464),
                          ('parent_original_H_denominator_digits',4099)):
        ck(p[key] == i[key] == expected, 'complete_original_denominator')
    for a in range(1,12):
        l = L+(U-L)*Q(a,25)
        u = L+(U-L)*Q(a+1,25)
        sy,sz = 52+1/u,52+1/l
        ck(sy < sz and 1/(sz-52) == l and 1/(sy-52) == u,
           'same_root_actual_interval_correspondence')
    candidate = i['next_one_node_candidate']
    ck(candidate['component'] == 'omitted_new_cutoff_increment'
       and candidate['old_bits'] == 408 and candidate['new_bits'] == 416
       and candidate['first_j'] == candidate['last_j'] == -25017
       and candidate['nodes'] == 1, 'one_historical_node_only')
    ck(candidate['coordinate'] == str(Q(-25017,90)) and candidate['weight'] == '1/360',
       'exact_current_node_coordinate_and_weight')
    stage = read(ROOT/'r653/refined_source.json')['stages'][candidate['component']]
    original = read(ROOT/'r519/input.json')
    n0 = arb(2**408+1)
    mu = Q(2**416-2**408,12*int(original['S'])**2)
    aq = Q(int(original['a_num']),int(original['a_den']))
    D = ab(stage['C2'])+ab(mu)+abs(ab(aq))*ab(stage['C3'])/(3*n0)
    def remainder(j):
        T = (arb(j)/90).exp()
        ck(n0*T > 3, 'complete_discrete_half_line_monotone')
        return D*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
    old,new = remainder(-25018),remainder(-25017)
    ck(arb(src['error_components'][candidate['component']]).contains(old), 'old_full_tail_reproduced')
    ck(arb(candidate['new_complete_tail']).contains(new), 'new_full_tail_reproduced')
    ck(new < arb('7.60546069975901e-296'), 'outward_new_tail_ceiling')
    saving = old-new
    margin = saving-arb(p['single_radius_separation_threshold'])
    ck(margin > 0 and margin.overlaps(arb(candidate['unsigned_margin_over_parent_upper'])),
       'full_parent_upper_threshold_counted_once')
    ck(not candidate['actual_signed_node_acquired'], 'unsigned_candidate_not_source_acquisition')
    out = {'scope':'same-family finite comparison; original infinite source and AC suppliers remain premises',
           'program_sha256':sha(Path(__file__)), 'independent_source_sha256':SEALED,
           'producer_source_sha256':sha(producer),
           'producer_result_sha256':sha(ROUND/'shift52_return.json'),
           'independent_result_sha256':sha(HERE/'independent_shift52.json'),
           'complete_oriented_debit':st(debit), 'candidate_tail_upper':st(new.upper()),
           'unsigned_candidate_margin':st(margin),
           'actual_signed_node_acquired':False, 'original_pair_excluded':False,
           'physical_realization_verified':False, 'Lean_acceptance_claimed':False,
           'assertions':dict(COUNT), 'total_assertions':sum(COUNT.values())}
    (HERE/'comparison_shift52.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'checks':out['total_assertions'], 'debit':out['complete_oriented_debit'],
                      'unsigned_margin':out['unsigned_candidate_margin']},indent=2))

if __name__ == '__main__': main()
