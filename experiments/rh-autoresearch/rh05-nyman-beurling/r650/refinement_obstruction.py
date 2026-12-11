"""Complete radius-model obstruction and an unacquired next bank proposal.

The scalar model is conditional on the inherited infinite source supplier.
No additional signed nodes are acquired by this program.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
STAGES = [('omitted_r611_cutoff_increment',464,472,'r636',-28623),
          ('omitted_r606_cutoff_increment',448,456,'r638',-27580),
          ('omitted_r596_cutoff_increment',424,432,'r640',-26042),
          ('omitted_r588_cutoff_increment',400,408,'r640',-24517),
          ('omitted_r605_cutoff_increment',440,448,'r638',-27065)]


def ck(v,s):
    assert v,s
    COUNT[s] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v): return v.str(180,more=True)


def main():
    ctx.prec = 60000
    src,level = read('r650/refined_source.json'),read('r650/fixed_parent_level.json')
    inp = read('r519/input.json')
    ck(sha(ROOT/'r650/refined_source.json')==level['source_sha256'], 'same_source_bound_to_parent')
    lo,hi = map(arb,level['level_bounds'])
    ck(lo<0<hi and lo+hi<0,'unresolved_negative_center_without_full_string_radius_rounding')
    # Lower and upper endpoint strings enclose exact endpoints independently.
    # Therefore hi.lower()/2 is a conservative lower bound on (R-|m|)/2.
    threshold = hi.lower()/2
    ranked = sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),reverse=True)
    B2 = sum((v for v,_ in ranked[:2]),arb(0))
    ck(B2<threshold, 'any_two_analytic_components_cannot_separate_in_additive_radius_model')
    finite_radius = arb(src['finite_grid']).rad().upper()
    allranked = sorted([*ranked,(finite_radius,'actual_serialized_finite_radius')],reverse=True)
    B2all = sum((v for v,_ in allranked[:2]),arb(0))
    ck(B2all<threshold, 'any_two_components_even_allowing_finite_radius_cannot_separate')
    for B in (B2,B2all):
        ck(hi.lower()-2*B>0,'residual_positive_endpoint_floor_after_optimal_signed_replacement')
    spec = spec_from_file_location('discrepancy650',ROOT/'r563/denominator_discrepancy.py')
    disc = module_from_spec(spec)
    spec.loader.exec_module(disc)
    A,S = int(inp['A']),int(inp['S'])
    aa = ab(Q(int(inp['a_num']),int(inp['a_den'])))
    proposal = []
    remaining = arb(0)
    for key,ob,nb,oldround,last in STAGES:
        old = read(f'{oldround}/refined_source.json')['stages'][key]
        ck((old['old_bits'],old['new_bits'],old['last_j'])==(ob,nb,last),
           'actual_historical_last_endpoint_from_acquired_source')
        budget = disc.budget(Q(A,S),2**nb)
        C2,C3,n0 = ab(budget['C2']),ab(budget['C3']),arb(2**ob+1)
        mean = arb(2**nb-2**ob)/(12*arb(S)**2)
        def tail(j):
            T = (arb(j)/90).exp()
            ck(n0*T>3,'complete_historical_tail_monotonicity')
            return (C2+mean+abs(aa)*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        ck(arb(src['error_components'][key]).overlaps(tail(last)),
           'actual_inherited_quarter_weight_tail_reconstructed')
        end = last
        while not tail(end)<arb('1e-294'): end += 1
        ck(tail(end)<arb('1e-294')<tail(end-1),'minimal_next_complete_tail_endpoint')
        remaining += tail(end).upper()
        proposal.append({'debit':key,'old_bits':ob,'new_bits':nb,'old_last_j':last,
            'first_j':last+1,'last_j':end,'nodes':end-last,'coordinate_spacing':'1/90',
            'actual_weight':'1/360','complete_residual_upper':st(tail(end).upper())})
    ck({s[0] for s in STAGES}=={k for _,k in ranked[:5]},'next_bank_targets_five_largest_remaining_analytic_components')
    removable = sum((v for v,_ in ranked[:5]),arb(0))
    nominal_upper = hi-removable+remaining
    ck(nominal_upper<0, 'zero_shift_prospective_budget_sufficient_before_new_serialization')
    # This is a condition on a future acquired value, never a promised sign.
    # New finite/source serialization must also be included in the actual test.
    out = {'scope':'conditional fixed additive radius model; next signed bank not acquired',
        'program_sha256':sha(Path(__file__)),
        'dependency_sha256':{p:sha(ROOT/p) for p in ('r650/refined_source.json',
            'r650/fixed_parent_level.json','r519/input.json','r563/denominator_discrepancy.py',
            'r636/refined_source.json','r638/refined_source.json','r640/refined_source.json')},
        'threshold_lower':st(threshold.lower()),'largest_two_analytic_sum':st(B2),
        'two_analytic_obstruction_margin_lower':st((threshold-B2).lower()),
        'largest_two_including_finite':[(key,st(v)) for v,key in allranked[:2]],
        'two_any_obstruction_margin_lower':st((threshold-B2all).lower()),
        'positive_endpoint_floor_two_analytic':st((hi.lower()-2*B2).lower()),
        'positive_endpoint_floor_two_any':st((hi.lower()-2*B2all).lower()),
        'next_five_historical_banks':proposal,'proposed_nodes':sum(p['nodes'] for p in proposal),
        'five_old_debits_sum':st(removable),'five_complete_residuals_sum':st(remaining),
        'zero_shift_prospective_upper':st(nominal_upper),
        'sufficient_future_signed_correction_lower_threshold_before_serialization':st(nominal_upper.upper()),
        'future_actual_signed_values_acquired':False,'new_finite_and_source_serialization_still_required':True,
        'other_fifteen_debits_must_remain':True,'all_physical_obligations_must_remain':True,
        'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'refinement_obstruction.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('threshold_lower','two_analytic_obstruction_margin_lower',
        'two_any_obstruction_margin_lower','next_five_historical_banks','proposed_nodes',
        'zero_shift_prospective_upper','total_assertions')},indent=2))


if __name__=='__main__': main()
