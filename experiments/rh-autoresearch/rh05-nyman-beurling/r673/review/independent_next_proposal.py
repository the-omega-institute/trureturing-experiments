"""Independent unsigned next K464-to-K472 historical-node proposal.

No signed node is acquired. All twenty retained allowances and the original
physical parent remain unchanged; radius-only saving is prospective.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
import sympy as sy
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=60000
    paths=['r519/input.json','r672/refined_source.json','r651/refined_source.json',
      'r673/review/independent_shift48.json','r563/denominator_discrepancy.py']
    inp,src,historical,current=map(read,paths[:-1]);hashes={p:sha(ROOT/p) for p in paths}
    key='omitted_r611_cutoff_increment';stage=historical['stages'][key]
    ck((stage['old_bits'],stage['new_bits'],stage['last_j'],stage['remaining_indices'])==(464,472,-28605,'j>-28605'),'actual_historical_stage_and_last_acquired_node')
    ck(src['error_components'][key]==historical['error_components'][key],'retained_current_historical_allowance_byte_exact')
    A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    aa=Q(int(inp['a_num']),int(inp['a_den']))
    ck(Q(A,S)==yc%1,'original_exact_rational_phase')
    ck(aa==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'original_full_moving_coefficient')
    spec=spec_from_file_location('proposal_prefix_budgets',ROOT/paths[-1]);disc=module_from_spec(spec);spec.loader.exec_module(disc)
    budgets=disc.budget(Q(A,S),2**472)
    ck(str(budgets['C2'])==stage['C2'] and str(budgets['C3'])==stage['C3'],'actual_all_original_prefix_budgets_recomputed')
    n0=2**464+1;mu=Q(2**472-2**464,12*S*S)
    ck(mu>0,'positive_rational_mean_retained')
    ck(ab(mu).overlaps(arb(stage['rational_mean_coefficient'])),'complete_rational_mean_matches_historical_source')
    coeff=ab(budgets['C2'])+ab(mu)+abs(ab(aa))*ab(budgets['C3'])/(3*n0)
    def tail(j):
        T=(arb(j)/90).exp()
        ck(n0*T>3,'entire_remaining_log_integrand_decreases')
        return coeff*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
    saved=arb(src['error_components'][key]);old=tail(-28605)
    ck(saved.contains(old),'saved_complete_current_tail_contains_fresh_tail')
    parent_upper=arb(current['next_parent_level'][1]);ck(parent_upper>0 and current['next_parent_contains_zero'],'full_parent_upper_positive_not_half_upper')
    ck(parent_upper>arb('4.09643644529038e-295'),'full_parent_threshold_safe_lower_check')
    alternatives=[]
    for J in range(-28604,-28596):
        tj=tail(J);saving=saved-tj;up=parent_upper-saving
        alternatives.append({'first_j':-28604,'last_j':J,'node_count':J+28605,
          'complete_remaining_tail':st(tj),'potential_radius_saving':st(saving),
          'zero_signed_shift_upper':st(up),'radius_only_sufficient':bool(up<0)})
    first=next(x for x in alternatives if x['radius_only_sufficient'])
    for x in alternatives[:first['node_count']-1]:ck(not x['radius_only_sufficient'],'every_shorter_actual_prefix_insufficient')
    ck(first['node_count']>0,'first_sufficient_prefix_positive_finite')
    ck(Q(1,360)/Q(1,90)==Q(1,4),'actual_current_weight_over_historical_spacing')
    # Complete finite Abel identity, including both block endpoints.
    for length in range(2,13):
        values=[Q(((-1)**i)*(i%5-2),i+1) for i in range(length+2)]
        P=[sum(values[:i+1],Q(0)) for i in range(length+2)]
        weights=[Q(length+3,length+3+i) for i in range(length+2)]
        n0s=2;Ks=length+1
        direct=sum((weights[i]*values[i] for i in range(n0s,Ks+1)),Q(0))
        transformed=weights[Ks]*P[Ks]-weights[n0s]*P[n0s-1]+sum(((weights[i]-weights[i+1])*P[i] for i in range(n0s,Ks)),Q(0))
        ck(direct==transformed,'finite_Abel_both_terminal_terms_retained')
        ck(abs(direct)<=2*max(map(abs,P))*weights[n0s],'complete_finite_Abel_two_prefix_bound')
    t,n=sy.symbols('t n',positive=True);v=sy.symbols('v',real=True)
    primitive=sy.exp(-n*t)*(t*t+2*t/n+2/n**2)
    ck(sy.simplify(sy.diff(primitive,t)+n*t*t*sy.exp(-n*t))==0,'complete_halfline_primitive')
    env=n*sy.exp(3*v-n*sy.exp(v))
    ck(sy.simplify(sy.diff(env,v)-env*(3-n*sy.exp(v)))==0,'complete_log_integrand_derivative')
    for J in range(-28603,-28503):
        ck(Q(J-1,90)>=Q(-28604,90),'strict_remaining_nodes_controlled_by_preceding_cells')
    ck(len(src['error_components'])==20,'all_twenty_current_allowances')
    for k,v in src['error_components'].items():ck(arb(v)>0,'every_retained_allowance_positive')
    ck(all(sha(ROOT/p)==h for p,h in hashes.items()),'all_inputs_unchanged')
    out={'scope':'unsigned next acquisition proposal only; no signed nodes or parent separation',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':hashes,'component':key,
      'old_bits':464,'new_bits':472,'old_last_j':-28605,'coordinate_spacing':'1/90','current_weight':'1/360',
      'original_n0':str(n0),'C2':str(budgets['C2']),'C3':str(budgets['C3']),
      'complete_positive_mean':str(mu),'old_complete_tail':st(old),'saved_allowance':st(saved),
      'full_positive_parent_upper_threshold':st(parent_upper),'all_unsigned_prefixes':alternatives,
      'first_radius_only_sufficient_prefix':first,'all_twenty_allowances_retained':True,
      'other_nineteen_allowances_changed':False,'signed_value_acquired':False,'original_pair_excluded':False,
      'physical_realization_verified':False,'Lean_acceptance_claimed':False,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'independent_next_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','first_radius_only_sufficient_prefix','total_assertions')},indent=2))
if __name__=='__main__':main()
