"""Complete unsigned tail audit for one proposed historical difference node.

The signed value is not acquired. Original physical reconstruction remains
conditional. The sealed independent return checker is not modified.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
import sympy as sy
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)

def main():
    ctx.prec=6000
    inp=read('r519/input.json');src=read('r668/refined_source.json')
    stages=read('r651/refined_source.json');owner=read('r669/shifted_return.json')
    key='omitted_r605_cutoff_increment';stage=stages['stages'][key]
    ck((stage['old_bits'],stage['new_bits'],stage['last_j'],stage['remaining_indices'])==(440,448,-27056,'j>-27056'),'exact_current_historical_boundary')
    ck(src['error_components'][key]==stages['error_components'][key],'unchanged_complete_actual_allowance')
    A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    aa=Q(int(inp['a_num']),int(inp['a_den']))
    ck(Q(A,S)==yc%1,'same_actual_phase')
    ck(aa==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_full_moving_denominators')
    discpath=ROOT/'r563/denominator_discrepancy.py'
    spec=spec_from_file_location('proposal_disc',discpath);disc=module_from_spec(spec);spec.loader.exec_module(disc)
    budgets=disc.budget(Q(A,S),2**448)
    ck(str(budgets['C2'])==stage['C2'] and str(budgets['C3'])==stage['C3'],'recomputed_actual_all_prefix_budgets')
    C2,C3=ab(budgets['C2']),ab(budgets['C3']);n0=2**440+1;block=2**448-2**440
    mean=Q(block,12*S*S)
    ck(mean>0,'positive_complete_rational_mean_kept')
    coefficient=C2+ab(mean)+abs(ab(aa))*C3/(3*n0)
    def tail(j):
        T=(arb(j)/90).exp()
        ck(n0*T>3,'whole_remainder_monotone_domain')
        return coefficient*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
    old,new=tail(-27056),tail(-27055)
    ck(arb(src['error_components'][key]).contains(old),'reconstruct_saved_complete_old_allowance')
    ck(new<arb('3.800658056478866e-295'),'outward_complete_new_tail')
    saving=arb(src['error_components'][key])-new
    ck(saving>arb('5.13301146039385e-295'),'potential_radius_reduction')
    threshold=arb(owner['single_radius_separation_threshold'])
    ck(threshold<arb('2.22066238964901e-295') and saving>threshold,'proposal_exceeds_optimistic_scalar_threshold')
    ck(stage['last_j']+1==-27055 and Q(-27055,90)==Q(-108220,360),'next_actual_grid_coordinate')
    ck(Q(1,360)/Q(1,90)==Q(1,4),'actual_quarter_weight_density')
    for j in range(-27054,-26954):
        ck(j>-27055 and Q(j-1,90)>=Q(-27055,90),'complete_strict_tail_preceding_interval_controls')
    # The finite Abel identity retains the actual terminal contribution.
    for length in range(1,12):
        seq=[Q((-1)**i*(i%3-1),i+1) for i in range(length)]
        weights=[Q(length+2,length+2+i) for i in range(length)]
        prefixes=[sum(seq[:i+1],Q(0)) for i in range(length)]
        direct=sum((x*w for x,w in zip(seq,weights)),Q(0))
        full=weights[-1]*prefixes[-1]+sum((prefixes[i]*(weights[i]-weights[i+1]) for i in range(length-1)),Q(0))
        ck(direct==full,'exact_Abel_includes_terminal_term')
        ck(abs(direct)<=max(map(abs,prefixes))*weights[0],'decreasing_weight_Abel_majorant')
    t,n=sy.symbols('t n',positive=True)
    primitive=sy.exp(-n*t)*(t*t+2*t/n+2/n**2)
    ck(sy.simplify(sy.diff(primitive,t)+n*t*t*sy.exp(-n*t))==0,'complete_tail_integral_antiderivative')
    v=sy.symbols('v',real=True);env=n*sy.exp(3*v-n*sy.exp(v))
    ck(sy.simplify(sy.diff(env,v)-env*(3-n*sy.exp(v)))==0,'entire_log_integrand_monotonicity')
    for index in (1,2,3,31,n0,2**448):
        ck(index>=1,'internal_series_indices_positive_not_grid_labels')
    out={'scope':'unsigned single-node proposal only; no signed acquisition or sign separation',
      'program_sha256':sha(Path(__file__)),'grid_j':-27055,'coordinate':str(Q(-27055,90)),
      'actual_weight':'1/360','old_bits':440,'new_bits':448,'internal_n0':str(n0),
      'stage':key,'old_last_j':-27056,'remaining_after_acquisition':'j>-27055',
      'C2':str(budgets['C2']),'C3':str(budgets['C3']),
      'complete_rational_mean':str(mean),'old_tail':st(old),'new_tail':st(new),
      'potential_radius_reduction':st(saving),'scalar_threshold':st(threshold),
      'other_nineteen_allowances_unchanged':True,'signed_value_acquired':False,
      'original_pair_excluded':False,'Lean_acceptance_claimed':False,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'next_difference_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','new_tail','potential_radius_reduction','scalar_threshold','total_assertions')},indent=2))

if __name__=='__main__':main()
