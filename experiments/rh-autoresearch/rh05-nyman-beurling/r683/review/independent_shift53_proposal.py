"""Post-seal independent three-node complete-tail proposal for shift53.

Uses Python>=3.12 and python-flint0.8.0. The signed nodes are unacquired;
no parent sign, infinite-source proof or original-pair exclusion follows.
"""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import hashlib,json,math,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNTS=Counter()
def check(v,k):
    assert v,k
    COUNTS[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def fmt(x):return x.str(185,more=True)
def ceil160(x):
    return Q((x.numerator*2**160+x.denominator-1)//x.denominator,2**160)
def budget(x,M):
    # Continued-fraction block bounds, all prefixes <=M, upward160-bit rounding.
    a,s=x.numerator,x.denominator
    old,new=0,1
    ds=[];den=[1]
    while a:
        digit,rem=divmod(s,a)
        ds.append(digit)
        old,new=new,digit*new+old
        den.append(new)
        a,s=rem,a
    stop=next(j for j in range(1,len(den)) if den[j]>M)
    c2=ceil160(Q(M,6*x.denominator**2));c3=Q(0)
    for j in range(stop):
        q,nq=den[j:j+2]
        copies=min(ds[j]-(j==0),M//q)
        dev=Q(q*q//4,q*nq)
        c2+=copies*ceil160(Q(1,6*q)+dev)
        c3+=copies*ceil160(Q(1,8*q*q)+dev/2)
    return c2,c3

def main():
    ctx.prec=4096
    inp=read('r519/input.json');source=read('r682/refined_source.json')
    stage=read('r653/refined_source.json')['stages']['omitted_r641_cutoff_increment']
    sealed=json.loads((HERE/'independent_shift53.json').read_text())
    check(sha(HERE/'independent_shift53.py')=='0b98d211b03b452bd2668eb41c4d8826d101fce248a5ba4ec77b2fa15139b6bb','sealed_independent_implementation_unchanged')
    check(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_original_input')
    A,S=int(inp['A']),int(inp['S']);phase=Q(A,S)
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']))
    check(math.gcd(A,S)==1 and phase==yc%1,'original_reduced_phase')
    check(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'full_original_coefficient')
    check((stage['old_bits'],stage['new_bits'],stage['last_j'])==(480,488,-29672),'historical_stage_and_last_node_exact')
    c2,c3=budget(phase,2**488)
    check(c2==Q(stage['C2']) and c3==Q(stage['C3']),'recomputed_all_original_prefix_budgets')
    n0=2**480+1;K=2**488
    mean=Q(K-n0+1,12*S*S)
    D=ab(c2+mean+abs(aq)*c3/(3*n0))
    check(mean>0,'complete_positive_rational_mean_retained')
    def tail(J):
        T=(arb(J)/90).exp()
        check(n0*T>3,'tail_monotonicity_at_every_endpoint')
        return D*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
    old=tail(-29672)
    check(old.overlaps(arb(source['error_components']['omitted_r641_cutoff_increment'])),'current_complete_radius_reproduced')
    threshold=arb(sealed['parent_level_bounds'][1])
    results=[]
    for k in range(1,5):
        t=tail(-29672+k);saving=old-t
        results.append({'nodes':k,'last_j':-29672+k,'complete_tail':fmt(t),'unsigned_saving':fmt(saving),'unsigned_margin':fmt(saving-threshold)})
        if k<3:check(saving<threshold,'fewer_than_three_nodes_do_not_meet_unsigned_threshold')
        if k==3:
            check(saving>threshold,'three_nodes_exceed_full_positive_parent_threshold')
            check(t<arb('4.50648041119382e-295'),'proposed_complete_remaining_tail_bound')
    out={'scope':'post-seal independent unsigned candidate; signed nodes unacquired and parent sign unproved',
         'program_sha256':sha(Path(__file__)),
         'sealed_implementation_sha256':sha(HERE/'independent_shift53.py'),
         'sealed_result_sha256':sha(HERE/'independent_shift53.json'),
         'dependency_sha256':{p:sha(ROOT/p) for p in ['r519/input.json','r653/refined_source.json','r682/refined_source.json']},
         'replacement_component':'omitted_r641_cutoff_increment','old_bits':480,'new_bits':488,
         'selected_nodes':[-29671,-29670,-29669],'coordinates':'j/90','current_weight':'1/360',
         'C2':str(c2),'C3':str(c3),'positive_mean':fmt(ab(mean)),
         'old_complete_tail':fmt(old),'full_positive_parent_threshold':fmt(threshold),
         'node_count_comparison':results,'other_nineteen_allowances_to_retain':19,
         'actual_signed_nodes_acquired':False,'parent_sign_claimed':False,
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_shift53_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
