"""Independent finite comparison of complete historical difference-tail proposals.

Python>=3.12, python-flint0.8.0. File-relative data. A proposed unsigned
saving does not establish a parent sign: actual signed nodes are required.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import hashlib,json,math,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x=F(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(185,more=True)
def ceil160(x):return F((x.numerator*2**160+x.denominator-1)//x.denominator,2**160)
def budget(x,M):
    a,s=x.numerator,x.denominator;old,new=0,1;digits=[];den=[1]
    while a:
        digit,rem=divmod(s,a);digits.append(digit)
        old,new=new,digit*new+old;den.append(new);a,s=rem,a
    stop=next(j for j in range(1,len(den)) if den[j]>M)
    c2=ceil160(F(M,6*x.denominator**2));c3=F(0)
    for j in range(stop):
        q,nq=den[j:j+2];copies=min(digits[j]-(j==0),M//q)
        dev=F(q*q//4,q*nq)
        c2+=copies*ceil160(F(1,6*q)+dev)
        c3+=copies*ceil160(F(1,8*q*q)+dev/2)
    return c2,c3

def main():
    ctx.prec=4096
    inp=read('r519/input.json');src=read('r686/refined_source.json')
    sealed=json.loads((HERE/'independent_shift55.json').read_text())
    ck(sha(HERE/'independent_shift55.py')=='b3e2e877a1d03b229348212461e385e4e1402d2e8617f0fbc2ac07b5d72529d8','sealed_independent_implementation_unchanged')
    ck(sha(ROOT/'r686/refined_source.json')=='1ebb090709d4ecf9ca38f6e024655037e3f5ca42f78e72e83af0e2af44f168ea','fixed_current_source')
    A,S=int(inp['A']),int(inp['S']);phase=F(A,S)
    yc=F(int(inp['y_num']),int(inp['y_den']));aa=F(int(inp['a_num']),int(inp['a_den']))
    ck(math.gcd(A,S)==1 and phase==yc%1,'literal_original_reduced_phase')
    ck(aa==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))),'both_original_physical_denominators')
    threshold=arb(sealed['parent_level_bounds'][1]);ck(threshold>0,'full_parent_positive_upper_threshold')
    stages=[(672,'omitted_r605_cutoff_increment'),(674,'omitted_r611_cutoff_increment'),(676,'omitted_r596_cutoff_increment'),(678,'omitted_r588_cutoff_increment'),(686,'omitted_r606_cutoff_increment'),(682,'omitted_new_cutoff_increment'),(684,'omitted_r641_cutoff_increment')]
    rows=[];deps={}
    for r,key in stages:
        path=f'r{r}/acquired_nodes.json';data=read(path);deps[path]=sha(ROOT/path)
        oldbits,newbits=int(data['old_bits']),int(data['new_bits']);last=int(data['j'])
        c2,c3=budget(phase,2**newbits)
        ck(c2==F(data['C2']) and c3==F(data['C3']),'recomputed_exact_all_prefix_budgets')
        n0=2**oldbits+1;end=2**newbits;mean=F(end-n0+1,12*S*S)
        D=ab(c2+mean+abs(aa)*c3/(3*n0));ck(mean>0,'positive_rational_mean_retained')
        def tail(j):
            T=(arb(j)/90).exp();ck(n0*T>3,'whole_strict_tail_monotone')
            return D*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
        old=tail(last)
        ck(arb(src['error_components'][key]).contains(old),'entire_current_tail_reproduced')
        results=[]
        if old<threshold:
            rows.append({'round':r,'component':key,'current_last_j':last,'old_bits':oldbits,'new_bits':newbits,'old_tail':st(old),'single_stage_unsigned_separation_possible':False});continue
        selected=None
        for count in range(1,21):
            new=tail(last+count);saving=old-new;results.append({'nodes':count,'last_j':last+count,'remaining_tail':st(new),'unsigned_saving':st(saving),'margin':st(saving-threshold)})
            if saving>threshold:selected=count;break
        ck(selected is not None,'bounded_candidate_search_complete')
        if selected>1:ck(arb(results[-2]['unsigned_saving'])<threshold,'one_fewer_nodes_insufficient')
        rows.append({'round':r,'component':key,'current_last_j':last,'old_bits':oldbits,'new_bits':newbits,'old_tail':st(old),'C2':str(c2),'C3':str(c3),'single_stage_unsigned_separation_possible':True,'minimal_nodes':selected,'indices':list(range(last+1,last+selected+1)),'comparisons':results})
    possibles=[r for r in rows if r['single_stage_unsigned_separation_possible']]
    selected=min(possibles,key=lambda r:(r['minimal_nodes'],r['new_bits']))
    out={'scope':'independent unsigned historical difference-tail proposal; signed nodes unacquired',
      'program_sha256':sha(Path(__file__)),'independent_return_program_sha256':sha(HERE/'independent_shift55.py'),
      'dependency_sha256':deps,'full_positive_parent_threshold':st(threshold),'candidates':rows,
      'selected_candidate':selected,'selection_rule':'minimum nodes among seven explicitly tested current historical difference stages, then lower arithmetic cutoff',
      'weight':'1/360','coordinate':'j/90','actual_signed_nodes_acquired':False,'source_changed':False,'parent_sign_claimed':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
      'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'independent_shift55_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'selected':selected,'total_assertions':sum(C.values())},indent=2))
if __name__=='__main__':main()
