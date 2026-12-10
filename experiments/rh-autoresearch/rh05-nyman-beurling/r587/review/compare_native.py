"""Compare independent native geometry and recompute the next analytic budget.

The numerical checks support written conditional mathematics, not Lean acceptance.
"""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import json,hashlib,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=1536
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
C=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;C[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def interval(v):return arb(v[0]).union(arb(v[1]))
def up(q):return Q((q.numerator*2**160+q.denominator-1)//q.denominator,2**160)
def budget(x,b):
    nn,dd=x.numerator,x.denominator;digits=[];qs=[1];prev,current=0,1
    while nn:
        a,nnnext=divmod(dd,nn);dd,nn=nn,nnnext
        prev,current=current,a*current+prev;digits.append(a);qs.append(current)
    j=next(i for i in range(1,len(qs)) if qs[i]>b)
    c2=up(Q(b,6*x.denominator*x.denominator));c3=Q(0)
    for i in range(j):
        q,qn=qs[i],qs[i+1];cap=min(digits[i]-int(i==0),b//q)
        c2+=cap*up(Q(1,6*q)+Q(q*q//4,q*qn))
        c3+=cap*up(Q(1,8*q*q)+Q(q*q//4,2*q*qn))
    return {'C2':c2,'C3':c3,'J':j}
def main():
    d=read(HERE/'independent_consumed.json');n=read(ROOT/'r587/native_child.json');g=d['actual_original_geometry'];f=d['independent_new_even_fan'];nf=n['next_full_fan']
    ck(d['program_sha256']==sha(HERE/'independent_tail.py'),'independent_program_current')
    ck(n['program_sha256']==sha(ROOT/'r587/native_child.py'),'owner_program_current')
    ck(g['common_cf_length']==n['new_common_cf_length']==2783,'same_native_common_word_length')
    ck(g['new_common_digits_after2781']==n['new_common_digits_after_2781']==[15,1],'same_native_new_digits')
    ck(g['unresolved_next_digit_range']==n['unresolved_next_digit_range']==[1,2],'same_unresolved_next_range')
    ck(interval(g['root_width']).overlaps(interval(n['band_width'])),'same_original_root_width')
    ck(interval(g['contraction_from_previous']).overlaps(interval(n['contraction'])),'same_root_tube_contraction')
    ck(g['root_band']==n['original_root_band'],'same_exact_saved_root_endpoints')
    ck(f['first_strict_negative_index']==nf['first_negative_index']==2,'same_first_strict_negative_sample')
    for k in ('D_cut','p_cut'):ck(interval(f[k]).overlaps(interval(nf[k])),'same_new_cut_signed_jet')
    for k in ('F','D'):ck(interval(f['samples']['2'][k]).overlaps(interval(nf['samples']['2'][k])),'same_second_child_signed_values')
    ck(f['all_fan_slab_excluded'] and nf['all_n_ge_one_slab_excluded'],'same_complete_first_fan_screen')
    ck(interval(f['samples']['1']['F']).overlaps(interval(nf['n_one']['F'])),'same_direct_n1_value')
    ck(not f['root_band_inside_half_cylinder'] and not nf['n_one']['half_cylinder_derivative_bound_used'],'same_half_cylinder_scope_boundary')
    crossing=f['direct_physical_crossing_existence']
    ck(interval(crossing['theta_one_bracketed_crossing']).overlaps(interval(nf['phase_of_some_bracketed_crossing_theta'])),'same_bracketed_crossing_phase')
    ck(not crossing['unique_crossing_claimed'] and not nf['unique_continuous_crossing_claimed'],'no_crossing_uniqueness_claimed')
    ck(not f['original_pair_excluded'] and not n['original_root_exclusion_claimed'],'no_original_pair_exclusion_claimed')
    inp=read(ROOT/'r519/input.json');x=Q(int(inp['A']),int(inp['S']));glob=budget(x,x.denominator-1)
    old=read(ROOT/'r573/incremental_source.json')
    for k in ('C2','C3','J'):
        ck(str(glob[k])==str(old['discrepancy']['global'][k]),'independent_global_discrepancy_matches_saved')
    kb,bits,left=408,424,25400;K,B=2**kb,2**bits;k,b=budget(x,K),budget(x,B)
    a=abs(ab(Q(int(inp['a_num']),int(inp['a_den']))));mu=1/(6*arb(x.denominator)**2);t=(-arb(left)/90).exp()
    src=mu/K+ab(b['C2'])/(K+1)**2+ab(glob['C2'])/(B+1)**2+a/3*(ab(b['C3'])/(K+1)**3+ab(glob['C3'])/(B+1)**3)
    lft=mu*t/2+ab(k['C2'])*t*t/(2*arb(1).exp())+a*ab(k['C3'])*t**3/18
    other=sum((arb(v).upper() for name,v in old['error_components'].items() if name not in ('left','source')),arb(0))
    reverse=arb(read(ROOT/'r586/precise_grid.json')['omitted_grid_difference_radius']);total=src+lft+other+reverse
    prospective=next(r for r in read(ROOT/'r587/next_budget.json')['rows'] if r['K_bits']==408)
    for field,v in [('source_bound',src),('left_bound',lft),('all_five_analytic_plus_reverse_bound',total)]:
        ck(arb(prospective[field]).contains(v),'independent_K408_budget_matches_saved')
    ck(src<arb('1.157295e-244') and lft<arb('6.528483e-245') and total<arb('1.810143e-244'),'note_prospective_bounds_outward')
    out={'scope':'independent comparison and analytic budget only; no new complete acquisition or Lean',
        'program_sha256':sha(Path(__file__)),'independent_result_sha256':sha(HERE/'independent_consumed.json'),
        'owner_result_sha256':sha(ROOT/'r587/native_child.json'),'prospective_K408_discrepancy':{'K':{n:str(v) for n,v in k.items()},'B':{n:str(v) for n,v in b.items()}},
        'prospective_source':src.str(100,more=True),'prospective_left':lft.str(100,more=True),'prospective_total':total.str(100,more=True),
        'all_claims_compared_agree':True,'original_pair_or_Lean_completion_claimed':False,
        'counts':dict(C),'total_assertions':sum(C.values())}
    (HERE/'compare_native.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
