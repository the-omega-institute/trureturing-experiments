"""A complete next two-coset proposal; no proposed signed node is acquired."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from importlib.util import module_from_spec,spec_from_file_location
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=4096
    src,par,inp=map(read,('r658/refined_source.json','r658/fixed_parent_level.json','r519/input.json'))
    ck(par['source_sha256']==sha(HERE/'refined_source.json'),'same_complete_parent_source')
    aq=Q(int(inp['a_num']),int(inp['a_den']));phase=Q(int(inp['A']),int(inp['S']))
    spec=spec_from_file_location('joint658_prefix',ROOT/'r563/denominator_discrepancy.py');p=module_from_spec(spec);spec.loader.exec_module(p)
    b=p.budget(phase,2**488);c2,c3=ab(b['C2']),ab(b['C3']);mu=1/(6*arb(phase.denominator)**2)
    def left(j):
        T=(arb(j)/360).exp()
        return (mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(aq))*c3*T**3/18)/2
    def right(j):
        T=(arb(j)/360).exp()
        return 5*(-T).exp()*(T*T+2*T+2)/(192*(1-(-T).exp())**2)
    ck(abs(ab(aq))<arb(3)/2,'original_complete_right_envelope_coefficient_domain')
    ck(arb(src['error_components']['second_odd_left']).contains(left(-121835)),'actual_second_odd_left_boundary')
    ck(arb(src['error_components']['odd_right']).contains(right(2350)),'actual_first_odd_right_boundary_after_interlacing')
    target=arb('1e-296');jl=-121835;jr=2350
    while not left(jl)<target:jl-=2
    while not right(jr)<target:jr+=4
    ck(left(jl)<target<left(jl+2),'minimal_complete_second_odd_left_endpoint_at_target')
    ck(right(jr)<target<right(jr-4),'minimal_complete_first_odd_right_endpoint_at_target')
    ck(jl%2==1 and jr%4==2,'actual_historical_cosets')
    gain=sum((arb(src['error_components'][k]) for k in ('second_odd_left','odd_right')),arb(0))-left(jl)-right(jr)
    threshold=arb(par['single_radius_separation_threshold'])
    ck(gain>threshold,'joint_allowance_gain_can_cross_best_case_threshold')
    out={'scope':'proposal only; no next signed node or separation acquired',
         'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
         'parent_sha256':sha(HERE/'fixed_parent_level.json'),'prefix_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
         'actual_integrand_K_bits':488,'overall_source_K_bits':496,'overall_source_B_bits':512,
         'banks':[{'replace_only':'second_odd_left','first_j':jl,'last_j':-121837,'step':2,'nodes':(-121835-jl)//2,'complete_tail':st(left(jl))},
                  {'replace_only':'odd_right','first_j':2354,'last_j':jr,'step':4,'nodes':(jr-2350)//4,'complete_tail':st(right(jr))}],
         'coordinate_spacing':'1/360','weight':'1/360','joint_possible_radius_gain':st(gain),
         'single_radius_separation_threshold':st(threshold),
         'other_eighteen_allowances_strings_retained':{k:v for k,v in src['error_components'].items() if k not in ('second_odd_left','odd_right')},
         'finite_grid_retained_byte_exact':True,'reverse_conversion_radius_retained':True,
         'both_original_equations_retained':True,'literal_N_changed':False,
         'signed_acquisition_done':False,'parent_separation_proved':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'next_joint_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('banks','joint_possible_radius_gain','single_radius_separation_threshold','total_assertions')},indent=2))
if __name__=='__main__':main()
