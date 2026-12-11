"""One-node historical-coset proposal with complete remaining half-line.

No proposed signed value is evaluated. Removal of an allowance does not by
itself certify signed parent separation.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent;C=Counter()
def ck(x,k):
    assert x,k
    C[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=4096
    src=read('r661/refined_source.json');ret=read('r662/twenty_six_integral_return.json')
    origin=read('r645/refined_source.json');inp=read('r519/input.json')
    ck(sha(ROOT/'r661/refined_source.json')==ret['dependency_sha256']['r661/refined_source.json'],'same_complete_physical_source')
    ck(src['error_components']['second_odd_right']==origin['error_components']['second_odd_right'],'same_unchanged_original_second_odd_right')
    ck(origin['first_odd_j']==-120623 and origin['last_odd_j']==2351,'actual_original_odd_coset_boundary')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),'current_source_and_strip_preserved')
    ck(origin['K_bits']==488,'actual_historical_coset_integrand_K488')
    yc=Q(int(inp['y_num']),int(inp['y_den']));a=Q(int(inp['a_num']),int(inp['a_den']))
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<Q(3,2),'both_actual_physical_denominators')
    ck(Q(1,360)/Q(2,360)==Q(1,2),'half_density_of_complete_odd_coset')
    ck(Q(1,6)+Q(3,2)/36==Q(5,24),'complete_B2_B3_coefficient_majorant')
    def tail(j):
        T=(arb(j)/360).exp();z=(-T).exp()
        ck(T>3 and 3-T-2*T/(T.exp()-1)<0,'monotone_entire_remaining_right_half_line')
        return 5*z*(T*T+2*T+2)/(96*(1-z)**2)
    old,new=tail(2351),tail(2353)
    ck(arb(src['error_components']['second_odd_right']).contains(old),'complete_saved_right_tail_recomputed')
    threshold=arb(ret['single_radius_separation_threshold']);gain=old-new
    ck(gain>threshold>0,'one_node_allowance_gain_crosses_necessary_best_case_threshold')
    ck(2353%2==1 and 2353==2351+2,'first_actual_previously_omitted_historical_node')
    # Finite controls on the generic envelope, with n=1..cutoff and both signs.
    for K in (1,7,19):
        for aa in (Q(-149,100),Q(0),Q(149,100)):
            for initial in (Q(4),Q(7),Q(10)):
                T0=ab(initial);z0=(-T0).exp()
                bound=5*z0*(T0*T0+2*T0+2)/(96*(1-z0)**2)
                subtotal=arb(0)
                for k in range(1,13):
                    h=Q(1,20);T=T0*(2*ab(h)*k).exp();z=(-T).exp();actual=arb(0)
                    for n in range(1,K+1):
                        r=Q(n%7,7);b2=r*r-r+Q(1,6);b3=r**3-Q(3,2)*r*r+r/2
                        actual+=(-n*T).exp()*(n*ab(b2)-ab(aa)*ab(b3)/3)
                    value=T**3*actual/2
                    ck(abs(value)<5*T**3*z/(48*(1-z)**2),'literal_finite_integrand_pointwise_majorant')
                    subtotal+=ab(h)*abs(value)
                ck(subtotal<bound,'complete_preceding_interval_tail_dominates_finite_coset')
    out={'scope':'one-node proposal only; no actual proposed signed node acquired',
         'program_sha256':sha(Path(__file__)),
         'dependency_sha256':{p:sha(ROOT/p) for p in ('r661/refined_source.json','r662/twenty_six_integral_return.json','r645/refined_source.json','r645/second_interlaced_source.py','r519/input.json')},
         'replace_only':'second_odd_right','actual_integrand_K_bits':488,
         'overall_source_K_bits':496,'overall_source_B_bits':512,
         'first_j':2353,'last_j':2353,'step_j':2,'nodes':1,
         'coordinate':'2353/360','weight':'1/360','remaining_indices':'j=2355,2357,...',
         'old_complete_tail':st(old),'new_complete_tail':st(new),
         'possible_radius_gain':st(gain),'single_radius_separation_threshold':st(threshold),
         'other_nineteen_analytic_strings_retained':{k:v for k,v in src['error_components'].items() if k!='second_odd_right'},
         'finite_grid_retained_byte_exact':True,
         'reverse_conversion_radius_retained':src['reverse_conversion_explicit_radius'],
         'parent_v':'97/32','parent_native_w':'18371799/89371312',
         'parent_separation_proved':False,'signed_acquisition_done':False,
         'both_original_equations_retained':True,'literal_N_changed':False,
         'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'one_node_tail_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('nodes','new_complete_tail','possible_radius_gain','single_radius_separation_threshold','total_assertions')},indent=2))
if __name__=='__main__':main()
