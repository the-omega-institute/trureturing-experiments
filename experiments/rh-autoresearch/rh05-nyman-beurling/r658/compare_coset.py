"""Compare independently sealed literal coset acquisitions and physical carriers."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(180,more=True)
def main():
    ctx.prec=60000
    old,src,par,ind=map(read,('r657/refined_source.json','r658/refined_source.json','r658/fixed_parent_level.json','r658/review/independent_coset.json'))
    si,ci=ind['source'],ind['consumer']
    ck(not ind['owner_r658_outputs_read'],'independent_acquisition_sealed_before_owner_read')
    ck(src['previous_source_sha256']==si['previous_source_sha256']==sha(ROOT/'r657/refined_source.json'),'same_fixed_complete_predecessor')
    ck(src['input_sha256']==si['input_sha256']==old['input_sha256'],'same_literal_input')
    ck(src['new_signed_nodes']==ind['node_count']==380,'both_complete_380_banks')
    worst=arb(0)
    for a,b in zip(src['nodes'],ind['nodes'],strict=True):
        ck(a['j']==b['j'] and a['coordinate']==b['coordinate'] and a['weight']==b['weight']=='1/360','same_actual_node_coordinates_and_weights')
        av,bv=arb(a['weighted_value']),arb(b['weighted_value'])
        ck(av.overlaps(bv) and abs(av-bv)<arb('1e-650'),'independently_evaluated_signed_nodes_agree')
        worst=max(worst,abs(av-bv).upper())
    ck([r['j'] for r in src['nodes']]==list(range(-122862,-121345,4)),'all_and_only_requested_coset')
    for k in ('signed_added_block','finite_grid','analytic_radius','complete_source'):
        a,b=arb(src[k]),arb(si.get(k,ind[k] if k in ind else '0'))
        ck(a.overlaps(b) and abs(a.mid()-b.mid())<arb('1e-650'),'complete_sum_and_carriers_agree')
    ck(arb(src['complete_remaining_coset_tail']).overlaps(arb(ind['new_complete_coset_tail'])),'same_complete_remaining_tail')
    for k,v in old['error_components'].items():
        if k!='odd_left':ck(v==src['error_components'][k]==si['error_components'][k],'nineteen_other_strings_unchanged')
        else:ck(arb(src['error_components'][k]).overlaps(arb(si['error_components'][k])),'replacement_tail_agrees')
    for z in (src,si):
        ck(z['K_bits']==496 and z['B_bits']==512,'overall_new_source_cutoffs_retained')
        ck(z['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],'reverse_conversion_radius_byte_exact')
        ck(arb(z['finite_grid']).rad()>=arb(old['finite_grid']).rad(),'inherited_finite_radius_preserved')
        ck(arb(old['complete_source']).contains(arb(z['complete_source'])),'same_original_source_nested')
    def effective(z):
        er=sum((arb(v).upper() for v in z['error_components'].values()),arb(0))
        return (arb(z['finite_grid'])+arb(0,er.upper())).union(arb(z['complete_source']))
    eo,ei=effective(src),effective(si)
    ck(abs(eo.mid()-ei.mid())<arb('1e-650') and abs(eo.rad()-ei.rad())<arb('1e-650'),'effective_physical_carriers_agree_including_outward_rounding')
    ck(par['parent_level_bounds']==ci['parent_level_bounds'],'complete_physical_endpoints_identical')
    ck(par['parent_level_contains_zero']==ci['parent_contains_zero']==True and par['parent_sign']==ci['parent_sign']==0,'both_parent_intervals_unresolved')
    ck(par['necessary_gap_log_lower']==ci['necessary_gap_log_lower']==read('r656/twenty_four_integral_return.json')['necessary_gap_log_lower'],'unchanged_necessary_gap_supplier')
    ck(par['parent_straddle_log_window_lower']==ci['parent_straddle_log_window_lower'],'same_complete_parent_straddle_window')
    # Independently reconstruct the original pair's V12 band from the owner carrier.
    inp,sm,phy,nat=map(read,('r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'))
    cc=nat['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    u0=int(Q(*map(int,cc['r']))*q);u1=(u0*q0+1)//q;B=5*q+q0;H=Q(34*q+7*q0,B)
    yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    dx=ab(Q(5*u0+u1,B)-yc)
    ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_original_anchor_transport_window')
    fa=smooth-eo+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    qs=4*q+q0;E2=2*(2+arb(qs).log()+5/Y)/arb(qs)**2+8/arb(qs)**3+2/arb(qs)**4
    tl=(-fa.upper()-2*E2)*arb(B)**2/Y;tu=(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse=lambda t:(10379-ab(3997+10379*H)*t)/(ab(4421+11480*H)*t-11480)
    sl,su=inverse(tl),inverse(tu)
    for a,b in zip((sl,su),ci['actual_V12_band'],strict=True):
        ck(abs(a-arb(b))<arb('1e-170'),'independent_same_original_root_band_agrees')
    ck(sl<arb(4)/3<su,'same_original_root_band_crosses_parent')
    threshold=arb(par['single_radius_separation_threshold'])
    for value in src['error_components'].values():ck(arb(value)<threshold,'each_individual_analytic_debit_below_scalar_threshold')
    ck(arb(src['finite_grid']).rad()<threshold,'even_whole_finite_radius_below_scalar_threshold')
    # For any independently varied single radius e, |new center| <= |m|+e,
    # new radius >= R-e, hence R-|m|-2e>0 prevents separation.
    best=max([arb(v).upper() for v in src['error_components'].values()]+[arb(src['finite_grid']).rad().upper()])
    obstruction=2*(threshold-best)
    ck(obstruction>arb('4.48e-295'),'uniform_single_component_scalar_obstruction')
    for z in (src,par,si,ci):
        ck(not z['original_pair_excluded'] and not z['physical_realization_verified'] and not z['Lean_acceptance_claimed'],'no_original_pair_or_kernel_acceptance')
    out={'scope':'agreement of finite directed evidence; infinite physical bridge unverified',
         'program_sha256':sha(Path(__file__)),
         'dependency_sha256':{p:sha(ROOT/p) for p in ('r658/acquire_odd_coset.py','r658/refined_source.json','r658/fixed_parent_level.json','r658/review/independent_coset.py','r658/review/independent_coset.json')},
         'compared_nodes':380,'largest_node_absolute_disagreement':st(worst),
         'owner_actual_V12_band':[st(sl.lower()),st(su.upper())],
         'independent_actual_V12_band':ci['actual_V12_band'],
         'parent_level_bounds':par['parent_level_bounds'], 'parent_contains_zero':True,
         'effective_source_radius':st(eo.rad()), 'single_radius_separation_threshold':st(threshold),
         'uniform_single_component_obstruction_margin':st(obstruction),
         'parent_straddle_excluded':False,'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('compared_nodes','largest_node_absolute_disagreement','owner_actual_V12_band','uniform_single_component_obstruction_margin','total_assertions')},indent=2))
if __name__=='__main__':main()
