"""Capacity-optimal third-node quadratic dual on the existing moment boxes.

No new original observation or arithmetic cutoff. All infinite continuation,
physical realization and actual-root premises stay conditional. The finite
family optimum need not be the complete three-moment box optimum.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
COUNTS=Counter()
def ck(ok,k):
    assert ok,k
    COUNTS[k]+=1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def load(name,p):
    sp=spec_from_file_location(name,ROOT/p); mod=module_from_spec(sp); sp.loader.exec_module(mod); return mod
prior=load('quadratic_prior','r774/quadratic_support.py')
opt=prior.opt; aa=prior.aa; outward=prior.outward

def isum(s,B): return (B*(B+1)-s*(s+1))//2
def capacity(p,q,s,B):
    return int(prior.square_sum(B+1)-prior.square_sum(s+1))-(p+q)*isum(s,B)+p*q*(B-s)
def threshold(p,q,B,delta):
    """Leftmost maximizer, including clipping at q and equality ties."""
    lo,hi=q,B
    while lo<hi:
        mid=(lo+hi)//2
        if capacity(p,q,mid,B)<=delta: hi=mid
        else: lo=mid+1
    return lo
def gain(a,p,q,B,delta,s):
    slope=(opt.weight(a,q)-opt.weight(a,p))/(q-p)
    gamma=prior.gamma(a,p,q,s)
    tail=Q(1,(a+s+2)**2)-Q(1,(a+B+2)**2)
    chord=(B-s)*opt.weight(a,p)+slope*(isum(s,B)-p*(B-s))
    return gamma*delta+tail-chord-gamma*capacity(p,q,s,B)

def finite_controls():
    modes=set(); cases=0; improvements=0
    for a in (0,Q(1,3)):
      for r in range(1,7):
       B=r-1; d=[opt.weight(a,i) for i in range(r)]
       for y in product((Q(0),Q(1,2),Q(1)),repeat=r):
        t=sum(y,Q(0)); z=sum((i*y[i] for i in range(r)),Q(0)); u=sum((i*i*y[i] for i in range(r)),Q(0))
        val,rec,us=prior.profile(a,r,t,z)
        if rec is None:
            modes.add('empty' if t==0 else 'full' if t==r else 'singleton')
            ck(u==us,'degenerate_fiber_second_moment_fixed'); continue
        modes.add('chord'); p,m,alpha,beta=rec; q=p+m+1; delta=u-us
        s=threshold(p,q,B,delta)
        ck(capacity(p,q,s,B)<=delta and (s==q or delta<capacity(p,q,s-1,B)), 'exact_capacity_threshold_or_left_clip')
        vals=[gain(a,p,q,B,delta,j) for j in range(q,B+1)]
        ck(gain(a,p,q,B,delta,s)==max(vals),'binary_search_equals_exhaustive_family_maximum')
        ck(sum((d[i]*y[i] for i in range(r)),Q(0))>=val+max(vals),'capacity_optimum_weak_duality_on_actual_fiber')
        improvements+=max(vals)>vals[-1]; cases+=1
        slope=(d[q]-d[p])/(q-p)
        for j in range(q,B+1):
            gam=prior.gamma(a,p,q,j)
            ck(gam>0,'repeated_node_positive_gamma')
            ck(capacity(p,q,j,B)==sum((i-p)*(i-q) for i in range(j+1,r)), 'closed_cubic_capacity_equals_direct_sum')
            for i in range(r):
                res=d[i]-d[p]-slope*(i-p)-gam*(i-p)*(i-q)
                fact=-(i-p)*(i-q)*(i-j)*(prior.tau(a+1,(p,q,j,i))-prior.tau(a+2,(p,q,j,i)))
                ck(res==fact,'all_index_identity_including_repeated_third_node')
                ck((res<0)==(p<i<q or i>j) and (res==0)==(i in (p,q,j)), 'all_index_exact_negative_and_zero_sets')
            if j<B:
                gd=gam-prior.gamma(a,p,q,j+1)
                ck(gd==prior.tau(a+1,(p,q,j,j+1))-prior.tau(a+2,(p,q,j,j+1))>0,'adjacent_gamma_positive_difference')
                ck(vals[j-q]-vals[j+1-q]==gd*(delta-capacity(p,q,j,B)),'exact_adjacent_dual_difference')
                tie=Q(capacity(p,q,j,B))
                ck(gain(a,p,q,B,tie,j)==gain(a,p,q,B,tie,j+1),'capacity_equality_produces_adjacent_tie')
    ck(modes=={'empty','full','singleton','chord'} and improvements>0,'finite_degeneracies_and_strict_improvements')
    return {'profiles':cases,'strict_improvements':improvements,'modes':sorted(modes)}

def main():
    finite=finite_controls();ctx.prec=60000
    old=rd('r770/subdivide_7k2.json'); prev=rd('r775/all_block_quadratic.json')
    ck(prev['source_sha256']==sha(ROOT/'r775/all_block_quadratic.py'),'sealed_previous_result_source')
    for obj in (old,prev):
        for p,h in obj['dependency_sha256'].items():ck(sha(ROOT/p)==h,'unchanged_input_hash')
    C=Q(old['local_budget']['C2']); rows=[]; totals=[Q(0),Q(0)]; incremental=[Q(0),Q(0)]
    for b0,bprev in zip(old['blocks'],prev['rows']):
        ck(b0['labels']==bprev['labels'],'same_seventeen_original_blocks')
        a,b=int(b0['a']),int(b0['b']); B=b-a-1; certs=[]
        for comp,pc in enumerate(bprev['certificates']):
            p,q=int(pc['p']),int(pc['q']);delta=Q(pc['second_mismatch_exact'])
            s=threshold(p,q,B,delta); K=capacity(p,q,s,B)
            ck(0<=p<q<=s<=B and K<=delta and (s==q or delta<capacity(p,q,s-1,B)), 'original_exact_capacity_bracket')
            ck(s==q and delta>K,'all_original_optimizers_clip_left_and_fail_equality_second_moment')
            g=2*C*gain(a,p,q,B,delta,s); oldg=Q(pc['gain_exact']); inc=g-oldg
            ck(oldg==2*C*prior.gamma(a,p,q,B)*delta and inc>0,'all_thirty_four_original_endpoints_strictly_improve')
            for ss in sorted({q,s-1,s,s+1,B-1,B}):
                if q<=ss<=B:
                    ck(g>=2*C*gain(a,p,q,B,delta,ss),'original_selected_and_boundary_family_comparisons')
            slope=(opt.weight(a,q)-opt.weight(a,p))/(q-p); gam=prior.gamma(a,p,q,s)
            for i in sorted({0,p-1,p,p+1,(p+q)//2,q-1,q,q+1,(q+s)//2,s-1,s,s+1,(s+B)//2,B}):
                if 0<=i<=B:
                    res=opt.weight(a,i)-opt.weight(a,p)-slope*(i-p)-gam*(i-p)*(i-q)
                    ck(res==-(i-p)*(i-q)*(i-s)*(prior.tau(a+1,(p,q,s,i))-prior.tau(a+2,(p,q,s,i))), 'huge_selected_node_identity')
                    ck((res<0)==(p<i<q or i>s),'huge_selected_node_residual_sign')
            totals[comp]+=g;incremental[comp]+=inc
            certs.append({'complement':bool(comp),'p':str(p),'q':str(q),'s':str(s),'B':str(B),
                          's_over_B':outward(aa(Q(s,B))),'gamma':str(gam),'delta':str(delta),
                          'capacity_exact':str(K),'previous_capacity_exact':str(capacity(p,q,s-1,B)) if s>q else None,
                          'attainment_requires_delta_equals_capacity':True,'left_clipped_with_strict_mismatch':True,
                          'crossed_q_minus_one_capacity_exact':str(K),
                          'gain_exact':str(g),'incremental_gain_exact':str(inc),'incremental_gain':outward(aa(inc))})
        lo,hi=Q(b0['lower'])+Q(certs[0]['gain_exact']),Q(b0['upper'])-Q(certs[1]['gain_exact'])
        ck(Q(bprev['lower_exact'])<lo<hi<Q(bprev['upper_exact']),'all_original_block_intervals_nested')
        rows.append({'labels':b0['labels'],'a':str(a),'b':str(b),'certificates':certs,'lower_exact':str(lo),'upper_exact':str(hi)})
    raw=(Q(old['intersection_center_exact'])-Q(old['intersection_radius_exact'])+totals[0],
         Q(old['intersection_center_exact'])+Q(old['intersection_radius_exact'])-totals[1])
    prevbounds=list(map(Q,prev['interval_exact']));bounds=(max(raw[0],prevbounds[0]),min(raw[1],prevbounds[1]))
    ck(bounds==raw and prevbounds[0]<bounds[0]<0<bounds[1]<prevbounds[1],'full_infinite_interval_strictly_nested_still_contains_zero')
    center,radius=sum(bounds)/2,(bounds[1]-bounds[0])/2
    ck(Q(prev['radius_exact'])-radius==sum(incremental)/2 and center-Q(prev['center_exact'])==(incremental[0]-incremental[1])/2,'incremental_gains_charged_once_signed_center_radius')
    ck(all(totals[i]==Q(prev['total_gains_from_two_moment_exact'][i])+incremental[i] for i in (0,1)), 'total_gain_baseline_reconstruction')
    ideal_level=[arb(old['complete_parent_level_bounds'][0]).lower()+aa(totals[1]).lower(),
           arb(old['complete_parent_level_bounds'][1]).upper()-aa(totals[0]).lower()]
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius'];heads=old['all_retained_centers'].copy();radii=old['all_retained_radii'].copy()
    base=rd('r751/right128.json')
    fixedrad=sum((arb(v).upper() for v in [base['retained_two_suppliers']['increment_strip_discretization'],base['LEFT1088_remainder_retained'],base['selected_complete_remainder'],base['serialization_surcharge_retained']]),arb(0))
    heads[hs]=outward(arb(base['signed_head'])+aa(center));radii[rs]=outward((fixedrad+aa(radius)).upper())
    ck(len(heads)==len(radii)==20 and all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs) and all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs),'all_twenty_occurrences_nineteen_other_heads_radii_literal')
    source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
    phy=rd('r558/joint_supplier.json');sm=rd('r519/smooth.json');inp=rd('r519/input.json');cc=rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q
    ck(U0.denominator==1,'integral_native_chart');U0=int(U0);U1,mod=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(mod==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and min(D,E)>0,'native_chart_determinant_and_full_denominators')
    x=lambda v:(P*v+R)/(D*v+E);x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(sm['original_window_coordinate'])
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor_precision')
    scale=10**4037;dd=aa(x0-yc)
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    direct=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    level=[direct.lower(),direct.upper()]
    rounding=[abs(level[i]-ideal_level[i]).upper() for i in (0,1)]
    ck(all(v<arb('1e-307') for v in rounding),'physical_radius_rounding_difference_paid_by_direct_reconstruction')
    ck(arb(prev['complete_physical_level_bounds'][0])<level[0]<level[1]<arb(prev['complete_physical_level_bounds'][1]),'physical_subtraction_swaps_gains_and_direct_interval_nests')
    ck(Y.rad()<1 and -1<wc+Y*aa(x0-yc)<1 and 2/Y<arb(1)/2,'reference_absolute_precision_and_same_window')
    ck(arb(1)/2-mlo<eps.log(),'uniform_exterior_debit')
    anchors=[]
    for vtext in ('50947/100000','50969/100000','509472/1000000','509684/1000000'):
        v=Q(vtext);pt=x(v);delta=pt-x0;ds=aa(delta)
        ck(delta==(1-v)/((D*v+E)*(D+E))>0 and -1<wc+Y*aa(pt-yc)<1,'anchor_same_window_complete_native_displacement')
        omega=ds*(arb(3)/2-ds.log())
        ll=level[0]+mlo*ds-omega-eps;hh=level[1]+mhi*ds+omega+eps
        anchors.append({'v':vtext,'lower':outward(ll.lower()),'upper':outward(hh.upper())})
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'inherited_conditional_band_preserved')
    target=arb(anchors[2]['lower'])>0 and arb(anchors[3]['upper'])<0
    deps=['r775/all_block_quadratic.py','r775/all_block_quadratic.json','r774/quadratic_support.py','r774/quadratic_support.json','r770/subdivide_7k2.json','r765/two_moment_envelope.py','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r751/right128.json']
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'shared_dev_read_input':'c2c874be41bd06eb079846156a21b722be25dbbc','finite_controls':finite,'rows':rows,
            'total_gains_exact':list(map(str,totals)),'incremental_gains_exact':list(map(str,incremental)),'incremental_gains':list(map(lambda v:outward(aa(v)),incremental)),
            'interval_exact':list(map(str,bounds)),'center_exact':str(center),'radius_exact':str(radius),'center':outward(aa(center)),'radius':outward(aa(radius)),
            'radius_saving_percent':outward(aa(100*(Q(prev['radius_exact'])-radius)/Q(prev['radius_exact']))),'remaining_radius_exact':old['remaining_radius_exact'],
            'complete_physical_level_bounds':list(map(outward,level)),'ideal_transported_level_bounds':list(map(outward,ideal_level)),
            'physical_rounding_differences':list(map(outward,rounding)),'anchor_rows':anchors,'requested_band_certified':target,
            'conditional_target_band':['509472/1000000','509684/1000000'] if target else prev['conditional_target_band'],
            'all_retained_centers':heads,'all_retained_radii':radii,'replaced_slots':old['replaced_slots'],'all_twenty_original_components':old['all_twenty_original_components'],
            'new_original_observations':0,'new_cutoffs':0,'new_log_grid_nodes':0,'total_blocks':17,'retained_obligations_source':'r770/subdivide_7k2.json',
            'literal_N':old['literal_N'],'gap_barrier_retained':old['gap_barrier_retained'],'both_original_equations_retained':True,'both_anchored_errors_retained':True,'both_actual_roots_same_W_required':True,
            'universal_prefix_validity_verified':False,'physical_realization_verified':False,'fresh_supplier_to_current_Lean_linkage_verified':False,'actual_root_existence_and_window_membership_verified':False,
            'full_three_moment_box_optimality_claimed':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_milestone_delta':0,'shift61_used':False,
            'checks':dict(COUNTS),'total_checks':sum(COUNTS.values())}
    (HERE/'capacity_quadratic.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'TARGET',target)
    for key in ('incremental_gains','center','radius','radius_saving_percent','conditional_target_band'):
        v=result[key];print(key,v if key=='conditional_target_band' else [arb(x).str(40) for x in v] if isinstance(v,list) else arb(v).str(40))
    for row in anchors:print('ANCHOR',row['v'],arb(row['lower']).str(30),arb(row['upper']).str(30))
if __name__=='__main__':main()
