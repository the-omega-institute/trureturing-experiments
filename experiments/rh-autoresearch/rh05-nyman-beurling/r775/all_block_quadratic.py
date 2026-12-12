"""Quadratic support on all seventeen existing original-prefix blocks.

Reuse all eighteen original cubic observations. Sum valid blockwise lower
certificates, without claiming simultaneous box-extremizer attainment.
All continuation, physical and actual-root premises remain conditional.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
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
def rd(path): return json.loads((ROOT/path).read_text())
def load(name,path):
    sp=spec_from_file_location(name,ROOT/path);m=module_from_spec(sp);sp.loader.exec_module(m);return m
prior=load('prior_quadratic','r774/quadratic_support.py')
opt=prior.opt; aa=prior.aa; outward=prior.outward

def main():
    ctx.prec=60000
    old=rd('r770/subdivide_7k2.json'); previous=rd('r774/quadratic_support.json'); acquired=previous['R_exact']
    for obj in (old,previous):
        for path,h in obj['dependency_sha256'].items(): ck(sha(ROOT/path)==h,'unchanged_scientific_input_hash')
    ck(previous['source_sha256']==sha(ROOT/'r774/quadratic_support.py'),'sealed_prior_observation_source')
    ck(len(acquired)==len(old['labels'])==18 and len(old['blocks'])==17,'same_original_cutoffs')
    ck(list(map(Q,old['raw_interval_exact']))==list(map(Q,old['intersection_bounds_exact'])),
       'old_two_moment_raw_interval_equals_intersection_before_adding_gains')
    C=Q(old['local_budget']['C2']); vals=lambda n,l:Q(old['moments_exact'][n+'_'+l])
    rows=[]; sums=[Q(0),Q(0)]; additional=[Q(0),Q(0)]; same=[Q(0),Q(0)]
    for b0 in old['blocks']:
        al,bl=b0['labels']; a,b=map(int,(b0['a'],b0['b'])); r=b-a; B=r-1
        U=prior.second_prefix(a,b,vals('X',al),vals('X',bl),vals('V',bl)-vals('V',al),
                              vals('W',bl)-vals('W',al),Q(acquired[bl])-Q(acquired[al]))
        ck(U==Q(previous['second_prefix_moments_exact'][al+bl]),'original_second_prefix_moment_reconstructed')
        mass,first=Q(b0['sum_exact']),Q(b0['first_moment_exact'])
        ck(mass==(b+1)*vals('X',bl)-(a+1)*vals('X',al)-(vals('V',bl)-vals('V',al)),
           'unreset_inherited_prefix_mass')
        ck(first==(b*(b+1)*vals('X',bl)-a*(a+1)*vals('X',al)-(vals('W',bl)-vals('W',al))+(vals('V',bl)-vals('V',al)))/2,
           'unreset_inherited_prefix_first_moment')
        t,z=Q(b0['t']),Q(b0['z'])
        u=(prior.square_sum(r)+(U-2*(a+1)*first+(a+1)**2*mass)/C)/2
        certs=[]
        for comp in (False,True):
            tt,zz,uu=(r-t,Q(r*(r-1),2)-z,prior.square_sum(r)-u) if comp else (t,z,u)
            value,rec,ustar=prior.profile(a,r,tt,zz); ck(rec is not None,'all_original_profiles_nondegenerate')
            p,m,alpha,beta=rec; q=p+m+1
            ck(0<=p<q<=B and 0<=alpha<=1 and 0<=beta<=1,'original_profile_boundary_capacities')
            ck(m+alpha+beta==tt and Q(m*(p+1+q-1),2)+alpha*p+beta*q==zz,
               'same_mass_and_first_position_exact')
            gam=prior.gamma(a,p,q,B); diff=uu-ustar; gain=2*C*gam*diff
            ck(gam>0 and diff>0 and gain>0,'all_thirty_four_strict_original_second_moment_gains')
            h=(opt.weight(a,q)-opt.weight(a,p))/(q-p)
            if q<B:
                ck(gam==(opt.weight(a,B)-opt.weight(a,p)-(B-p)*h)/((B-p)*(B-q)),
                   'distinct_node_rational_gamma')
            else:
                ck(gam==(-2*Q(1,(a+1+B)**3)+2*Q(1,(a+2+B)**3)-h)/(B-p),'repeated_right_node_Hermite_gamma')
            for i in sorted({0,1,B-1,B,p-1,p,p+1,q-1,q,q+1,(p+q)//2,p//2,(q+B)//2}):
                if not 0<=i<=B: continue
                yi=alpha if i==p else beta if i==q else Q(p<i<q)
                residual=opt.weight(a,i)-opt.weight(a,p)-(i-p)*h-gam*(i-p)*(i-q)
                tau=prior.tau(a+1,(p,q,B,i))-prior.tau(a+2,(p,q,B,i))
                ck(tau>0 and residual==-(i-p)*(i-q)*(i-B)*tau,'huge_original_boundary_residual_factorization')
                ck(residual*(0-yi)>=0 and residual*(1-yi)>=0,'huge_original_box_extreme_signs')
            index=int(comp); sums[index]+=gain
            (same if 'Scut' in b0['labels'] else additional)[index]+=gain
            certs.append({'complement':comp,'p':str(p),'q':str(q),'alpha':str(alpha),'beta':str(beta),
                          'gamma':str(gam),'actual_second':str(uu),'old_second':str(ustar),
                          'second_mismatch_exact':str(diff),'gain_exact':str(gain),'gain':outward(aa(gain))})
        lo=Q(b0['lower'])+Q(certs[0]['gain_exact']); hi=Q(b0['upper'])-Q(certs[1]['gain_exact'])
        ck(Q(b0['lower'])<lo<hi<Q(b0['upper']),'each_new_block_has_ordered_nested_interval')
        rows.append({'labels':b0['labels'],'a':str(a),'b':str(b),'second_prefix_exact':str(U),
                     'certificates':certs,'lower_exact':str(lo),'upper_exact':str(hi)})
    for i,k in enumerate(('new_source_lower_gain_exact','new_source_upper_gain_exact')):
        ck(same[i]==Q(previous[k]) and sums[i]==same[i]+additional[i],
           'two_existing_children_charged_once_fifteen_gains_additional')
    pc,pr=Q(old['intersection_center_exact']),Q(old['intersection_radius_exact'])
    r774c,r774r=Q(previous['center_exact']),Q(previous['radius_exact'])
    raw=(pc-pr+sums[0],pc+pr-sums[1])
    bounds=(max(raw[0],r774c-r774r),min(raw[1],r774c+r774r))
    ck(bounds==raw and r774c-r774r<bounds[0]<0<bounds[1]<r774c+r774r,
       'complete_interval_strictly_nests_r774_and_contains_zero')
    center,radius=sum(bounds)/2,(bounds[1]-bounds[0])/2
    ck(pr-radius==sum(sums)/2 and center-pc==(sums[0]-sums[1])/2,'full_34_gain_signed_update')
    ck(r774r-radius==sum(additional)/2 and center-r774c==(additional[0]-additional[1])/2,'incremental_30_gain_signed_update')
    level=[arb(old['complete_parent_level_bounds'][0]).lower()+aa(sums[1]).lower(),
           arb(old['complete_parent_level_bounds'][1]).upper()-aa(sums[0]).lower()]
    ck(arb(previous['complete_physical_level_bounds'][0])<level[0]<level[1]<arb(previous['complete_physical_level_bounds'][1]),
       'physical_signed_subtraction_exchanges_gains_and_strictly_nests')
    phy=rd('r558/joint_supplier.json'); sm=rd('r519/smooth.json'); inp=rd('r519/input.json'); cc=rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']); U0=Q(*map(int,cc['r']))*q
    ck(U0.denominator==1,'integer_chart_numerator'); U0=int(U0); U1,mod=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(mod==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and min(D,E)>0,'original_chart_determinant_full_denominators')
    x=lambda v:(P*v+R)/(D*v+E); x0=x(Q(1)); yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']); wc=arb(sm['original_window_coordinate'])
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(Y.rad()<1 and -1<wc+Y*aa(x0-yc)<1 and 2/Y<arb(1)/2,'reference_precision_and_same_window')
    ck(arb(1)/2-mlo<eps.log(),'uniform_exterior_debit')
    anchors=[]
    for s in ('509462/1000000','509694/1000000','50947/100000','50969/100000'):
        v=Q(s); pt=x(v); delta=pt-x0; ds=aa(delta)
        ck(delta==(1-v)/((D*v+E)*(D+E))>0 and -1<wc+Y*aa(pt-yc)<1,
           'each_original_anchor_same_window_full_displacement')
        omega=ds*(arb(3)/2-ds.log())
        ll=level[0]+mlo*ds-omega-eps; hh=level[1]+mhi*ds+omega+eps
        anchors.append({'v':s,'lower':outward(ll.lower()),'upper':outward(hh.upper())})
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'previous_conditional_root_band_preserved')
    target=arb(anchors[2]['lower'])>0 and arb(anchors[3]['upper'])<0
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    heads=old['all_retained_centers'].copy(); radii=old['all_retained_radii'].copy()
    heads[hs]=outward(arb(heads[hs])+aa(center-pc)); radii[rs]=outward((arb(radii[rs])-aa(pr-radius)).upper())
    ck(len(heads)==len(radii)==20 and all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs)
       and all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs),'all_twenty_occurrences_nineteen_other_heads_and_radii_literal')
    deps=['r774/quadratic_support.py','r774/quadratic_support.json','r765/two_moment_envelope.py',
          'r770/subdivide_7k2.json','r770/subdivide_7k2.py','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
            'shared_dev_read_input':'2d7c6bf35376f20166b105de3cfd02fb14e2f369','rows':rows,
            'total_gains_from_two_moment_exact':list(map(str,sums)),'additional_fifteen_block_gains_exact':list(map(str,additional)),
            'total_gains':list(map(lambda v:outward(aa(v)),sums)),'additional_gains':list(map(lambda v:outward(aa(v)),additional)),
            'interval_exact':list(map(str,bounds)),'center_exact':str(center),'radius_exact':str(radius),
            'center':outward(aa(center)),'radius':outward(aa(radius)),
            'radius_saving_over_r774_percent':outward(aa(100*(r774r-radius)/r774r)),
            'radius_saving_over_two_moment_percent':outward(aa(100*(pr-radius)/pr)),
            'remaining_radius_exact':old['remaining_radius_exact'],'complete_physical_level_bounds':list(map(outward,level)),
            'all_retained_centers':heads,'all_retained_radii':radii,'replaced_slots':old['replaced_slots'],
            'all_twenty_original_components':old['all_twenty_original_components'],'anchor_rows':anchors,
            'requested_band_certified':target,'conditional_target_band':['50947/100000','50969/100000'] if target else previous['conditional_target_band'],
            'new_cutoffs':0,'new_log_grid_nodes':0,'new_original_observations':0,'changed_blocks':15,'total_blocks':17,
            'retained_obligations_source':'r770/subdivide_7k2.json',
            'literal_N':old['literal_N'],'gap_barrier_retained':old['gap_barrier_retained'],
            'both_original_equations_retained':True,'both_anchored_errors_retained':True,'both_actual_roots_same_W_required':True,
            'universal_prefix_validity_verified':False,'physical_realization_verified':False,
            'fresh_supplier_to_current_Lean_linkage_verified':False,'actual_root_existence_and_window_membership_verified':False,
            'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_milestone_delta':0,'shift61_used':False,
            'checks':dict(COUNTS),'total_checks':sum(COUNTS.values())}
    (HERE/'all_block_quadratic.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'TARGET',target)
    for k in ('total_gains','additional_gains','center','radius','radius_saving_over_r774_percent','radius_saving_over_two_moment_percent','conditional_target_band'):
        print(k,result[k] if k=='conditional_target_band' else [arb(v).str(40) for v in result[k]] if isinstance(result[k],list) else arb(result[k]).str(40))
    for row in anchors: print('ANCHOR',row['v'],arb(row['lower']).str(30),arb(row['upper']).str(30))
if __name__=='__main__': main()
