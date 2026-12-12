"""Combined interior/exterior movable-node dual for existing prefix moments.

Original observations, full infinite continuation, twenty physical slots and
actual-root premises are retained. No Lean acceptance or orbit attainment.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
COUNTS=Counter()
def ck(ok,label):
    assert ok,label
    COUNTS[label]+=1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def load(name,p):
    sp=spec_from_file_location(name,ROOT/p); m=module_from_spec(sp);sp.loader.exec_module(m);return m
outer=load('exterior_capacity','r776/capacity_quadratic.py')
prior=outer.prior;opt=prior.opt;aa=prior.aa;outward=prior.outward

def sums(l,h):
    if l>h: return (0,0,0)
    return (h-l+1,(h*(h+1)-(l-1)*l)//2,prior.square_sum(h+1)-prior.square_sum(l))
def ksum(p,q,l,h):
    n,z,u=sums(l,h);return u-(p+q)*z+p*q*n
def capacity(p,q,s,B):
    return outer.capacity(p,q,s,B) if s>=q else outer.capacity(p,q,q,B)-ksum(p,q,s+1,q-1)
def threshold(p,q,B,delta):
    lo,hi=p,B
    while lo<hi:
        mid=(lo+hi)//2
        if capacity(p,q,mid,B)<=delta: hi=mid
        else: lo=mid+1
    return lo
def residual_sum(a,p,q,gam,l,h):
    if l>h:return Q(0)
    n,z,_=sums(l,h)
    slope=(opt.weight(a,q)-opt.weight(a,p))/(q-p)
    weights=Q(1,(a+l+1)**2)-Q(1,(a+h+2)**2)
    return weights-n*opt.weight(a,p)-slope*(z-p*n)-gam*ksum(p,q,l,h)
def gain(a,p,q,B,delta,s):
    gam=prior.gamma(a,p,q,s)
    if s>=q:return gam*delta+residual_sum(a,p,q,gam,s+1,B)
    return gam*delta+residual_sum(a,p,q,gam,q+1,B)-residual_sum(a,p,q,gam,s+1,q-1)
def boundary_solution(p,q,s,B,t,z,u):
    """Exact box-dual equality test, including repeated interpolation nodes."""
    intervals=((p+1,min(s,q)-1),(max(s,q)+1,B))
    forced=[sum(sums(l,h)[j] for l,h in intervals) for j in range(3)]
    A=[v-w for v,w in zip((t,z,u),forced)];nodes=sorted({p,q,s})
    if len(nodes)==2:
        x,y=nodes;by=(A[1]-x*A[0])/(y-x);bx=A[0]-by
        return nodes,[bx,by],x*x*bx+y*y*by==A[2]
    vals=[]
    for x in nodes:
        y,z0=[n for n in nodes if n!=x]
        vals.append((A[2]-(y+z0)*A[1]+y*z0*A[0])/((x-y)*(x-z0)))
    return nodes,vals,True

def finite_controls():
    profiles=0;improvements=0;attained=0;unattained=0;triple=0;repeated_left=0
    for a in (Q(0),Q(1,3)):
      for r in range(1,7):
       B=r-1;d=[opt.weight(a,i) for i in range(r)]
       for y in product((Q(0),Q(1,2),Q(1)),repeat=r):
        t=sum(y,Q(0));z=sum((i*y[i] for i in range(r)),Q(0));u=sum((i*i*y[i] for i in range(r)),Q(0))
        value,rec,ustar=prior.profile(a,r,t,z)
        if rec is None:
            ck(u==ustar,'degenerate_fiber_has_fixed_second_moment');continue
        p,m,alpha,beta=rec;q=p+m+1;delta=u-ustar
        s=threshold(p,q,B,delta);chosen=gain(a,p,q,B,delta,s)
        allg=[gain(a,p,q,B,delta,j) for j in range(p,B+1)]
        ck(chosen==max(allg),'binary_threshold_equals_complete_family_maximum')
        ck(capacity(p,q,s,B)<=delta and (s==p or delta<capacity(p,q,s-1,B)),'leftmost_capacity_threshold_or_clip')
        ck(sum((d[i]*y[i] for i in range(r)),Q(0))>=value+chosen,'combined_box_weak_duality_actual_profile')
        improvements+=chosen>max(allg[q-p:]);profiles+=1
        for j in range(p,B+1):
            gam=prior.gamma(a,p,q,j);slope=(d[q]-d[p])/(q-p)
            res=[d[i]-d[p]-slope*(i-p)-gam*(i-p)*(i-q) for i in range(r)]
            for i,v in enumerate(res):
                fact=-(i-p)*(i-q)*(i-j)*(prior.tau(a+1,(p,q,j,i))-prior.tau(a+2,(p,q,j,i)))
                neg=(p<i<j or i>q) if j<=q else (p<i<q or i>j)
                ck(v==fact and (v<0)==neg and (v==0)==(i in {p,q,j}),'all_index_factor_sign_and_repeated_nodes')
            ys=lambda i:alpha if i==p else beta if i==q else Q(p<i<q)
            direct=gam*delta+sum(min(v,0) for v in res)-sum(res[i]*ys(i) for i in range(r))
            ck(allg[j-p]==direct,'interior_subtraction_equals_general_box_dual')
            nodes,xs,moment_ok=boundary_solution(p,q,j,B,t,z,u)
            eq=moment_ok and all(0<=x<=1 for x in xs)
            if eq:
                forced=[Q(v<0) for v in res]
                for n,x in zip(nodes,xs):forced[n]=x
                ck([sum((i**k*forced[i] for i in range(r)),Q(0)) for k in range(3)]==[t,z,u] and sum(d[i]*forced[i] for i in range(r))==value+allg[j-p],'equality_boundary_reconstruction_all_moments_and_objective')
                attained+=1
            else:unattained+=1
            repeated_left+=j==p
            if j<B:
                gd=gam-prior.gamma(a,p,q,j+1)
                ck(gd==prior.tau(a+1,(p,q,j,j+1))-prior.tau(a+2,(p,q,j,j+1))>0,'adjacent_multiplier_exact_positive')
                ck(allg[j-p]-allg[j+1-p]==gd*(delta-capacity(p,q,j,B)),'combined_adjacent_difference')
                ck(capacity(p,q,j,B)-capacity(p,q,j+1,B)==abs((j+1-p)*(j+1-q)),'capacity_monotonicity_and_unique_plateau')
                tie=capacity(p,q,j,B)
                ck(gain(a,p,q,B,tie,j)==gain(a,p,q,B,tie,j+1),'capacity_equality_adjacent_tie')
        if q<B:
            tie=capacity(p,q,q,B)
            ck(gain(a,p,q,B,tie,q-1)==gain(a,p,q,B,tie,q)==gain(a,p,q,B,tie,q+1),'triple_capacity_plateau_tie')
            triple+=1
    ck(all(v>0 for v in (improvements,attained,unattained,triple,repeated_left)),'finite_strict_gains_attainment_and_degeneracy_coverage')
    return dict(profiles=profiles,strict_interior_improvements=improvements,attained=attained,unattained=unattained,triple_ties=triple,repeated_left=repeated_left)

def physical(old,prev,center,radius,totals):
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    heads=old['all_retained_centers'].copy();radii=old['all_retained_radii'].copy();base=rd('r751/right128.json')
    fixedrad=sum((arb(v).upper() for v in [base['retained_two_suppliers']['increment_strip_discretization'],base['LEFT1088_remainder_retained'],base['selected_complete_remainder'],base['serialization_surcharge_retained']]),arb(0))
    heads[hs]=outward(arb(base['signed_head'])+aa(center));radii[rs]=outward((fixedrad+aa(radius)).upper())
    ck(len(heads)==len(radii)==20 and all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs) and all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs),'all_twenty_occurrences_nineteen_other_heads_radii_literal')
    source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
    phy=rd('r558/joint_supplier.json');sm=rd('r519/smooth.json');inp=rd('r519/input.json');cc=rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q
    ck(U0.denominator==1,'integral_native_chart');U0=int(U0);U1,mod=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(mod==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and min(D,E)>0,'native_chart_determinant_and_complete_denominators')
    x=lambda v:(P*v+R)/(D*v+E);x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(sm['original_window_coordinate'])
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor_precision');scale=10**4037;dd=aa(x0-yc)
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    direct=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper());level=[direct.lower(),direct.upper()]
    ideal=[arb(old['complete_parent_level_bounds'][0]).lower()+aa(totals[1]).lower(),arb(old['complete_parent_level_bounds'][1]).upper()-aa(totals[0]).lower()]
    rounding=[abs(level[i]-ideal[i]).upper() for i in (0,1)]
    ck(all(v<arb('1e-307') for v in rounding),'outward_rounding_debit_retained_by_direct_reconstruction')
    ck(arb(prev['complete_physical_level_bounds'][0])<level[0]<level[1]<arb(prev['complete_physical_level_bounds'][1]),'physical_signed_subtraction_swaps_gains_and_nests')
    ck(Y.rad()<1 and -1<wc+Y*aa(x0-yc)<1 and 2/Y<arb(1)/2,'reference_absolute_precision_and_same_window')
    ck(arb(1)/2-mlo<eps.log(),'uniform_exterior_debit')
    anchors=[]
    for text in ('509472/1000000','509684/1000000','509473/1000000','509683/1000000'):
        v=Q(text);pt=x(v);delta=pt-x0;ds=aa(delta)
        ck(delta==(1-v)/((D*v+E)*(D+E))>0 and -1<wc+Y*aa(pt-yc)<1,'anchor_same_window_and_full_native_displacement')
        omega=ds*(arb(3)/2-ds.log())
        lo=level[0]+mlo*ds-omega-eps;hi=level[1]+mhi*ds+omega+eps
        anchors.append(dict(v=text,lower=outward(lo.lower()),upper=outward(hi.upper())))
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'inherited_conditional_band_preserved')
    target=arb(anchors[2]['lower'])>0 and arb(anchors[3]['upper'])<0
    return dict(complete_physical_level_bounds=list(map(outward,level)),ideal_transported_level_bounds=list(map(outward,ideal)),physical_rounding_differences=list(map(outward,rounding)),all_retained_centers=heads,all_retained_radii=radii,anchor_rows=anchors,requested_band_certified=target,conditional_target_band=['509473/1000000','509683/1000000'] if target else prev['conditional_target_band'])

def main():
    finite=finite_controls();ctx.prec=60000
    old=rd('r770/subdivide_7k2.json');prev=rd('r776/capacity_quadratic.json');fixed=rd('r775/all_block_quadratic.json');acquired=rd('r774/quadratic_support.json')
    for filename,obj in [('r776/capacity_quadratic.py',prev),('r775/all_block_quadratic.py',fixed),('r774/quadratic_support.py',acquired)]:
        ck(obj['source_sha256']==sha(ROOT/filename),'sealed_input_program')
        for p,h in obj['dependency_sha256'].items():ck(sha(ROOT/p)==h,'unchanged_input_hash')
    C=Q(old['local_budget']['C2']);rows=[];totals=[Q(0),Q(0)];increments=[Q(0),Q(0)]
    vals=lambda n,l:Q(old['moments_exact'][n+'_'+l])
    for b0,bprev,bfixed in zip(old['blocks'],prev['rows'],fixed['rows']):
        ck(b0['labels']==bprev['labels']==bfixed['labels'],'same_original_seventeen_blocks')
        al,bl=b0['labels'];a,b=int(b0['a']),int(b0['b']);r=b-a;B=r-1
        U=prior.second_prefix(a,b,vals('X',al),vals('X',bl),vals('V',bl)-vals('V',al),vals('W',bl)-vals('W',al),Q(acquired['R_exact'][bl])-Q(acquired['R_exact'][al]))
        ck(U==Q(bfixed['second_prefix_exact']),'same_original_second_prefix_reconstructed_with_inherited_left_prefix')
        mass,first=Q(b0['sum_exact']),Q(b0['first_moment_exact']);t,z=Q(b0['t']),Q(b0['z'])
        u=(prior.square_sum(r)+(U-2*(a+1)*first+(a+1)**2*mass)/C)/2;certs=[]
        for comp,(pc,fc) in enumerate(zip(bprev['certificates'],bfixed['certificates'])):
            tt,zz,uu=(r-t,Q(r*(r-1),2)-z,prior.square_sum(r)-u) if comp else (t,z,u)
            value,rec,ustar=prior.profile(a,r,tt,zz);ck(rec is not None,'all_original_profiles_nondegenerate')
            p,m,alpha,beta=rec;q=p+m+1;delta=uu-ustar
            ck((p,q,alpha,beta,uu,ustar,delta)==(int(fc['p']),int(fc['q']),Q(fc['alpha']),Q(fc['beta']),Q(fc['actual_second']),Q(fc['old_second']),Q(pc['delta'])),'original_profile_and_all_complementary_moments_reconstructed')
            s=threshold(p,q,B,delta);cap=capacity(p,q,s,B);gam=prior.gamma(a,p,q,s)
            ck(cap<=delta and (s==p or delta<capacity(p,q,s-1,B)),'huge_exact_combined_capacity_bracket')
            g=2*C*gain(a,p,q,B,delta,s);inc=g-Q(pc['gain_exact'])
            ck(inc>0,'all_thirty_four_original_endpoint_improvements')
            for ss in sorted({p,p+1,s-1,s,s+1,q-1,q,q+1,B}):
                if p<=ss<=B:ck(g>=2*C*gain(a,p,q,B,delta,ss),'huge_selected_neighbor_and_endpoint_comparisons')
            slope=(opt.weight(a,q)-opt.weight(a,p))/(q-p)
            for i in sorted({0,p-1,p,p+1,(p+s)//2,s-1,s,s+1,(s+q)//2,q-1,q,q+1,B}):
                if 0<=i<=B:
                    res=opt.weight(a,i)-opt.weight(a,p)-slope*(i-p)-gam*(i-p)*(i-q)
                    ck(res==-(i-p)*(i-q)*(i-s)*(prior.tau(a+1,(p,q,s,i))-prior.tau(a+2,(p,q,s,i))) and (res<0)==((p<i<s or i>q) if s<=q else (p<i<q or i>s)),'huge_boundary_factorization_and_sign')
            nodes,xs,moment_ok=boundary_solution(p,q,s,B,tt,zz,uu)
            attained=moment_ok and all(0<=v<=1 for v in xs)
            totals[comp]+=g;increments[comp]+=inc
            certs.append(dict(complement=bool(comp),p=str(p),q=str(q),s=str(s),B=str(B),s_over_B=outward(aa(Q(s,B))),gamma=str(gam),delta=str(delta),capacity_exact=str(cap),previous_capacity_exact=str(capacity(p,q,s-1,B)) if s>p else None,gain_exact=str(g),incremental_gain_exact=str(inc),incremental_gain=outward(aa(inc)),zero_nodes=list(map(str,nodes)),boundary_values_exact=list(map(str,xs)),boundary_values=list(map(lambda x:outward(aa(x)),xs)),boundary_second_moment_consistent=moment_ok,box_dual_attained=attained))
        lo,hi=Q(b0['lower'])+Q(certs[0]['gain_exact']),Q(b0['upper'])-Q(certs[1]['gain_exact'])
        ck(Q(bprev['lower_exact'])<lo<hi<Q(bprev['upper_exact']),'each_original_block_interval_strictly_nested')
        rows.append(dict(labels=b0['labels'],a=str(a),b=str(b),certificates=certs,lower_exact=str(lo),upper_exact=str(hi)))
    raw=(Q(old['intersection_center_exact'])-Q(old['intersection_radius_exact'])+totals[0],Q(old['intersection_center_exact'])+Q(old['intersection_radius_exact'])-totals[1])
    before=list(map(Q,prev['interval_exact']));bounds=(max(raw[0],before[0]),min(raw[1],before[1]))
    ck(bounds==raw and before[0]<bounds[0]<0<bounds[1]<before[1],'complete_infinite_intersection_equals_nested_raw_and_still_contains_zero')
    center,radius=sum(bounds)/2,(bounds[1]-bounds[0])/2
    ck(Q(prev['radius_exact'])-radius==sum(increments)/2 and center-Q(prev['center_exact'])==(increments[0]-increments[1])/2,'incremental_gains_charged_once_signed_center_radius')
    ck(all(totals[i]==Q(prev['total_gains_exact'][i])+increments[i] for i in (0,1)),'exact_two_moment_baseline_total_gain_reconstruction')
    phy=physical(old,prev,center,radius,totals)
    deps=['r776/capacity_quadratic.py','r776/capacity_quadratic.json','r775/all_block_quadratic.py','r775/all_block_quadratic.json','r774/quadratic_support.py','r774/quadratic_support.json','r770/subdivide_7k2.json','r765/two_moment_envelope.py','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r751/right128.json']
    result=dict(scope=__doc__,source_sha256=sha(Path(__file__)),dependency_sha256={p:sha(ROOT/p) for p in deps},shared_dev_read_input='e74d45af26c0a930b3c6c206c5c01042c9a6a587',finite_controls=finite,rows=rows,total_gains_exact=list(map(str,totals)),incremental_gains_exact=list(map(str,increments)),incremental_gains=list(map(lambda x:outward(aa(x)),increments)),interval_exact=list(map(str,bounds)),center_exact=str(center),radius_exact=str(radius),center=outward(aa(center)),radius=outward(aa(radius)),radius_saving_percent=outward(aa(100*(Q(prev['radius_exact'])-radius)/Q(prev['radius_exact']))),remaining_radius_exact=old['remaining_radius_exact'],replaced_slots=old['replaced_slots'],all_twenty_original_components=old['all_twenty_original_components'],new_original_observations=0,new_cutoffs=0,new_log_grid_nodes=0,total_blocks=17,retained_obligations_source='r770/subdivide_7k2.json',literal_N=old['literal_N'],gap_barrier_retained=old['gap_barrier_retained'],both_original_equations_retained=True,both_anchored_errors_retained=True,both_actual_roots_same_W_required=True,universal_prefix_validity_verified=False,physical_realization_verified=False,fresh_supplier_to_current_Lean_linkage_verified=False,actual_root_existence_and_window_membership_verified=False,full_three_moment_box_optimality_claimed=False,original_pair_excluded=False,Lean_acceptance_claimed=False,verified_milestone_delta=0,shift61_used=False,**phy)
    result.update(checks=dict(COUNTS),total_checks=sum(COUNTS.values()))
    (HERE/'interior_quadratic.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'TARGET',result['requested_band_certified'])
    for key in ('incremental_gains','center','radius','radius_saving_percent','conditional_target_band'):
        v=result[key];print(key,v if key=='conditional_target_band' else [arb(x).str(40) for x in v] if isinstance(v,list) else arb(v).str(40))
    print('INTERIOR',sum(int(c['p'])<int(c['s'])<int(c['q']) for r in rows for c in r['certificates']),'LEFT_CLIPPED',sum(c['p']==c['s'] for r in rows for c in r['certificates']),'ATTAINED',sum(c['box_dual_attained'] for r in rows for c in r['certificates']))
    for r in phy['anchor_rows']:print('ANCHOR',r['v'],arb(r['lower']).str(30),arb(r['upper']).str(30))
if __name__=='__main__':main()
