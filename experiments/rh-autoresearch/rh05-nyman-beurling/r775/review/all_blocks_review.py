"""Independent all-seventeen-block quadratic-support reconstruction.

Uses only sealed prior independent original observations and prior native inputs.
No concurrent producer is read. Universal prefix bounds and actual-root window
membership remain premises; this is neither Lean acceptance nor pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[1]
COUNT=Counter();READS=set()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):READS.add(p);return json.loads((ROOT/p).read_text())
def load(p):
    READS.add(p);s=spec_from_file_location('prior_independent_box',ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
lp=load('r765/review/two_moment_review.py')
def aa(v):v=Q(v);return arb(v.numerator)/v.denominator
def show(v):return v.str(70)
def ps2(n):return Q(n*(n-1)*(2*n-1),6)
def tau(s,nodes):
    den=1;total=Q(0)
    for v in nodes:den*=s+v;total+=Q(1,s+v)
    return total/den
def coefficient(a,p,q,B):return tau(a+1,(p,q,B))-tau(a+2,(p,q,B))
def second(r,rec):
    if rec['kind']=='zero':return Q(0)
    if rec['kind']=='one':return ps2(r)
    if rec['kind']=='single':return Q(0)
    p=rec['j'];q=p+rec['m']+1
    return ps2(q)-ps2(p+1)+p*p*rec['alpha']+q*q*rec['beta']
def certify(a,r,t,z,u):
    recs=lp.candidates(r,t,z);rec=recs[0]
    old=lp.candidate_cost(a,r,rec);us=second(r,rec)
    ck(all(lp.candidate_cost(a,r,v)==old and second(r,v)==us for v in recs),'all_candidates_same_old_cost_and_second_moment')
    ck(u>=us,'second_moment_convex_order')
    if rec['kind']!='block':return old,Q(0),None
    p=rec['j'];q=p+rec['m']+1;B=r-1;gam=coefficient(a,p,q,B)
    ck(gam>0,'positive_quadratic_coefficient')
    d=lambda i:lp.d(a+1+i)
    slope=(d(q)-d(p))/(q-p)
    if q<B:
        ck(gam==(d(B)-d(p)-(B-p)*slope)/((B-p)*(B-q)),'ordinary_chord_formula')
    else:
        deriv=Q(-2,(a+1+B)**3)+Q(2,(a+2+B)**3)
        ck(gam==(deriv-slope)/(B-p),'right_repeated_node_Hermite_formula')
    gain=gam*(u-us)
    return old+gain,gain,{'p':str(p),'q':str(q),'B':str(B),'alpha':str(rec['alpha']),'beta':str(rec['beta']),
        'gamma':str(gam),'old_second':str(us),'actual_second':str(u),'second_gap':str(u-us),'normalized_gain':str(gain),'old_min':str(old)}
def controls():
    configs=0;repeated=0;profiles=0
    for a in (0,2,17):
      for B in range(1,9):
       for p in range(B):
        for q in range(p+1,B+1):
         configs+=1;repeated+=(q==B)
         gam=coefficient(a,p,q,B);d=lambda i:lp.d(a+1+i);h=(d(q)-d(p))/(q-p)
         ck(gam>0,'all_finite_positive_coefficients')
         for i in range(B+1):
          residual=d(i)-d(p)-(i-p)*h-gam*(i-p)*(i-q)
          rhs=-(i-p)*(i-q)*(i-B)*(tau(a+1,(p,q,B,i))-tau(a+2,(p,q,B,i)))
          ck(residual==rhs,'exact_all_index_factorization')
          ck((residual<=0 if p<i<q else residual>=0),'all_index_support_signs')
    for a in (0,5):
     for r in range(1,7):
      for ys in product((Q(0),Q(1,2),Q(1)),repeat=r):
       profiles+=1;t=sum(ys,Q(0));z=sum((i*y for i,y in enumerate(ys)),Q(0));u=sum((i*i*y for i,y in enumerate(ys)),Q(0))
       value,gain,row=certify(a,r,t,z,u);actual=sum((lp.d(a+1+i)*y for i,y in enumerate(ys)),Q(0))
       ck(value<=actual,'gain_inequality_for_actual_box_profiles')
       if row:
        p,q,B=(int(row[k]) for k in ('p','q','B'));rec=lp.candidates(r,t,z)[0];star=lp.materialize(r,rec)
        product_gap=sum(((i-p)*(i-q)*(ys[i]-star[i]) for i in range(r)),Q(0))
        ck(product_gap==u-second(r,rec)>=0,'separate_signed_quadratic_product_proof')
    return {'interpolation_configurations':configs,'repeated_right_node_configurations':repeated,'box_profiles':profiles}
def main():
    finite=controls();ctx.prec=20000
    base=rd('r770/subdivide_7k2.json');ind=rd('r774/review/quadratic_review.json')
    obs={int(n):{k:Q(v) for k,v in row.items()} for n,row in ind['observations'].items()}
    ck(set(obs)==set(map(int,base['cutoffs'])) and len(obs)==18,'same_eighteen_cutoffs')
    cap=Q(base['local_budget']['C2']);rows=[];gains={k:Q(0) for k in ('minimum','maximum')}
    updated=[];all_u={}
    for block in base['blocks']:
        a,b=int(block['a']),int(block['b']);r=b-a;left,right=obs[a],obs[b]
        s0=(b+1)*right['X']-(a+1)*left['X']-(right['V']-left['V'])
        s1=(b*(b+1)*right['X']-a*(a+1)*left['X']-(right['W']-left['W'])+(right['V']-left['V']))/2
        s2=(b*(b+1)*(2*b+1)*right['X']-a*(a+1)*(2*a+1)*left['X']-2*(right['R']-left['R'])+3*(right['W']-left['W'])-(right['V']-left['V']))/6
        ck(s0==Q(block['sum_exact']) and s1==Q(block['first_moment_exact']),'inherited_prefix_reconstruction_both_previous_moments')
        prior=next(v for v in ind['blocks'] if int(v['a'])==a and int(v['b'])==b)
        ck(s2==Q(prior['U']),'second_prefix_reconstruction_matches_prior_independent')
        all_u['/'.join(block['labels'])]=str(s2)
        t=(r+s0/cap)/2;z=(Q(r*(r-1),2)+(s1-(a+1)*s0)/cap)/2
        u=(ps2(r)+(s2-2*(a+1)*s1+(a+1)**2*s0)/cap)/2
        ck(t==Q(block['t']) and z==Q(block['z']) and u==Q(prior['normalized_second']),'all_three_same_profile_moments')
        newbounds=[]
        for kind in ('minimum','maximum'):
            tt,zz,uu=(t,z,u) if kind=='minimum' else (r-t,Q(r*(r-1),2)-z,ps2(r)-u)
            new,gain,record=certify(a,r,tt,zz,uu);ck(record is not None and gain>0,'all_original_extrema_strictly_improve')
            scaled=2*cap*gain;gains[kind]+=scaled
            oldcost=Q(record['old_min']);oldbound=2*cap*oldcost-cap*lp.weight_sum(a,r)
            if kind=='maximum':oldbound=-oldbound
            ck(oldbound==Q(block['lower' if kind=='minimum' else 'upper']),'all_original_old_bounds_reconstructed')
            newbound=oldbound+scaled if kind=='minimum' else oldbound-scaled
            newbounds.append(newbound)
            rows.append({'labels':block['labels'],'a':str(a),'b':str(b),'kind':kind,'scaled_gain':str(scaled),'scaled_gain_ball':show(aa(scaled)),'new_bound':str(newbound),'certificate':record})
        ck(newbounds[0]<newbounds[1],'every_updated_block_bounds_order')
        updated.append(newbounds)
    ck(len(rows)==34 and len(updated)==17,'all_seventeen_blocks_and_thirty_four_certificates')
    before=list(map(Q,base['intersection_bounds_exact']));interval=[before[0]+gains['minimum'],before[1]-gains['maximum']]
    ck(before[0]<interval[0]<0<interval[1]<before[1],'complete_interval_nests_and_contains_zero')
    center=sum(interval)/2;radius=(interval[1]-interval[0])/2;oldradius=(before[1]-before[0])/2
    ck(radius==oldradius-(gains['minimum']+gains['maximum'])/2,'source_radius_exact_update')
    r774_interval=list(map(Q,ind['interval']))
    ck(r774_interval[0]<interval[0]<interval[1]<r774_interval[1],'new_complete_interval_nests_r774')
    level=[arb(base['complete_parent_level_bounds'][0]).lower()+aa(gains['maximum']).lower(),arb(base['complete_parent_level_bounds'][1]).upper()-aa(gains['minimum']).lower()]
    inp=rd('r519/input.json');sm=rd('r519/smooth.json');phy=rd('r558/joint_supplier.json');last=rd('r611/native_child.json')['centers'][-1]
    q,q0=int(last['q']),int(last['qprev']);u0=Q(*map(int,last['r']))*q;ck(u0.denominator==1,'chart_base_numerator_integer');u0=int(u0)
    u1,rem=divmod(u0*q0+1,q);D=166884076*q+34305871*q0;E=2768313*q+569074*q0;P=166884076*u0+34305871*u1;R=2768313*u0+569074*u1
    ck(rem==0 and u1*q-u0*q0==1 and P*E-R*D==-1 and min(D,E)>0,'full_chart_denominators_and_decreasing_orientation')
    x0=Q(P+R,D+E);yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(sm['original_window_coordinate']);eps=arb('1e-300');anchors=[]
    for s in ('509462/1000000','509694/1000000','50947/100000','50969/100000'):
        v=Q(s);x=(P*v+R)/(D*v+E);delta=x-x0
        ck(delta==(1-v)/((D*v+E)*(D+E)) and delta>0,'full_displacement_identity')
        ck(-1<wc+Y*aa(x-yc)<1,'all_new_anchors_in_original_window')
        dd=aa(delta);omega=dd*(arb(3)/2-dd.log());lo=level[0]+(Y-1-5/Y)*dd-omega-eps;hi=level[1]+(Y+1+5/Y)*dd+omega+eps
        anchors.append({'v':s,'lower':show(lo.lower()),'upper':show(hi.upper())})
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'prior_r774_band_preserved')
    certified=arb(anchors[2]['lower'])>0 and arb(anchors[3]['upper'])<0
    ck(certified,'requested_50947_50969_band_certified_conditionally')
    heads=base['all_retained_centers'].copy();radii=base['all_retained_radii'].copy();hs=base['replaced_slots']['head'];rs=base['replaced_slots']['composite_radius'];oldcenter=sum(before)/2
    heads[hs]=show(arb(heads[hs])+aa(center-oldcenter));radii[rs]=show((arb(radii[rs])-aa(oldradius-radius)).upper())
    ck(len(heads)==len(radii)==20 and all(heads[i]==base['all_retained_centers'][i] for i in range(20) if i!=hs) and all(radii[i]==base['all_retained_radii'][i] for i in range(20) if i!=rs),'twenty_occurrences_nineteen_unchanged_slots')
    result={'scope':__doc__,'no_concurrent_owner_producer_read_before_sealing':True,'source_sha256':sha(Path(__file__)),'finite_controls':finite,'certificate_rows':rows,'second_prefix_moments':all_u,'gains':{k:str(v) for k,v in gains.items()},'gain_balls':{k:show(aa(v)) for k,v in gains.items()},'old_interval':list(map(str,before)),'interval':list(map(str,interval)),'center_exact':str(center),'radius_exact':str(radius),'center_ball':show(aa(center)),'radius_ball':show(aa(radius)),'radius_saving_percent_vs_r770':show(aa(100*(oldradius-radius)/oldradius)),'radius_saving_percent_vs_r774':show(aa(100*(Q(ind['radius_exact'])-radius)/Q(ind['radius_exact']))),'complete_physical_level_bounds':list(map(show,level)),'anchor_rows':anchors,'conditional_band':['50947/100000','50969/100000'],'all_retained_centers':heads,'all_retained_radii':radii,'remaining_radius_exact':base['remaining_radius_exact'],'literal_N':base['literal_N'],'retained_native_obligations_source':'r770/subdivide_7k2.json','new_cutoffs':0,'new_log_grid_nodes':0,'new_observations':0,'Lean_acceptance_claimed':False,'universal_prefix_bounds_verified':False,'physical_realization_verified':False,'actual_root_existence_and_window_membership_verified':False,'original_pair_excluded':False,'verified_milestone_delta':0,'shift61_used':False,'checks':dict(COUNT),'lp_checks':dict(lp.C),'total_checks':sum(COUNT.values())+sum(lp.C.values()),'dependency_sha256':{p:sha(ROOT/p) for p in sorted(READS)}}
    dest=HERE/'all_blocks_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print('REVIEW_SEALED',result['total_checks'],'checks',flush=True)
    for k in ('gain_balls','radius_ball','radius_saving_percent_vs_r774','conditional_band','anchor_rows'):print(k,result[k],flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
if __name__=='__main__':main()
