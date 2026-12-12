"""Exact quadratic box-dual steps along the two outer-contact direction.

All original observations and the complete infinite continuation are retained.
Finite rational certificates are not Lean acceptance or physical realization.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import lcm
from pathlib import Path
import hashlib, json, sys
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
COUNTS=Counter()
def ck(ok,label):
    assert ok,label
    COUNTS[label]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def load(name,p):
    sp=spec_from_file_location(name,ROOT/p);m=module_from_spec(sp);sp.loader.exec_module(m);return m
prior=load('interior_prior','r777/interior_quadratic.py')
aa,outward,opt=prior.aa,prior.outward,prior.opt
def dot(v,w):return sum((x*y for x,y in zip(v,w)),Q(0))
def at(v,i):return (v[2]*i+v[1])*i+v[0]
def psum(v,l,h):return dot(v,prior.sums(l,h))
def wsum(a,l,h):return Q(0) if l>h else Q(1,(a+l+1)**2)-Q(1,(a+h+2)**2)

class Ray:
    def __init__(self,a,p,s,q,B,mom):
        assert 0<=p<s<q<=B and a>=0
        self.a,self.p,self.s,self.q,self.B,self.mom=a,p,s,q,B,mom
        gam=prior.prior.gamma(a,p,q,s)
        slope=(opt.weight(a,q)-opt.weight(a,p))/(q-p)
        self.P=(opt.weight(a,p)-slope*p+gam*p*q,slope-gam*(p+q),gam)
        D=(q-p)*(s-p)*(q-s);h=p+q-2*s;c=s*(p+q)-p*p-q*q
        self.V=(Q(-c*s,D),Q(c-h*s,D),Q(h,D))
        self.mV=dot(self.V,mom)
        self.scale=opt.weight(a,p)
        ck([at(self.V,i) for i in (p,s,q)]==[1,0,-1],'outer_lagrange_direction_exact')

    def evaluate(self,eps):
        """Closed exact dual and right derivative; concavity certifies every grid sign."""
        coef=tuple(x+eps*y for x,y in zip(self.P,self.V))
        den=lcm(*(x.denominator for x in coef));nums=[int(x*den) for x in coef]
        A=Q(self.a+1);ad=A.denominator;an=A.numerator
        def J(i):
            v=an+ad*i
            return den*ad**3*(2*v+ad)-((nums[2]*i+nums[1])*i+nums[0])*v*v*(v+ad)**2
        s,B=self.s,self.B
        def pos(i):return True if i==s else J(i)<=0 if i<s else J(i)>=0
        lo,hi=0,s
        while lo<hi:
            mid=(lo+hi)//2
            if pos(mid):hi=mid
            else:lo=mid+1
        left=lo
        lo,hi=s,B
        while lo<hi:
            mid=(lo+hi+1)//2
            if pos(mid):lo=mid
            else:hi=mid-1
        right=lo
        ck(left<=self.p< s <self.q<=right,'outer_contacts_expand_and_middle_retained')
        ck(pos(left) and (left==0 or not pos(left-1)) and pos(right) and (right==B or not pos(right+1)),'exact_full_grid_sign_brackets')
        ranges=((left,s-1),(right+1,B))
        dual=dot(coef,self.mom)+sum((wsum(self.a,l,h)-psum(coef,l,h) for l,h in ranges),Q(0))
        sr=self.mV-sum((psum(self.V,l,h) for l,h in ranges),Q(0))
        jump=Q(0)
        if left!=s and J(left)==0:jump+=at(self.V,left)
        if right!=s and J(right)==0:jump-=at(self.V,right)
        ck(jump>=0,'contact_jump_nonnegative')
        return dict(epsilon=eps,dual=dual,right_slope=sr,left_slope=sr+jump,left=left,right=right,coef=coef)

    def first_crossing(self):
        candidates=[]
        for i in (self.p-1,self.q+1):
            if 0<=i<=self.B:
                v=at(self.V,i);rho=opt.weight(self.a,i)-at(self.P,i)
                if rho*v>0:candidates.append((rho/v,i))
        return min(candidates) if candidates else (None,None)

    def optimize(self,bits=56):
        start=self.evaluate(Q(0))
        if start['right_slope']<=0:return start,start,start,Q(0)
        low=start;high=self.evaluate(self.scale)
        doublings=0
        while high['right_slope']>0:
            low=high;high=self.evaluate(2*high['epsilon']);doublings+=1
            assert doublings<64,'finite ray optimizer bracket'
        for _ in range(bits):
            mid=self.evaluate((low['epsilon']+high['epsilon'])/2)
            if mid['right_slope']>0:low=mid
            else:high=mid
        best=max((low,high),key=lambda x:x['dual'])
        debit=low['right_slope']*(high['epsilon']-low['epsilon'])
        ck(low['right_slope']>0>=high['right_slope'] and debit>=0,'concave_ray_maximum_bracket_and_exact_error_debit')
        return best,low,high,debit

def finite_controls():
    profiles=0;crossings=0;raygains=0;ties=0
    for a in (Q(0),Q(1,3)):
      for r in range(3,7):
       B=r-1
       for y in product((Q(0),Q(1,2),Q(1)),repeat=r):
        mom=[sum((i**k*y[i] for i in range(r)),Q(0)) for k in range(3)]
        _,rec,us=prior.prior.profile(a,r,*mom[:2])
        if rec is None:continue
        p,n,alpha,beta=rec;q=p+n+1
        s=prior.threshold(p,q,B,mom[2]-us)
        if not p<s<q:continue
        ray=Ray(a,p,s,q,B,mom);profiles+=1
        base=ray.evaluate(Q(0));ep,ix=ray.first_crossing()
        direct=[]
        for i in range(r):
            v=at(ray.V,i);rho=opt.weight(a,i)-at(ray.P,i)
            if i not in {p,s,q} and rho*v>0:direct.append((rho/v,i))
        ck(ep==(min(direct)[0] if direct else None),'nearest_outer_sites_equal_exhaustive_first_crossing')
        if ep is not None:
            crossings+=1;first=ray.evaluate(ep)
            ck(first['dual']-base['dual']==ep*base['right_slope'],'first_crossing_exact_affine_gain')
        for e in (Q(0),ray.scale/16,ray.scale,ray.scale*16):
            out=ray.evaluate(e);rho=[opt.weight(a,i)-at(out['coef'],i) for i in range(r)]
            d=dot(out['coef'],mom)+sum(min(v,0) for v in rho)
            sr=ray.mV-sum(at(ray.V,i) for i in range(r) if rho[i]<0)-sum(max(at(ray.V,i),0) for i in range(r) if rho[i]==0)
            sl=ray.mV-sum(at(ray.V,i) for i in range(r) if rho[i]<0)-sum(min(at(ray.V,i),0) for i in range(r) if rho[i]==0)
            ck((d,sr,sl)==(out['dual'],out['right_slope'],out['left_slope']),'closed_dual_and_both_slopes_equal_exhaustive_grid')
            ck(d<=sum((opt.weight(a,i)*y[i] for i in range(r)),Q(0)),'actual_three_moment_profile_box_weak_duality')
            for i in range(r):
                ck((rho[i]<0)==(out['left']<=i<s or out['right']<i<=B) or rho[i]==0,'all_index_concavity_sign_pattern')
        best,lo,hi,debit=ray.optimize(10)
        ck(best['dual']>=base['dual'],'finite_ray_nondecrease')
        raygains+=best['dual']>base['dual']
        ties+=ep is not None and len([v for v,i in direct if v==ep])>1
    ck(profiles>0 and crossings>0 and raygains>0,'finite_profiles_first_crossings_and_strict_gains')
    return dict(profiles=profiles,crossings=crossings,strict_ray_gains=raygains,first_crossing_ties=ties)

def main():
    finite=finite_controls();ctx.prec=60000
    old=rd('r770/subdivide_7k2.json');prev=rd('r777/interior_quadratic.json');fixed=rd('r775/all_block_quadratic.json')
    ck(prev['source_sha256']==sha(ROOT/'r777/interior_quadratic.py'),'sealed_previous_program')
    for f,h in prev['dependency_sha256'].items():ck(sha(ROOT/f)==h,'unchanged_acquired_input')
    C=Q(old['local_budget']['C2']);totals=[Q(0),Q(0)];incs=[Q(0),Q(0)];rows=[]
    for b0,bp,bf in zip(old['blocks'],prev['rows'],fixed['rows']):
        a,b=int(b0['a']),int(b0['b']);r=b-a;B=r-1
        t,z=Q(b0['t']),Q(b0['z']);U=Q(bf['second_prefix_exact']);mass,first=Q(b0['sum_exact']),Q(b0['first_moment_exact'])
        u=(prior.prior.square_sum(r)+(U-2*(a+1)*first+(a+1)**2*mass)/C)/2
        certs=[]
        for comp,pc in enumerate(bp['certificates']):
            p,s,q=map(int,(pc['p'],pc['s'],pc['q']))
            mom=(r-t,Q(r*(r-1),2)-z,prior.prior.square_sum(r)-u) if comp else (t,z,u)
            ray=Ray(a,p,s,q,B,mom);base=ray.evaluate(Q(0))
            boundary=list(map(Q,pc['boundary_values_exact']))
            ck(base['right_slope']==boundary[0]-1-boundary[2]>0,'original_free_boundary_violation_equals_exact_improving_slope')
            best,lo,hi,debit=ray.optimize()
            inc=2*C*(best['dual']-base['dual']);g=Q(pc['gain_exact'])+inc
            ck(inc>0 and best['dual']>=base['dual'],'all_thirty_four_rational_steps_strictly_improve')
            ep,ix=ray.first_crossing();fc=2*C*ep*base['right_slope'] if ep else Q(0)
            ck(ep is not None and ep<best['epsilon'] and 0<fc<inc,'nearest_first_contact_gain_strictly_dominated')
            ck(2*C*debit<inc/Q(10**14),'ray_search_debit_small_relative_to_certified_gain')
            totals[comp]+=g;incs[comp]+=inc
            serialize=lambda row:{k:str(v) for k,v in row.items() if k!='coef'}
            certs.append(dict(complement=bool(comp),p=str(p),s=str(s),q=str(q),B=str(B),moments_exact=list(map(str,mom)),P_exact=list(map(str,ray.P)),V_exact=list(map(str,ray.V)),initial_right_slope_exact=str(base['right_slope']),selected=serialize(best),bracket_low=serialize(lo),bracket_high=serialize(hi),ray_optimality_debit_exact=str(2*C*debit),first_crossing_epsilon_exact=str(ep),first_crossing_node=str(ix),first_crossing_gain_exact=str(fc),incremental_gain_exact=str(inc),incremental_gain=outward(aa(inc)),gain_exact=str(g),full_box_attainment_claimed=False))
        lo,hi=Q(b0['lower'])+Q(certs[0]['gain_exact']),Q(b0['upper'])-Q(certs[1]['gain_exact'])
        ck(Q(bp['lower_exact'])<lo<hi<Q(bp['upper_exact']),'every_original_block_interval_strictly_nested')
        rows.append(dict(labels=b0['labels'],a=str(a),b=str(b),certificates=certs,lower_exact=str(lo),upper_exact=str(hi)))
    raw=(Q(old['intersection_center_exact'])-Q(old['intersection_radius_exact'])+totals[0],Q(old['intersection_center_exact'])+Q(old['intersection_radius_exact'])-totals[1])
    before=list(map(Q,prev['interval_exact']));bounds=(max(raw[0],before[0]),min(raw[1],before[1]))
    ck(bounds==raw and before[0]<bounds[0]<0<bounds[1]<before[1],'complete_infinite_intersection_equals_nested_raw_contains_zero')
    center,radius=sum(bounds)/2,(bounds[1]-bounds[0])/2
    ck(Q(prev['radius_exact'])-radius==sum(incs)/2 and center-Q(prev['center_exact'])==(incs[0]-incs[1])/2,'gains_charged_once_and_signed_center_exact')
    ck(all(totals[i]==Q(prev['total_gains_exact'][i])+incs[i] for i in (0,1)),'baseline_total_gain_reconstruction')
    phy=prior.physical(old,prev,center,radius,totals)
    deps=['r777/interior_quadratic.py','r777/interior_quadratic.json','r775/all_block_quadratic.json','r770/subdivide_7k2.json']
    result=dict(scope=__doc__,source_sha256=sha(Path(__file__)),dependency_sha256={f:sha(ROOT/f) for f in deps},shared_dev_read_input='dd4a3fcb55b9e5ceecff046e3e05198f78d6da36',finite_controls=finite,rows=rows,total_gains_exact=list(map(str,totals)),incremental_gains_exact=list(map(str,incs)),incremental_gains=[outward(aa(v)) for v in incs],interval_exact=list(map(str,bounds)),center_exact=str(center),radius_exact=str(radius),center=outward(aa(center)),radius=outward(aa(radius)),radius_saving_percent=outward(aa(100*(Q(prev['radius_exact'])-radius)/Q(prev['radius_exact']))),remaining_radius_exact=old['remaining_radius_exact'],replaced_slots=old['replaced_slots'],all_twenty_original_components=old['all_twenty_original_components'],new_original_observations=0,new_cutoffs=0,new_log_grid_nodes=0,total_blocks=17,retained_obligations_source='r777/interior_quadratic.json',literal_N=old['literal_N'],gap_barrier_retained=old['gap_barrier_retained'],both_original_equations_retained=True,both_anchored_errors_retained=True,both_actual_roots_same_W_required=True,universal_prefix_validity_verified=False,physical_realization_verified=False,fresh_supplier_to_current_Lean_linkage_verified=False,actual_root_existence_and_window_membership_verified=False,full_three_moment_box_optimality_claimed=False,original_pair_excluded=False,Lean_acceptance_claimed=False,verified_milestone_delta=0,shift61_used=False,**phy)
    result.update(checks=dict(COUNTS),total_checks=sum(COUNTS.values()),physical_checks=dict(prior.COUNTS),physical_check_count=sum(prior.COUNTS.values()))
    (HERE/'outer_ray.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'PHYSICAL',result['physical_check_count'],'TARGET',result['requested_band_certified'])
    for k in ('incremental_gains','center','radius','radius_saving_percent','conditional_target_band'):
        v=result[k];print(k,v if k=='conditional_target_band' else [arb(x).str(40) for x in v] if isinstance(v,list) else arb(v).str(40))
    for r in phy['anchor_rows']:print('ANCHOR',r['v'],arb(r['lower']).str(35),arb(r['upper']).str(35))
if __name__=='__main__':main()
