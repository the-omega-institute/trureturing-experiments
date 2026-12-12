"""Interior U-split of the first original-prefix subblock with exact original-prefix moments and complete continuation.

Universal original-prefix budgets, physical suppliers and actual-root window
membership remain hypotheses. These computations are not Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from itertools import product
from math import gcd
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def load(name,p):
    s=spec_from_file_location(name,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
prior=load('four755','r755/four_block_moment.py')
moments,weight,variation=prior.moments,prior.weight,prior.variation
aa,st,outward=prior.aa,prior.st,prior.outward

def controls():
    # Separate finite identities from the unverified actual universal suppliers.
    for length in range(7,11):
      cuts=[1,2,3,4,5,6,length]
      for signs in product([-1,1],repeat=length):
        X=[Q(0)]+list(map(Q,signs));u=[Q(0)]+[X[i]-X[i-1] for i in range(1,length+1)]
        V=[Q(0)]
        for n in range(1,length+1):V.append(V[-1]+n*u[n])
        center=-X[1]/4+X[length]/(length+1)**2;radius=Q(0)
        for a,b in zip(cuts,cuts[1:]):
            _,c,D=variation(a,b);S=(b+1)*X[b]-(a+1)*X[a]-(V[b]-V[a])
            ck(S==sum(X[a+1:b+1],Q(0)),'six_disjoint_original_prefix_blocks')
            center+=c*S;radius+=D
        actual=sum((u[n]/n**2 for n in range(2,length+1)),Q(0))
        ck(abs(actual-center)<=radius,'six_blocks_both_finite_Abel_endpoints_adversarial')
    for a in range(1,12):
      for b in range(a+2,a+10):
        for t in range(a+1,b):
            _,c,D=variation(a,b);_,e,E=variation(a,t);_,f,F=variation(t,b)
            ck(D==sum((abs(weight(n)-c) for n in range(a+1,b+1)),Q(0)),'literal_median_all_parities')
            ck(E+F<=D,'subdivision_does_not_increase_unconditioned_radius')
    ctx.prec=512
    for A,S in [(1,3),(2,5),(3,7),(5,11),(7,16)]:
        mu=Q(1,6*S*S);xs=[Q(0)];zs=[Q(0)]
        for n in range(1,S+1):
            z=Q(n*A%S,S);xs.append(xs[-1]+z*z-z+Q(1,6)-mu);zs.append(zs[-1]+z**3-Q(3,2)*z*z+z/2)
        ck(xs[-1]==zs[-1]==0,'complete_period_zero_centered_means')
        g2,g3=max(map(abs,xs)),max(map(abs,zs))
        for K in [2,4,6]:
          cuts=[K,5*K//4,3*K//2,2*K,4*K,8*K,16*K]
          cuts=sorted(set(cuts))
          vals=[moments(A,S,N) for N in cuts];Dsum=Q(0);csum=Q(0)
          for i,(a,b) in enumerate(zip(cuts,cuts[1:]),1):
            _,c,D=variation(a,b);xa,_,va,*_=vals[i-1];xb,_,vb,*_=vals[i]
            csum+=c*((b+1)*xb-(a+1)*xa-(vb-va));Dsum+=D
            for coeff in [Q(-2,3),Q(0),Q(5,7)]:
                x,z,*_=vals[0]
                center=-x/(K+1)**2+coeff*z/(3*(K+1)**3)+csum
                radius=mu/K+g2*(Dsum+Q(1,(b+1)**2))+abs(coeff)*g3/(3*(K+1)**3)
                actual=arb(0)
                for j in range(1,S+1):
                    t=Q((K+j)*A%S,S);b2=t*t-t+Q(1,6);b3=t**3-Q(3,2)*t*t+t/2
                    actual+=aa(b2)*arb(2).zeta(aa(Q(K+j,S)))/S**2-aa(coeff*b3/3)*arb(3).zeta(aa(Q(K+j,S)))/S**3
                ck(abs(actual-aa(center))<aa(radius),'complete_infinite_split_Hurwitz_tail')
    return []

def main():
    fixtures=controls();ctx.prec=60000
    inp,old=rd('r519/input.json'),rd('r756/split_block_moment.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    for p,h in old['dependency_sha256'].items():ck(sha(ROOT/p)==h,'unchanged_inherited_mathematical_inputs')
    A,S=int(inp['A']),int(inp['S']);K,L,J,M,P,B=[2**n for n in [496,497,498,499,500,512]];T=3*K//2;U=5*K//4
    theta,mu=Q(A,S),Q(1,6*S*S);a=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(gcd(A,S)==1 and yc%1==theta and 1<K<U<T<L<J<M<P<B<S,'literal_original_phase_and_cutoffs')
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,'literal_physical_coefficient')
    values={};depths={};labels=['K','U','T','L','J','M','P'];cuts=[K,U,T,L,J,M,P]
    for label,N in zip(labels,cuts,strict=True):
        X,Z,V,d,*_=moments(A,S,N);values.update({f'X_{label}':X,f'Z_{label}':Z,f'V_{label}':V});depths[label]=d
        for offset in [1,2,7]:
            xx,zz,vv,*_=moments(A,S,N+offset);us=[];zs=[]
            for n in range(N+1,N+offset+1):
                t=Q(n*A%S,S);us.append(t*t-t+Q(1,6)-mu);zs.append(t**3-Q(3,2)*t*t+t/2)
            ck(xx-X==sum(us,Q(0)) and zz-Z==sum(zs,Q(0)) and vv-V==sum((n*u for n,u in zip(range(N+1,N+offset+1),us,strict=True)),Q(0)),'huge_original_short_block_endpoint_checks')
    for k,v in old['moments_exact'].items():
        if k in values:ck(values[k]==Q(v),'all_prior_exact_original_moments_reproduced')
    budget=load('budget756','r563/denominator_discrepancy.py')
    local,glob=budget.budget(theta,B),budget.budget(theta,S-1)
    for key,obj in [('local_budget',local),('global_budget',glob)]:ck(all(Q(old[key][k])==v for k,v in obj.items()),'same_original_prefix_budget_values')
    C2,C3,g2,g3=local['C2'],local['C3'],glob['C2'],glob['C3']
    ck(all(abs(values['X_'+q])<=C2 and abs(values['Z_'+q])<=C3 for q in labels),'computed_original_endpoints_in_budget')
    p3=abs(a)/3*(C3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)
    fixedcenter=-values['X_K']/(K+1)**2+a*values['Z_K']/(3*(K+1)**3)
    blocks=[];intervals=[];Dsum=Q(0);csum=Q(0)
    for i,(left,right) in enumerate(zip(cuts,cuts[1:]),1):
        al,bl=labels[i-1:i+1];s=(right+1)*values['X_'+bl]-(left+1)*values['X_'+al]-(values['V_'+bl]-values['V_'+al]);values['S_'+al+bl]=s
        m,c,D=variation(left,right);Dsum+=D;csum+=c*s
        ck(abs(s)<C2*(right-left),'actual_original_prefix_block_average')
        t=fixedcenter+csum;r=mu/K+C2*(Dsum+Q(1,(right+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2+p3
        blocks.append({'a':str(left),'b':str(right),'median':str(m),'weight':str(c),'variation':str(D),'sum_exact':str(s)})
        intervals.append({'blocks':i,'center':str(t),'radius':str(r)})
    priorcenter,priorrad=Q(old['intersection_center_exact']),Q(old['intersection_radius_exact'])
    oldsum=Q(0);oldD=Q(0)
    for al,bl in [('K','T'),('T','L'),('L','J'),('J','M'),('M','P')]:
        left,right=cuts[labels.index(al)],cuts[labels.index(bl)]
        s=(right+1)*values['X_'+bl]-(left+1)*values['X_'+al]-(values['V_'+bl]-values['V_'+al])
        m,c,D=variation(left,right);oldsum+=c*s;oldD+=D
        ck(s==Q(old['moments_exact']['S_'+al+bl]),'all_prior_block_sums_reproduced')
    ck(fixedcenter+oldsum==priorcenter and mu/K+C2*(oldD+Q(1,(P+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2+p3==priorrad,'complete_prior_five_block_interval_exact')
    ck(values['S_KU']+values['S_UT']==Q(old['moments_exact']['S_KT']),'first_block_original_prefix_sum_partition')
    newcenter,newrad=Q(intervals[-1]['center']),Q(intervals[-1]['radius'])
    split_saving=C2*(variation(K,T)[2]-variation(K,U)[2]-variation(U,T)[2])
    ck(priorrad-newrad==split_saving==Q(old['next_split_radius_savings_exact'][0])>0,'forecast_radius_saving_acquired_exactly')
    low,high=max(priorcenter-priorrad,newcenter-newrad),min(priorcenter+priorrad,newcenter+newrad)
    ck(priorcenter-priorrad<newcenter-newrad<newcenter+newrad<priorcenter+priorrad,'new_complete_split_interval_nests')
    center,radius=(low+high)/2,(high-low)/2
    ck(center==newcenter and radius==newrad and abs(center)<radius,'complete_tail_sign_unresolved_and_radius_smaller')
    candidate_blocks=list(zip(labels,labels[1:],cuts,cuts[1:]))
    nextcuts=[(a+b)//2 for _,_,a,b in candidate_blocks]
    nextsavings=[C2*(variation(a,b)[2]-variation(a,t)[2]-variation(t,b)[2]) for (_,_,a,b),t in zip(candidate_blocks,nextcuts,strict=True)]
    ck(all(v>0 for v in nextsavings),'all_candidate_midpoint_radius_savings_positive')
    best=max(range(len(nextsavings)),key=nextsavings.__getitem__)
    heads,radii=old['all_retained_centers'].copy(),old['all_retained_radii'].copy()
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    ck(len(heads)==len(radii)==len(old['all_twenty_original_components'])==20,'all_twenty_original_occurrences')
    base=rd('r751/right128.json')
    fixed=sum((arb(v).upper() for v in [base['retained_two_suppliers']['increment_strip_discretization'],base['LEFT1088_remainder_retained'],base['selected_complete_remainder'],base['serialization_surcharge_retained']]),arb(0))
    ck(abs(fixed+aa(priorrad)-arb(radii[rs]))<arb('1e-470'),'prior_complete_composite_rebuilt')
    heads[hs]=outward(arb(base['signed_head'])+aa(center));radii[rs]=outward((fixed+aa(radius)).upper())
    ck(all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs),'all_other_heads_literal')
    ck(all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs),'all_other_radii_literal')
    def source(hs,rs):return sum(map(arb,hs),arb(0))+arb(0,sum((arb(t).upper() for t in rs),arb(0)).upper())
    oldsource,newsource=source(old['all_retained_centers'],old['all_retained_radii']),source(heads,radii)
    ck(oldsource.contains(newsource),'complete_signed_source_nests')
    sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0q=Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1,'original_integer_chart_numerator')
    U0=int(U0q);U1,rem=divmod(U0*q0+1,q)
    DD,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R0*DD==-1 and min(DD,E)>0,'original_decreasing_chart_full_denominators')
    def x(v):
        v=Q(v);return (P*v+R0)/(DD*v+E)
    x0=x(1);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d=aa(x0-yc);sc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_same_original_window')
    ck(sm['smooth_floor_places']==4037,'full4037_place_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    def level(src):return smooth-src+Y*d+arb(0,green)+arb(0,transport.upper())
    before,val=level(oldsource),level(newsource)
    for got,saved in zip([before.lower(),before.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'complete_prior_physical_reproduced')
    ck(before.contains(val) and val<0,'complete_physical_interval_nests')
    ck(abs((val.lower()-before.lower())-aa(priorcenter-center+priorrad-radius))<arb('4e-305') and abs((val.upper()-before.upper())-aa(priorcenter-center-priorrad+radius))<arb('4e-305'),'physical_source_subtraction_orientation')
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-mlo<eps.log(),'full_uniform_exterior_transport_debit')
    rows=[]
    anchors=['509025/1000000','50905/100000','509075/1000000','510025/1000000','51005/100000','510075/1000000','5089/10000','2551/5000','50895/100000','509/1000','50905/100000','5091/10000','5101/10000','51015/100000','5102/10000','2543/5000','319/625','5087/10000','10175/20000','1272/2500','5089/10000','509/1000','5103/10000','10205/20000','10204/20000','10203/20000','61/120','1021/2000','511/1000','127/250','509/1000','1017/2000','1271/2500','2543/5000','5103/10000','51/100','51/101','103/202','102/199','10209/20000','319/625']
    for v in dict.fromkeys(map(Q,anchors)):
        pt=x(v);dsq=pt-x0;ds=aa(dsq);wc=sc+Y*aa(pt-yc)
        ck(dsq==(1-v)/((DD*v+E)*(DD+E))>0,'exact_full_denominator_displacement')
        ck(0<ds<arb(1)/2 and -1<wc<1,'anchor_same_original_convex_window')
        om=ds*(arb(3)/2-ds.log());lo=val.lower()+mlo*ds-om-eps;hi=val.upper()+mhi*ds+om+eps
        if v==Q(509,1000):ck(lo>0,'requested_lower_uniform_positive')
        if v==Q(5101,10000):ck(hi<0,'requested_upper_uniform_negative')
        arg=(1000*pt+1)/(2001*pt+2)
        ck(pt.denominator==DD*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),'window_coordinate':st(wc),'physical_displacement':st(ds),'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator),'global_residual_only_best_upper':st((hi-2*aa(radius)).lower())})
    positives=[Q(r['v']) for r in rows if arb(r['uniform_right_lower'])>0];negatives=[Q(r['v']) for r in rows if arb(r['uniform_left_upper'])<0]
    band=[max(positives),min(negatives)]
    deps=['r519/input.json','r535/centered_tail.py','r563/denominator_discrepancy.py','r753/block_moment.py','r754/two_block_moment.py','r754/two_block_moment.json','r755/four_block_moment.py','r755/four_block_moment.json','r756/split_block_moment.py','r756/split_block_moment.json','r751/right128.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional interior U-split of original prefixes; complete infinite continuation; zero log-grid acquisition','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'source_read_snapshot':old['source_read_snapshot'],'observed_current_source_snapshot':'8a4451dc21897fc9d610982e80718ee527ef0609','fresh_supplier_to_current_Lean_linkage_verified':False,'cutoff_bits':{'K':'2^496','U':'5*2^494','T':'3*2^495','L':'2^497','J':'2^498','M':'2^499','P':'2^500','B':'2^512'},'new_log_grid_nodes':0,'moments_exact':{k:str(v) for k,v in values.items()},'Euclidean_depths':depths,'blocks':blocks,'local_budget':{k:str(v) for k,v in local.items()},'global_budget':{k:str(v) for k,v in glob.items()},'complete_intervals':intervals,'prior_center_exact':str(priorcenter),'prior_radius_exact':str(priorrad),'intersection_bounds_exact':list(map(str,[low,high])),'intersection_center_exact':str(center),'intersection_radius_exact':str(radius),'intersection_center':st(aa(center),650),'intersection_radius':st(aa(radius),650),'radius_ratio_to_previous':st(aa(radius/priorrad)),'split_radius_saving_exact':str(split_saving),'split_radius_saving':st(aa(split_saving)),'all_twenty_original_components':old['all_twenty_original_components'],'all_retained_centers':heads,'all_retained_radii':radii,'replaced_slots':{'head':hs,'composite_radius':rs},'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,'conditional_target_band':['509/1000','5101/10000'],'conditional_target_gap_upper':str(Q(5101,10000)-Q(509,1000)),'strongest_tested_conditional_band':list(map(str,band)),'strongest_tested_conditional_gap_upper':str(band[1]-band[0]),'literal_N':base['literal_N'],'gap_barrier_retained':base['gap_barrier_retained'],'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'both_anchored_errors_retained':True,'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,'inherited_small_complete_tail_fixtures_reference':'r754/two_block_moment.json','next_split_cutoffs':list(map(str,nextcuts)),'next_split_radius_savings_exact':list(map(str,nextsavings)),'next_split_radius_savings':list(map(lambda z:st(aa(z)),nextsavings)),'next_split_data_acquired':False,'next_split_block_labels':[[a,b] for a,b,_,_ in candidate_blocks],'largest_next_radius_saving_index':best,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'u_split_moment.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'CENTER',st(aa(center),35),'RADIUS',st(aa(radius),35),'RATIO',st(aa(radius/priorrad),35),flush=True)
    for q in ['U']:print(q,'X',st(aa(values['X_'+q]),40),'V',st(aa(values['V_'+q]),40),flush=True)
    print('F',*[arb(v).str(35) for v in out['complete_parent_level_bounds']],'BAND',list(map(str,band)),flush=True)
    print('BEST_NEXT',candidate_blocks[best][:2],nextcuts[best],flush=True)
    print('SPLIT_SAVING',st(aa(split_saving),40),'NEXT_SAVINGS',*[st(aa(z),40) for z in nextsavings],flush=True)
    for r in rows:print(r['v'],arb(r['uniform_right_lower']).str(24),arb(r['uniform_left_upper']).str(24),flush=True)
if __name__=='__main__':main()
