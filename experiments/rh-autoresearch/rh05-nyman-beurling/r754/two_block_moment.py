"""Two exact original-prefix blocks and complete global Bernoulli continuation.

Requires Python >=3.12 and python-flint. Universal prefix bounds and physical
suppliers remain hypotheses. No Lean acceptance or original-pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import gcd
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def load(name,p):
    s=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(s);s.loader.exec_module(m)
    return m
prior=load('block753','r753/block_moment.py')
moments,weight,variation=prior.moments,prior.weight,prior.variation
aa,st,outward=prior.aa,prior.st,prior.outward

def controls():
    for S in range(2,15):
      for A in range(1,S):
       if gcd(A,S)!=1:continue
       for N in [0,1,S-1,S,2*S+1]:
        X,Z,V,_,R,W=moments(A,S,N)
        rs=[n*A%S for n in range(1,N+1)]
        us=[Q(r*r,S*S)-Q(r,S)+Q(1,6)-Q(1,6*S*S) for r in rs]
        ck(R==[sum(r**j for r in rs) for j in range(4)],'original_unweighted_residue_powers')
        ck(W==[sum(n*r**j for n,r in enumerate(rs,1)) for j in range(3)],'original_weighted_residue_powers')
        ck(X==sum(us,Q(0)) and V==sum((n*u for n,u in enumerate(us,1)),Q(0)),
           'literal_original_X_and_V_direct')
    for K in range(1,9):
      for L in range(K+1,K+5):
       for J in range(L+1,L+5):
        m,c,D=variation(K,L);n,e,F=variation(L,J)
        ck(D==sum((abs(weight(i)-c) for i in range(K+1,L+1)),Q(0)),
           'first_median_absolute_variation_all_parities')
        ck(F==sum((abs(weight(i)-e) for i in range(L+1,J+1)),Q(0)),
           'second_median_absolute_variation_all_parities')
        ck(D+F+Q(1,(J+1)**2)<=D+Q(1,(L+1)**2),
           'two_block_centered_radius_no_larger')
    for J in range(4,11):
      K,L=1,3
      _,c,D=variation(K,L);_,e,F=variation(L,J)
      for v in product([-1,1],repeat=J):
        X=[Q(0)]+list(map(Q,v));u=[X[i]-X[i-1] for i in range(1,J+1)]
        V=[Q(0)]
        for i,t in enumerate(u,1):V.append(V[-1]+i*t)
        s=(L+1)*X[L]-(K+1)*X[K]-(V[L]-V[K])
        t=(J+1)*X[J]-(L+1)*X[L]-(V[J]-V[L])
        ck(s==sum(X[K+1:L+1],Q(0)) and t==sum(X[L+1:J+1],Q(0)),
           'two_original_prefix_block_identities')
        z=sum((u[i-1]/i**2 for i in range(K+1,J+1)),Q(0))
        main=-X[K]/(K+1)**2+X[J]/(J+1)**2+c*s+e*t
        ck(abs(z-main)<=D+F,'two_block_both_Abel_endpoints_adversarial_prefixes')
    fixtures=[];ctx.prec=512
    for A,S in [(1,3),(2,5),(3,7),(5,11),(7,16)]:
      Xs=[Q(0)];Zs=[Q(0)]
      for n in range(1,4*S+1):
        t=Q(n*A%S,S)
        Xs.append(Xs[-1]+t*t-t+Q(1,6)-Q(1,6*S*S))
        Zs.append(Zs[-1]+t**3-Q(3,2)*t*t+t/2)
      g2=max(map(abs,Xs));g3=max(map(abs,Zs))
      for K in [1,2,S]:
        L,J,B=2*K,4*K,4*S
        x,zk,v,*_=moments(A,S,K);xl,_,vl,*_=moments(A,S,L);xj,_,vj,*_=moments(A,S,J)
        s=(L+1)*xl-(K+1)*x-(vl-v);block2=(J+1)*xj-(L+1)*xl-(vj-vl)
        ck(s==sum(Xs[K+1:L+1],Q(0)) and block2==sum(Xs[L+1:J+1],Q(0)),
           'periodic_fixture_original_blocks')
        _,c,D=variation(K,L);_,e,F=variation(L,J)
        for a in [Q(-2,3),Q(0),Q(5,7)]:
          center=-x/(K+1)**2+a*zk/(3*(K+1)**3)+c*s+e*block2
          radius=Q(1,6*S*S*K)+g2*(D+F+Q(1,(J+1)**2))+abs(a)*g3/(3*(K+1)**3)
          actual=arb(0)
          for j in range(1,S+1):
            phase=Q((K+j)*A%S,S);b=phase*phase-phase+Q(1,6);z=phase**3-Q(3,2)*phase*phase+phase/2
            actual+=aa(b)*arb(2).zeta(aa(Q(K+j,S)))/S**2
            actual-=aa(a*z/3)*arb(3).zeta(aa(Q(K+j,S)))/S**3
          ck(abs(actual-aa(center))<aa(radius),'complete_infinite_two_block_Hurwitz_tail')
          fixtures.append({'A':A,'S':S,'K':K,'a':str(a),'center':str(center),'radius':str(radius),'actual':st(actual,90)})
    return fixtures

def main():
    fixtures=controls();ctx.prec=60000
    inp,old=rd('r519/input.json'),rd('r753/block_moment.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    for p,h in old['dependency_sha256'].items():ck(sha(ROOT/p)==h,'unchanged_inherited_mathematical_inputs')
    A,S,K,L,J,B=int(inp['A']),int(inp['S']),2**496,2**497,2**498,2**512
    theta,mu=Q(A,S),Q(1,6*S*S);a=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(gcd(A,S)==1 and yc%1==theta and 1<K<L<J<B<S,'literal_original_phase_and_cutoffs')
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,'literal_physical_coefficient')
    values={};depths={}
    for label,N in [('K',K),('L',L),('J',J)]:
        X,Z,V,d,*_=moments(A,S,N);values.update({f'X_{label}':X,f'Z_{label}':Z,f'V_{label}':V});depths[label]=d
        for offset in [1,2,7]:
            xx,zz,vv,*_=moments(A,S,N+offset)
            us=[];zs=[]
            for n in range(N+1,N+offset+1):
                t=Q(n*A%S,S);us.append(t*t-t+Q(1,6)-mu);zs.append(t**3-Q(3,2)*t*t+t/2)
            ck(xx-X==sum(us,Q(0)) and zz-Z==sum(zs,Q(0)) and vv-V==sum((n*u for n,u in zip(range(N+1,N+offset+1),us,strict=True)),Q(0)),
               'huge_original_short_block_direct_endpoint_checks')
    for k,v in old['moments_exact'].items():
        if k in values:ck(values[k]==Q(v),'exact_prior_original_moments_reproduced')
    XK,ZK,VK,XL,VL,XJ,VJ=[values[k] for k in ['X_K','Z_K','V_K','X_L','V_L','X_J','V_J']]
    s=(L+1)*XL-(K+1)*XK-(VL-VK);t=(J+1)*XJ-(L+1)*XL-(VJ-VL)
    values.update(S_KL=s,S_LJ=t)
    ck(s==Q(old['moments_exact']['S_KL']),'retained_first_block_exact')
    budget=load('budget754','r563/denominator_discrepancy.py')
    local,glob=budget.budget(theta,B),budget.budget(theta,S-1)
    for key,obj in [('local_budget',local),('global_budget',glob)]:
        ck(all(Q(old[key][k])==v for k,v in obj.items()),'same_universal_original_prefix_budget_values')
    C2,C3,g2,g3=local['C2'],local['C3'],glob['C2'],glob['C3']
    ck(max(abs(values['X_'+q]) for q in ['K','L','J'])<=C2 and max(abs(values['Z_'+q]) for q in ['K','L','J'])<=C3,'original_endpoint_values_in_budget')
    m,c,D=variation(K,L);n,e,F=variation(L,J)
    ck((m,c,D)==(int(old['median_index']),Q(old['median_weight_exact']),Q(old['absolute_variation_exact'])),'first_block_weight_variation_unchanged')
    p3=abs(a)/3*(C3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)
    priorcenter=-XK/(K+1)**2+a*ZK/(3*(K+1)**3)+c*s
    priorrad=mu/K+C2*(D+Q(1,(L+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2+p3
    ck(priorcenter==Q(old['intersection_center_exact']) and priorrad==Q(old['intersection_radius_exact']),'prior_complete_signed_interval_exact')
    newcenter=priorcenter+e*t
    newrad=mu/K+C2*(D+F+Q(1,(J+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2+p3
    ck(0<newrad<priorrad and abs(t)<C2*(J-L),'new_complete_cap_and_actual_prefix_mean')
    low=max(priorcenter-priorrad,newcenter-newrad);high=min(priorcenter+priorrad,newcenter+newrad)
    ck(low<high,'exact_intersection_nonempty')
    center,radius=(low+high)/2,(high-low)/2
    ck(center==newcenter and radius==newrad,'whole_two_block_interval_inside_prior')
    ck(abs(center)<radius,'complete_global_tail_sign_unresolved')
    ck(priorrad-newrad==C2*(Q(1,(L+1)**2)-F-Q(1,(J+1)**2)),'exact_complete_radius_saving')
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
    anchors=['61/120','1021/2000','511/1000','127/250','509/1000','1017/2000','1271/2500','2543/5000','5103/10000','51/100','51/101','103/202','102/199','10209/20000','319/625']
    for v in map(Q,anchors):
        pt=x(v);dsq=pt-x0;ds=aa(dsq);wc=sc+Y*aa(pt-yc)
        ck(dsq==(1-v)/((DD*v+E)*(DD+E))>0,'exact_full_denominator_displacement')
        ck(0<ds<arb(1)/2 and -1<wc<1,'anchor_same_original_convex_window')
        om=ds*(arb(3)/2-ds.log());lo=val.lower()+mlo*ds-om-eps;hi=val.upper()+mhi*ds+om+eps
        if v==Q(61,120):ck(lo>0,'requested_lower_uniform_positive')
        if v==Q(1021,2000):ck(hi<0,'requested_upper_uniform_negative')
        arg=(1000*pt+1)/(2001*pt+2)
        ck(pt.denominator==DD*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),'window_coordinate':st(wc),'physical_displacement':st(ds),'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator),'global_residual_only_best_upper':st((hi-2*aa(radius)).lower())})
    positives=[Q(r['v']) for r in rows if arb(r['uniform_right_lower'])>0];negatives=[Q(r['v']) for r in rows if arb(r['uniform_left_upper'])<0]
    band=[max(positives),min(negatives)]
    deps=['r519/input.json','r535/centered_tail.py','r563/denominator_discrepancy.py','r753/block_moment.py','r753/block_moment.json','r751/right128.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional two original-prefix blocks; complete infinite continuation; zero log-grid acquisition','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'source_read_snapshot':'c9039a84b1ed33fe769894385b157748e635f2c2','prior_source_read_snapshot':old['trureturing_input_commit'],'fresh_supplier_to_current_Lean_linkage_verified':False,'cutoff_bits':{'K':496,'L':497,'J':498,'B':512},'new_log_grid_nodes':0,'moments_exact':{k:str(v) for k,v in values.items()},'Euclidean_depths':depths,'blocks':[{'a':str(K),'b':str(L),'median':str(m),'weight':str(c),'variation':str(D)},{'a':str(L),'b':str(J),'median':str(n),'weight':str(e),'variation':str(F)}],'local_budget':{k:str(v) for k,v in local.items()},'global_budget':{k:str(v) for k,v in glob.items()},'prior_center_exact':str(priorcenter),'prior_radius_exact':str(priorrad),'two_block_center_exact':str(newcenter),'two_block_radius_exact':str(newrad),'intersection_bounds_exact':list(map(str,[low,high])),'intersection_center_exact':str(center),'intersection_radius_exact':str(radius),'intersection_center':st(aa(center),650),'intersection_radius':st(aa(radius),650),'radius_ratio_to_previous':st(aa(radius/priorrad)),'second_block_prefix_average':st(aa(t/(J-L)),650),'all_twenty_original_components':old['all_twenty_original_components'],'all_retained_centers':heads,'all_retained_radii':radii,'replaced_slots':{'head':hs,'composite_radius':rs},'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,'conditional_target_band':['61/120','1021/2000'],'conditional_target_gap_upper':str(Q(1021,2000)-Q(61,120)),'strongest_tested_conditional_band':list(map(str,band)),'strongest_tested_conditional_gap_upper':str(band[1]-band[0]),'literal_N':base['literal_N'],'gap_barrier_retained':base['gap_barrier_retained'],'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'both_anchored_errors_retained':True,'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,'small_complete_tail_fixtures':fixtures,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'two_block_moment.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'CENTER',st(aa(center),35),'RADIUS',st(aa(radius),35),'RATIO',st(aa(radius/priorrad),35),flush=True)
    print('XJ',st(aa(XJ),40),'VJ',st(aa(VJ),40),'BLOCK_AVERAGE',st(aa(t/(J-L)),40),flush=True)
    print('F',*[arb(v).str(35) for v in out['complete_parent_level_bounds']],'BAND',list(map(str,band)),flush=True)
    for r in rows:print(r['v'],arb(r['uniform_right_lower']).str(24),arb(r['uniform_left_upper']).str(24),flush=True)

if __name__=='__main__':main()
