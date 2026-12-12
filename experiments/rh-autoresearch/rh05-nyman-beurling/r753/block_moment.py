"""Exact original-prefix block moment and complete global Bernoulli-tail cap.

The universal prefix budgets and the complete physical/analytic suppliers are
hypotheses. Exact finite computations and directed intervals are not Lean proofs.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import comb, gcd
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def load(name,p):
    spec=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(spec);spec.loader.exec_module(m)
    return m
def aa(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=220):return v.str(n,more=True)
def outward(v,n=650):
    for i in range(10):
        s=st(v,n)
        if arb(s).contains(v):return s
        v+=arb(0,max(v.rad(),abs(v.mid())*arb(10)**(3-n)).upper()*2**i)
    raise ArithmeticError('outward serialization')
mom=load('mom753','r535/centered_tail.py')
def moments(A,S,N):
    """Original n=1,...,N; V_N=sum n*(B2({nA/S})-mu)."""
    M,depth=mom.floor_moments(N,A,A,S)
    def residue(j,weight):
        return sum(comb(j,i)*(-S)**i*A**(j-i)*
                   sum(comb(j-i+weight,l)*M[l,i]
                       for l in range(j-i+weight+1)) for i in range(j+1))
    R=[residue(j,0) for j in range(4)]
    W=[residue(j,1) for j in range(3)]
    mu=Q(1,6*S*S)
    X=Q(R[2],S*S)-Q(R[1],S)+N*(Q(1,6)-mu)
    Z=Q(R[3],S**3)-Q(3*R[2],2*S*S)+Q(R[1],2*S)
    V=Q(W[2],S*S)-Q(W[1],S)+Q(N*(N+1),2)*(Q(1,6)-mu)
    return X,Z,V,depth,R,W

def weight(n):return Q(1,n*n)-Q(1,(n+1)**2)
def variation(K,L):
    m=(K+1+L)//2;c=weight(m)
    D=Q(1,(K+1)**2)+Q(1,(L+1)**2)-Q(2,(m+1)**2)+(L+K-2*m)*c
    return m,c,D

def controls():
    for S in range(2,17):
      for A in range(1,S):
       if gcd(A,S)!=1:continue
       for N in [0,1,S-1,S,S+2,2*S+1]:
        X,Z,V,_,R,W=moments(A,S,N)
        rs=[n*A%S for n in range(1,N+1)]
        b=[Q(r*r,S*S)-Q(r,S)+Q(1,6)-Q(1,6*S*S) for r in rs]
        z=[Q(r**3,S**3)-Q(3*r*r,2*S*S)+Q(r,2*S) for r in rs]
        ck(R==[sum(r**j for r in rs) for j in range(4)],'original_residue_powers')
        ck(W==[sum(n*r**j for n,r in enumerate(rs,1)) for j in range(3)],'weighted_original_residue_powers')
        ck(X==sum(b,Q(0)) and Z==sum(z,Q(0)) and V==sum((n*t for n,t in enumerate(b,1)),Q(0)),
           'original_B2_B3_and_weighted_B2_bruteforce')
        pref=[Q(0)]
        for t in b:pref.append(pref[-1]+t)
        for K in range(min(N,4)):
          L=N
          rhs=(L+1)*X-(K+1)*pref[K]-sum((n*b[n-1] for n in range(K+1,L+1)),Q(0))
          ck(rhs==sum(pref[K+1:L+1],Q(0)),'exact_sum_of_original_prefixes')
    for K in range(1,11):
      for L in range(K+1,K+13):
        m,c,D=variation(K,L)
        direct=sum((abs(weight(n)-c) for n in range(K+1,L+1)),Q(0))
        ck(D==direct>=0,'finite_median_absolute_variation_all_parities')
        ck(all(weight(n)>weight(n+1)>0 for n in range(K+1,L+1)),'positive_strictly_decreasing_weights')
        ck(all(sum((abs(weight(n)-weight(j)) for n in range(K+1,L+1)),Q(0))>=D for j in range(K+1,L+1)),
           'median_minimizes_unconditioned_absolute_variation')
    # Exhaust all sign patterns: fixed original endpoints, no shifted-prefix budget.
    for B in range(3,10):
      K,L=1,B-1;m,c,D=variation(K,L)
      for vals in product([-1,1],repeat=B):
        H=[Q(0)]+list(map(Q,vals));u=[H[n]-H[n-1] for n in range(1,B+1)]
        direct=sum((u[n-1]/n**2 for n in range(K+1,B+1)),Q(0))
        differences=sum((H[n]*weight(n) for n in range(K+1,B+1)),Q(0))
        ck(direct==-H[K]/(K+1)**2+H[B]/(B+1)**2+differences,
           'both_finite_original_Abel_endpoints')
        s=sum(H[K+1:L+1],Q(0))
        ck(abs(sum((H[n]*weight(n) for n in range(K+1,L+1)),Q(0))-c*s)<=D,
           'arbitrary_signed_original_prefix_block_cap')
    fixtures=[];ctx.prec=512
    for A,S in [(1,3),(2,5),(3,7),(5,11),(7,16)]:
      mu=Q(1,6*S*S);Xs=[Q(0)];Zs=[Q(0)]
      for n in range(1,3*S+1):
        t=Q(n*A%S,S)
        Xs.append(Xs[-1]+t*t-t+Q(1,6)-mu)
        Zs.append(Zs[-1]+t**3-Q(3,2)*t*t+t/2)
      g2=max(map(abs,Xs));g3=max(map(abs,Zs))
      for K in [1,2,S]:
        L,B=2*K,3*S
        XK,ZK,VK,*_=moments(A,S,K);XL,_,VL,*_=moments(A,S,L)
        block=(L+1)*XL-(K+1)*XK-(VL-VK)
        ck(block==sum(Xs[K+1:L+1],Q(0)),'fixture_exact_original_prefix_sum')
        m,c,D=variation(K,L)
        for a in [Q(-2,3),Q(0),Q(5,7)]:
          center=-XK/(K+1)**2+a*ZK/(3*(K+1)**3)+c*block
          rad=mu/K+g2*(D+Q(1,(L+1)**2))+abs(a)*g3/(3*(K+1)**3)
          actual=arb(0)
          for j in range(1,S+1):
            t=Q((K+j)*A%S,S);b=t*t-t+Q(1,6);z=t**3-Q(3,2)*t*t+t/2
            actual+=aa(b)*arb(2).zeta(aa(Q(K+j,S)))/S**2
            actual-=aa(a*z/3)*arb(3).zeta(aa(Q(K+j,S)))/S**3
          ck(abs(actual-aa(center))<aa(rad),'complete_infinite_Hurwitz_fixture_with_mean_and_B3')
          fixtures.append({'A':A,'S':S,'K':K,'L':L,'a':str(a),'center':str(center),'radius':str(rad),'actual':st(actual,90)})
    return fixtures

def main():
    fixtures=controls();ctx.prec=60000
    inp,old=rd('r519/input.json'),rd('r752/global_endpoint.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    for p,h in old['dependency_sha256'].items():ck(sha(ROOT/p)==h,'baseline_input_identity')
    A,S,K,L,B=int(inp['A']),int(inp['S']),2**496,2**497,2**512
    theta,mu=Q(A,S),Q(1,6*S*S);a=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(gcd(A,S)==1 and yc%1==theta and 1<K<L<B<S,'literal_original_phase_cutoffs')
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,'literal_physical_coefficient')
    XK,ZK,VK,dk,_,_=moments(A,S,K);XL,ZL,VL,dl,_,_=moments(A,S,L)
    ck(XK==Q(old['original_X_K']) and ZK==Q(old['original_Z_K']),'exact_original_K_endpoints_reproduced')
    budget=load('budget753','r563/denominator_discrepancy.py')
    local,glob=budget.budget(theta,B),budget.budget(theta,S-1)
    C2,C3,g2,g3=local['C2'],local['C3'],glob['C2'],glob['C3']
    ck(C2==Q(old['prefix_C2B']) and C3==Q(old['prefix_C3B']) and g2==Q(old['global_g2']) and g3==Q(old['global_g3']),'literal_original_budget_values')
    ck(max(abs(XK),abs(XL))<=C2 and max(abs(ZK),abs(ZL))<=C3,'actual_original_endpoints_in_budget')
    block=(L+1)*XL-(K+1)*XK-(VL-VK)
    m,c,D=variation(K,L)
    ck(L==2*K and 2*m==L+K and D==Q(1,(K+1)**2)+Q(1,(L+1)**2)-Q(2,(m+1)**2),'exact_dyadic_median_cancellation')
    p3=abs(a)/3*(C3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)
    priorcenter=-XK/(K+1)**2+a*ZK/(3*(K+1)**3)
    priorrad=mu/K+C2*(Q(1,(K+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2+p3
    newcenter=priorcenter+c*block
    newrad=mu/K+C2*(D+Q(1,(L+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2+p3
    ck(priorcenter==Q(old['signed_center_exact']) and arb(old['telescoped_complete_radius']).contains(aa(priorrad)),
       'exact_prior_complete_signed_interval_reproduced')
    ck(0<newrad<priorrad and abs(block)<C2*(L-K),'actual_block_mean_compatible_with_original_budget')
    low=max(priorcenter-priorrad,newcenter-newrad);high=min(priorcenter+priorrad,newcenter+newrad)
    ck(low<high,'nonempty_exact_intersection')
    center,radius=(low+high)/2,(high-low)/2
    ck(center-radius==low and center+radius==high,'exact_intersection_midpoint_radius')
    ck(center==newcenter and radius==newrad,'whole_new_complete_interval_inside_prior_interval')
    ck(abs(center)<radius,'complete_signed_tail_still_contains_zero')
    ck(priorcenter-priorrad<=low<high<=priorcenter+priorrad and newcenter-newrad<=low<high<=newcenter+newrad,
       'intersection_inside_both_complete_intervals')
    print('ORIGINAL_XL',st(aa(XL),35),'MEAN_PREFIX',st(aa(block/(L-K)),35),flush=True)
    print('CENTER',st(aa(center),35),'RADIUS',st(aa(radius),35),'RATIO',st(aa(radius/priorrad),35),flush=True)
    # Replace one global sub-supplier inside its original composite, never add a slot.
    heads,radii=old['all_retained_centers'].copy(),old['all_retained_radii'].copy()
    headslot=heads.index(old['global_center_added_to_RIGHT128_head'])
    radslot=radii.index(old['new_composite_radius'])
    ck(len(heads)==len(radii)==len(old['all_twenty_original_components'])==20,'all_twenty_original_occurrences')
    base=rd('r751/right128.json')
    fixed=sum((arb(v).upper() for v in [base['retained_two_suppliers']['increment_strip_discretization'],
        base['LEFT1088_remainder_retained'],base['selected_complete_remainder'],base['serialization_surcharge_retained']]),arb(0))
    ck(abs(fixed+aa(priorrad)-arb(old['new_composite_radius']))<arb('1e-470'),'prior_composite_complete_rebuild')
    heads[headslot]=outward(arb(base['signed_head'])+aa(center))
    radii[radslot]=outward((fixed+aa(radius)).upper())
    ck(all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=headslot),'all_other_signed_heads_literal_with_multiplicity')
    ck(all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=radslot),'all_other_radii_literal_with_multiplicity')
    def source(hs,rs):return sum(map(arb,hs),arb(0))+arb(0,sum((arb(t).upper() for t in rs),arb(0)).upper())
    oldsource,newsource=source(old['all_retained_centers'],old['all_retained_radii']),source(heads,radii)
    ck(oldsource.contains(newsource),'full_signed_source_nests')
    sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0q=Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1,'integer_original_chart_numerator')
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
    def level(s):return smooth-s+Y*d+arb(0,green)+arb(0,transport.upper())
    before,val=level(oldsource),level(newsource)
    for got,saved in zip([before.lower(),before.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'complete_R752_physical_reproduced')
    ck(before.contains(val) and val<0,'complete_physical_interval_nests')
    ck(abs((val.lower()-before.lower())-aa(priorcenter-center+priorrad-radius))<arb('4e-305')
       and abs((val.upper()-before.upper())-aa(priorcenter-center-priorrad+radius))<arb('4e-305'),
       'physical_subtraction_center_radius_orientation')
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-mlo<eps.log(),'complete_uniform_exterior_transport_cost')
    rows=[]
    for v in map(Q,['1013/2000','127/250','509/1000','1019/2000','51/100','511/1000','1/2','45/88','23/45','21/41','31/61','61/120','51/101','103/202','102/199']):
        pt=x(v);dsq=pt-x0;ds=aa(dsq);wc=sc+Y*aa(pt-yc)
        ck(dsq==(1-v)/((DD*v+E)*(DD+E))>0,'original_exact_full_denominator_displacement')
        ck(0<ds<arb(1)/2 and -1<wc<1,'each_anchor_same_original_convex_window')
        om=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+mlo*ds-om-eps,val.upper()+mhi*ds+om+eps
        if v==Q(127,250):ck(lo>0,'requested127over250_uniform_positive')
        if v==Q(23,45):ck(hi<0,'requested23over45_uniform_negative')
        arg=(1000*pt+1)/(2001*pt+2)
        ck(pt.denominator==DD*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
            'window_coordinate':st(wc),'physical_displacement':st(ds),'physical_denominator':str(pt.denominator),
            'Hphys_denominator':str(arg.denominator),'global_residual_only_best_upper':st((hi-2*aa(radius)).lower())})
    positives=[Q(r['v']) for r in rows if arb(r['uniform_right_lower'])>0]
    negatives=[Q(r['v']) for r in rows if arb(r['uniform_left_upper'])<0]
    band=[max(positives),min(negatives)]
    deps=['r519/input.json','r535/centered_tail.py','r563/denominator_discrepancy.py','r752/global_endpoint.json',
          'r751/right128.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional complete original-prefix block-moment refinement; no log-grid acquisition',
       'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
       'trureturing_input_commit':'28fd6de7cb680c029405110963006df35e35e3cf',
       'cutoff_bits':{'K':496,'L':497,'B':512},'new_log_grid_nodes':0,
       'moments_exact':{'X_K':str(XK),'Z_K':str(ZK),'V_K':str(VK),'X_L':str(XL),'Z_L':str(ZL),'V_L':str(VL),'S_KL':str(block)},
       'Euclidean_depths':[dk,dl], 'median_index':str(m),'median_weight_exact':str(c),'absolute_variation_exact':str(D),
       'local_budget':{k:str(v) for k,v in local.items()},'global_budget':{k:str(v) for k,v in glob.items()},
       'prior_center_exact':str(priorcenter),'prior_radius_exact':str(priorrad),
       'block_center_exact':str(newcenter),'block_radius_exact':str(newrad),
       'intersection_bounds_exact':list(map(str,[low,high])),
       'intersection_center_exact':str(center),'intersection_radius_exact':str(radius),
       'intersection_center':st(aa(center),650),'intersection_radius':st(aa(radius),650),
       'radius_ratio':st(aa(radius/priorrad)), 'block_prefix_average':st(aa(block/(L-K)),650),
       'all_twenty_original_components':old['all_twenty_original_components'],'all_retained_centers':heads,'all_retained_radii':radii,
       'replaced_slots':{'head':headslot,'composite_radius':radslot},
       'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,
       'conditional_target_band':['127/250','23/45'],'conditional_target_gap_upper':str(Q(23,45)-Q(127,250)),
       'strongest_tested_conditional_band':list(map(str,band)),'strongest_tested_conditional_gap_upper':str(band[1]-band[0]),
       'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'both_anchored_errors_retained':True,
       'literal_N':base['literal_N'],'gap_barrier_retained':base['gap_barrier_retained'],
       'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
       'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
       'small_complete_tail_fixtures':fixtures,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'block_moment.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'F',*[arb(s).str(30) for s in out['complete_parent_level_bounds']],flush=True)
    print('BAND',out['strongest_tested_conditional_band'],out['strongest_tested_conditional_gap_upper'],flush=True)
    for r in rows:print(r['v'],arb(r['uniform_right_lower']).str(24),arb(r['uniform_left_upper']).str(24),flush=True)

if __name__=='__main__':main()
