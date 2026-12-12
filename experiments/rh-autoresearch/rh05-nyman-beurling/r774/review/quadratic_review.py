"""Independent degree-five original moments and right-endpoint quadratic certificate.

Reads prior sealed scientific material only, never the concurrent r774 producer.
Universal prefix bounds, physical suppliers, and same-window actual-root premises
remain unverified; finite checks imply neither Lean acceptance nor pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from itertools import product
from math import comb,gcd
from pathlib import Path
import hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
C=Counter();READS=set();MEMO={}
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name,p):
    READS.add(p);sp=spec_from_file_location(name,ROOT/p);m=module_from_spec(sp);sp.loader.exec_module(m);return m
def rd(p):READS.add(p);return json.loads((ROOT/p).read_text())
def aa(q):q=Q(q);return arb(q.numerator)/q.denominator
lp=load('independent_lp765','r765/review/two_moment_review.py')
FAUL=[{1:Q(1)},{2:Q(1,2),1:Q(-1,2)},{3:Q(1,3),2:Q(-1,2),1:Q(1,6)},
 {4:Q(1,4),3:Q(-1,2),2:Q(1,4)},
 {5:Q(1,5),4:Q(-1,2),3:Q(1,3),1:Q(-1,30)},
 {6:Q(1,6),5:Q(-1,2),4:Q(5,12),2:Q(-1,12)}]
def ps(p,n):return sum((c*n**d for d,c in FAUL[p].items()),Q(0))
def rule(key):
    p,r,n,a,b,m=key
    assert p+r<=5
    if not n:return Q(0),[]
    if not r:return ps(p,n),[]
    qa,a0=divmod(a,m);qb,b0=divmod(b,m)
    if qa or qb:
        deps=[]
        for j in range(r+1):
            for ell in range(r-j+1):
                w=r-j-ell;coef=comb(r,j)*comb(r-j,ell)*qa**ell*qb**w
                if coef:deps.append((Q(coef),(p+ell,j,n,a0,b0,m)))
        return Q(0),deps
    if not a:return Q(0),[]
    y=(a*(n-1)+b)//m
    if not y:return Q(0),[]
    deps=[]
    for i in range(r):
        for d,c in FAUL[p].items():deps.append((-comb(r,i)*c,(i,d,y,m,m+a-1-b,a)))
    return ps(p,n)*y**r,deps

def fm(p,r,n,a,b,m):
    root=(p,r,n,a,b,m);stack=[(root,None)]
    while stack:
        key,saved=stack[-1]
        if key in MEMO:stack.pop();continue
        if saved is None:const,deps=rule(key);stack[-1]=(key,(const,deps))
        else:const,deps=saved
        missing=next((child for coef,child in deps if child not in MEMO),None)
        if missing is not None:stack.append((missing,None));continue
        MEMO[key]=const+sum((coef*MEMO[child] for coef,child in deps),Q(0));stack.pop()
    return MEMO[root]

def weighted_residue(A,S,N,degree,power):
    ans=Q(0)
    for nf in range(degree+1):
        for ni in range(degree-nf+1):
            nc=degree-nf-ni;c=comb(degree,nf)*comb(degree-nf,ni)*(-S)**nf*A**(ni+nc)
            for u in range(power+1):ans+=c*comb(power,u)*fm(ni+u,nf,N,A,A,S)
    ck(ans.denominator==1,'weighted_residue_is_integer')
    return ans

def original(A,S,N):
    vals={}
    for p,key in enumerate(('X','V','W','R')):
        r1=weighted_residue(A,S,N,1,p);r2=weighted_residue(A,S,N,2,p)
        sm=N if p==0 else ps(p,N+1)
        vals[key]=r2/S**2-r1/S+sm*(Q(1,6)-Q(1,6*S*S))
    powers=[weighted_residue(A,S,N,d,0) for d in (1,2,3)]
    vals['Z']=powers[2]/S**3-Q(3,2)*powers[1]/S**2+powers[0]/(2*S)
    return vals

def direct(A,S,N):
    got={k:Q(0) for k in ('X','Z','V','W','R')}
    for n in range(1,N+1):
        x=Q(n*A%S,S);u=x*x-x+Q(1,6)-Q(1,6*S*S)
        got['X']+=u;got['V']+=n*u;got['W']+=n*n*u;got['R']+=n**3*u
        got['Z']+=x**3-Q(3,2)*x*x+x/2
    return got

def second_prefix(a,b,left,right):
    return (b*(b+1)*(2*b+1)*right['X']-a*(a+1)*(2*a+1)*left['X']-2*(right['R']-left['R'])+3*(right['W']-left['W'])-(right['V']-left['V']))/6

def rec_second(r,rec):
    kind=rec['kind']
    if kind=='zero':return Q(0)
    if kind=='one':return ps(2,r)
    if kind=='single':return Q(0)
    p=rec['j'];q=p+rec['m']+1
    return ps(2,q)-ps(2,p+1)+p*p*rec['alpha']+q*q*rec['beta']

def cert(a,r,t,z,m2):
    rec=lp.candidates(r,t,z)[0];old=lp.candidate_cost(a,r,rec);uold=rec_second(r,rec)
    ck(m2>=uold,'second_moment_not_below_convex_order_minimum')
    if rec['kind']!='block':return old,Q(0),None
    p=rec['j'];q=p+rec['m']+1;B=r-1
    if q==B:return old,Q(0),None
    d=lambda i:lp.d(a+1+i)
    h=(d(q)-d(p))/(q-p)
    gamma=(d(B)-d(p)-(B-p)*h)/((B-p)*(B-q))
    ck(gamma>0,'right_endpoint_quadratic_coefficient_positive')
    gain=gamma*(m2-uold)
    return old+gain,gain,{'p':str(p),'q':str(q),'B':str(B),'alpha':str(rec['alpha']),'beta':str(rec['beta']),'gamma':str(gamma),'old_second':str(uold),'actual_second':str(m2),'second_gap':str(m2-uold),'gain':str(gain),'old_min':str(old)}

def controls():
    for p in range(6):
      for n in range(18):ck(ps(p,n)==sum((Q(i**p) for i in range(n)),Q(0)),'power_sums_through_degree_five')
    for N,S,A,B in product(range(7),range(1,8),(-2,0,1,3,13),(-1,0,3,15)):
      for p in range(6):
       for q in range(6-p):
        ck(fm(p,q,N,A,B,S)==sum((Q(i**p*((A*i+B)//S)**q) for i in range(N)),Q(0)),'all_21_degree_five_floor_moments_direct')
    for S in range(2,12):
      for A in range(1,S):
       if gcd(A,S)!=1:continue
       for N in (0,1,S-1,S,S+2,2*S):ck(original(A,S,N)==direct(A,S,N),'all_five_original_observations_direct')
    for a in (0,3,2**496):
      for r in range(1,7):
       for us in product((-2,1),repeat=r):
        left={k:Q(0) for k in ('X','V','W','R')};left['X']=Q(7,3);right=left.copy();actual=Q(0)
        for n,u in zip(range(a+1,a+r+1),us,strict=True):
            right['X']+=u;right['V']+=n*u;right['W']+=n*n*u;right['R']+=n**3*u;actual+=n*n*right['X']
        ck(second_prefix(a,a+r,left,right)==actual,'second_prefix_identity_nonzero_inherited_prefix')
    cases=0;degenerate=0
    for a in (0,3):
     for r in range(1,7):
      for ys in product((Q(0),Q(1,2),Q(1)),repeat=r):
        t=sum(ys,Q(0));z=sum((i*y for i,y in enumerate(ys)),Q(0));u=sum((i*i*y for i,y in enumerate(ys)),Q(0))
        new,gain,row=cert(a,r,t,z,u);actual=sum((lp.d(a+1+i)*y for i,y in enumerate(ys)),Q(0))
        ck(new<=actual,'quadratic_certificate_bounds_actual_box_profile')
        if row is None:degenerate+=1;continue
        p,q,B=map(lambda k:int(row[k]),('p','q','B'));rec=lp.candidates(r,t,z)[0];oldys=lp.materialize(r,rec);d=lambda i:lp.d(a+1+i)
        h=(d(q)-d(p))/(q-p);gamma=Q(row['gamma'])
        for i in range(r):
            res=d(i)-d(p)-(i-p)*h-gamma*(i-p)*(i-q)
            expect=-1 if p<i<q else 1
            ck(expect*res>=0,'all_index_quadratic_support_signs')
            ck(res*oldys[i]==min(Q(0),res),'old_chord_profile_attains_quadratic_site_dual')
        dual=d(p)*t+h*(z-p*t)+gamma*(u-(p+q)*z+p*q*t)
        dual+=sum((min(Q(0),d(i)-d(p)-(i-p)*h-gamma*(i-p)*(i-q)) for i in range(r)),Q(0))
        ck(dual==new,'quadratic_dual_equals_old_value_plus_second_gap')
        cases+=1
    return {'nondegenerate_profile_cases':cases,'degenerate_profile_cases':degenerate}

def main():
    started=time.monotonic();finite=controls();MEMO.clear();ctx.prec=20000
    inp=rd('r519/input.json');old=rd('r770/review/subdivision_review.json');producerold=rd('r770/subdivide_7k2.json')
    A,S=int(inp['A']),int(inp['S']);cuts=list(map(int,old['cutoffs']));K=2**496
    ck(len(cuts)==18 and cuts[0]==K and cuts[-1]==32*K,'same_eighteen_cutoffs')
    observations={}
    for n in cuts:
        MEMO.clear();observations[n]=original(A,S,n)
        ck(all(observations[n][k]==Q(old['original_moments'][str(n)][k]) for k in ('X','Z','V','W')),'all_four_previous_observations_reacquired')
        # Bidirectional controls test the newly acquired cubic increment prefix.
        for step in (-1,1):
            MEMO.clear();near=original(A,S,n+step);low,high=sorted((n,n+step));point=high
            f=Q(point*A%S,S);u=f*f-f+Q(1,6)-Q(1,6*S*S)
            ck(near['R']-observations[n]['R']==step*point**3*u,'huge_original_R_bidirectional_single_step')
        print('REVIEW_ACQUIRED',len(observations),'OF18',flush=True)
    cap=Q(producerold['local_budget']['C2']);blockrows=[]
    for oldb in old['blocks']:
        a,b=int(oldb['a']),int(oldb['b']);r=b-a;left,right=observations[a],observations[b]
        U=second_prefix(a,b,left,right);s0=Q(oldb['S']);s1=Q(oldb['T']);m2=(ps(2,r)+(U-2*(a+1)*s1+(a+1)**2*s0)/cap)/2
        blockrows.append({'a':str(a),'b':str(b),'U':str(U),'normalized_second':str(m2)})
    rows=[];gains={k:Q(0) for k in ('minimum','maximum')}
    for a,b in ((3*K,7*K//2),(7*K//2,4*K)):
        block=next(v for v in old['blocks'] if int(v['a'])==a and int(v['b'])==b);stats=next(v for v in blockrows if int(v['a'])==a and int(v['b'])==b);r=b-a;t,z=Q(block['t']),Q(block['z']);m2=Q(stats['normalized_second'])
        for kind in ('minimum','maximum'):
            tt,zz,uu=(t,z,m2) if kind=='minimum' else (r-t,Q(r*(r-1),2)-z,ps(2,r)-m2)
            new,gain,record=cert(a,r,tt,zz,uu);ck(record is not None and gain>0,'both_original_children_both_extrema_strict_positive_gain')
            scaled=2*cap*gain;gains[kind]+=scaled
            rows.append({'a':str(a),'b':str(b),'kind':kind,'scaled_gain':str(scaled),'scaled_gain_ball':aa(scaled).str(50),'certificate':record})
    before=list(map(Q,old['intersection']));interval=[before[0]+gains['minimum'],before[1]-gains['maximum']]
    ck(before[0]<interval[0]<interval[1]<before[1],'complete_existing_interval_strictly_narrows')
    ck(interval[0]<0<interval[1],'complete_tail_still_contains_zero')
    oldradius=(before[1]-before[0])/2;radius=(interval[1]-interval[0])/2
    result={'scope':__doc__,'no_r774_producer_read_before_sealing':True,'source_sha256':sha(Path(__file__)),'finite_controls':finite,'observations':{str(n):{k:str(v) for k,v in rec.items()} for n,rec in observations.items()},'cutoffs':list(map(str,cuts)),'blocks':blockrows,'certificate_rows':rows,'gains':{k:str(v) for k,v in gains.items()},'gain_balls':{k:aa(v).str(50) for k,v in gains.items()},'old_interval':list(map(str,before)),'interval':list(map(str,interval)),'radius_exact':str(radius),'radius_ball':aa(radius).str(50),'saving_percent':aa(100*(oldradius-radius)/oldradius).str(50),'center_exact':str(sum(interval)/2),'center_ball':aa(sum(interval)/2).str(50),'checks':dict(C),'lp_checks':dict(lp.C),'total_checks':sum(C.values())+sum(lp.C.values()),'elapsed_seconds':time.monotonic()-started,'dependency_sha256':{p:sha(ROOT/p) for p in sorted(READS)},'Lean_acceptance_claimed':False,'universal_prefix_bounds_verified':False,'original_pair_excluded':False,'same_window_actual_root_membership_verified':False,'new_cutoffs':0,'new_log_grid_nodes':0}
    dest=HERE/'quadratic_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print('REVIEW_SEALED',result['total_checks'],'checks; gains',result['gain_balls'],'saving',result['saving_percent'],flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
if __name__=='__main__':main()
