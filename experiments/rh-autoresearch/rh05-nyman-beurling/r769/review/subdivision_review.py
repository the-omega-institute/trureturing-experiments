"""Independent original 9K/4 four-moment subdivision with complete 32K continuation.

All universal prefix bounds, physical analytic suppliers and both actual original
roots in the same original window remain hypotheses. No current-round producer
source/result/note is read. Finite checks are not Lean acceptance or pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from itertools import product
from math import comb,gcd
from pathlib import Path
import hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info[:2]==(3,12)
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
old=load('independent_prior765','r765/review/thirteen_block_review.py');h=old.h
lp=load('independent_lp765','r765/review/two_moment_review.py')
FAUL=[{1:Q(1)},{2:Q(1,2),1:Q(-1,2)},{3:Q(1,3),2:Q(-1,2),1:Q(1,6)},
      {4:Q(1,4),3:Q(-1,2),2:Q(1,4)},
      {5:Q(1,5),4:Q(-1,2),3:Q(1,3),1:Q(-1,30)}]
def ps(p,n):return sum((c*n**d for d,c in FAUL[p].items()),Q(0))
def rule(key):
    p,r,n,a,b,m=key
    assert p+r<=4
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
        if saved is None:
            const,deps=rule(key);stack[-1]=(key,(const,deps))
        else:const,deps=saved
        missing=next((child for coef,child in deps if child not in MEMO),None)
        if missing is not None:stack.append((missing,None));continue
        MEMO[key]=const+sum((coef*MEMO[child] for coef,child in deps),Q(0));stack.pop()
    return MEMO[root]
def weighted_residue(A,S,N,degree,power):
    # n=i+1; n^power*((A*i+A)-S*floor((A*i+A)/S))^degree.
    out=Q(0)
    for nf in range(degree+1):
        for ni in range(degree-nf+1):
            nc=degree-nf-ni;c=comb(degree,nf)*comb(degree-nf,ni)*(-S)**nf*A**(ni+nc)
            for u in range(power+1):out+=c*comb(power,u)*fm(ni+u,nf,N,A,A,S)
    ck(out.denominator==1,'integer_exact_weighted_residue_moment')
    return out

def original(A,S,N):
    vals={}
    for p,key in [(0,'X'),(1,'V'),(2,'W')]:
        r1=weighted_residue(A,S,N,1,p);r2=weighted_residue(A,S,N,2,p)
        sm=ps(p,N+1) # sum n^p over 1<=n<=N (0^0 exception)
        if p==0:sm=N
        vals[key]=r2/S**2-r1/S+sm*(Q(1,6)-Q(1,6*S*S))
    powers=[weighted_residue(A,S,N,d,0) for d in (1,2,3)]
    vals['Z']=powers[2]/S**3-Q(3,2)*powers[1]/S**2+powers[0]/(2*S)
    return vals

def controls():
    for p in range(5):
        for n in range(21):ck(ps(p,n)==sum((Q(i**p) for i in range(n)),Q(0)),'degree_four_power_sums_direct')
    for N in range(7):
      for S in range(1,9):
       for A in (-2,0,1,3,13):
        for B in (-1,0,3,15):
         for p in range(5):
          for r in range(5-p):
           ck(fm(p,r,N,A,B,S)==sum((Q(i**p*((A*i+B)//S)**r) for i in range(N)),Q(0)), 'degree_four_floor_moments_direct_signed_normalization')
    for S in range(2,14):
      for A in range(1,S):
       if gcd(A,S)==1:
        for N in [0,1,S-1,S,S+2,2*S]:
            got=original(A,S,N);expect={k:Q(0) for k in ('X','Z','V','W')}
            for n in range(1,N+1):
                t=Q(n*A%S,S);u=h.b2(t)-Q(1,6*S*S)
                expect['X']+=u;expect['Z']+=h.b3(t);expect['V']+=n*u;expect['W']+=n*n*u
            ck(got==expect,'small_original_degree_four_XZVW_zero_and_full_periods')
    lp.moment_identity_controls()
    # Small complete source bounds with inherited nonzero prefixes.
    for a in range(3):
      for r in range(1,7):
        for seed in product((Q(-1),Q(0),Q(1)),repeat=r):
            cap=Q(1);S=sum(seed,Q(0));T=sum(((a+1+i)*x for i,x in enumerate(seed)),Q(0))
            t=(r+S/cap)/2;z=(Q(r*(r-1),2)+(T-(a+1)*S)/cap)/2
            l,u=lp.lp(a,r,t,z);ws=lp.weight_sum(a,r);l,u=cap*(2*l-ws),cap*(2*u-ws)
            actual=sum((x*lp.d(a+1+i) for i,x in enumerate(seed)),Q(0))
            ck(l<=actual<=u,'small_two_moment_bound_contains_actual_source')


def prefix_stats(r,rec,count):
    assert 0<=count<=r
    kind=rec['kind']
    if kind=='zero':return Q(0),Q(0)
    if kind=='one':return Q(count),Q(count*(count-1),2)
    if kind=='single':return (rec['value'],Q(0)) if count else (Q(0),Q(0))
    j,m,alpha,beta=[rec[k] for k in ('j','m','alpha','beta')]
    left=j+1;right=min(j+m+1,count);n=max(0,right-left)
    mass=Q(n);moment=Q(n*(2*left+n-1),2)
    if j<count:mass+=alpha;moment+=j*alpha
    if j+m+1<count:mass+=beta;moment+=(j+m+1)*beta
    return mass,moment

def strict_split_controls():
    # Unique whole-block min/max follows from strictly signed chord residuals.
    # Exact child compatibility, rather than strict moment interior, decides strictness.
    for a in range(2):
      for r in range(2,7):
       for xs in product((Q(-1),Q(0),Q(1)),repeat=r):
        ys=tuple((x+1)/2 for x in xs);t=sum(ys,Q(0));z=sum((i*y for i,y in enumerate(ys)),Q(0))
        lo,hi=lp.lp(a,r,t,z)
        pmin=lp.candidates(r,t,z)[0]
        pcomp=lp.candidates(r,r-t,Q(r*(r-1),2)-z)[0]
        for count in range(1,r):
            tm=sum(ys[:count],Q(0));zm=sum((i*y for i,y in enumerate(ys[:count])),Q(0))
            right_t=t-tm;right_z=z-zm-count*right_t
            ll,uu=lp.lp(a,count,tm,zm);lr,ur=lp.lp(a+count,r-count,right_t,right_z)
            pm,pz=prefix_stats(r,pmin,count)
            cm,cz=prefix_stats(r,pcomp,count)
            ck(ll+lr>=lo and uu+ur<=hi,'small_split_parent_interval_contains_children_sum')
            ck((ll+lr==lo)==((pm,pz)==(tm,zm)),'strict_lower_iff_parent_min_child_incompatible')
            ck((uu+ur==hi)==((cm,cz)==(count-tm,Q(count*(count-1),2)-zm)),'strict_upper_iff_parent_max_child_incompatible')
            if 0<t<r and lp.zmin(r,t)<z<(r-1)*t-lp.zmin(r,t) and ll+lr==lo:
                C['interior_parent_does_not_force_strict_split_lower']+=1

def main():
    start=time.monotonic();controls();strict_split_controls();ctx.prec=20000
    inp=rd('r519/input.json');prior=rd('r768/review/subdivision_review.json')
    ck(sha(ROOT/'r519/input.json')==h.EXPECTED_INPUT,'original_input_sha256')
    A,S=int(inp['A']),int(inp['S']);K=2**496;B=2**512;newcut=9*K//4
    cuts=sorted(list(map(int,prior['cutoffs']))+[newcut])
    ck(len(cuts)==17 and cuts[-1]==32*K<B<S and B//K==65536 and 2*K<newcut<5*K//2,'seventeen_original_cutoffs_one_new_endpoint_no_log_grid')
    records={}
    for n in cuts:
        records[n]=original(A,S,n)
        if n!=newcut:ck(all(records[n][k]==Q(prior['original_moments'][str(n)][k]) for k in ('X','Z','V','W')),'all_sixteen_XZVW_reacquired_from_original_phase')
        for delta in ([-17,-7,-2,-1,1,2,7,17] if n==newcut else [-2,-1,1,2]):
            got=original(A,S,n+delta);low,high=sorted((n,n+delta));sign=1 if delta>0 else -1
            direct={k:Q(0) for k in ('X','Z','V','W')}
            for m in range(low+1,high+1):
                f=Q(m*A%S,S);u=h.b2(f)-Q(1,6*S*S)
                direct['X']+=u;direct['Z']+=h.b3(f);direct['V']+=m*u;direct['W']+=m*m*u
            ck(all(got[k]-records[n][k]==sign*direct[k] for k in direct),'huge_all_cutoffs_bidirectional_original_XZVW_short_differences')
        print('ACQUIRED',len(records),'OF17',flush=True)
    budgets=rd('r765/review/thirteen_block_review.json')
    cap=Q(budgets['local_budget']['C2']);cap3=Q(budgets['local_budget']['C3']);g2=Q(budgets['global_budget']['C2']);g3=Q(budgets['global_budget']['C3'])
    ck(all(abs(v['X'])<=cap and abs(v['Z'])<=cap3 for v in records.values()),'all_acquired_endpoints_within_cap_not_universal_verification')
    rows=[];lower=upper=Q(0)
    for a,b in zip(cuts,cuts[1:]):
        left,right=records[a],records[b];r=b-a
        ss=(b+1)*right['X']-(a+1)*left['X']-(right['V']-left['V'])
        tt=(b*(b+1)*right['X']-a*(a+1)*left['X']-(right['W']-left['W'])+(right['V']-left['V']))/2
        t=(r+ss/cap)/2;z=(Q(r*(r-1),2)+(tt-(a+1)*ss)/cap)/2
        ck(0<t<r and lp.zmin(r,t)<z<(r-1)*t-lp.zmin(r,t),'each_original_two_moment_fiber_strictly_interior')
        lo,hi=lp.lp(a,r,t,z);ws=lp.weight_sum(a,r);lo,hi=cap*(2*lo-ws),cap*(2*hi-ws)
        prev=next((row for row in prior['blocks'] if int(row['a'])==a and int(row['b'])==b),None)
        if prev is not None:ck((Q(prev['S']),Q(prev['T']),Q(prev['lo']),Q(prev['hi']))==(ss,tt,lo,hi),'fourteen_inherited_two_moment_blocks_literal')
        lower+=lo;upper+=hi
        rows.append({'a':str(a),'b':str(b),'S':str(ss),'T':str(tt),'t':str(t),'z':str(z),'lo':str(lo),'hi':str(hi)})
    par=next(v for v in prior['blocks'] if int(v['a'])==2*K and int(v['b'])==5*K//2)
    kids=[v for v in rows if int(v['a']) in (2*K,newcut)]
    ck(sum(map(lambda v:Q(v['S']),kids),Q(0))==Q(par['S']) and sum(map(lambda v:Q(v['T']),kids),Q(0))==Q(par['T']),'actual_child_mass_and_physical_first_moment_compatibility')
    sl=sum((Q(v['lo']) for v in kids),Q(0));su=sum((Q(v['hi']) for v in kids),Q(0))
    parentlo,parenthi=Q(par['lo']),Q(par['hi'])
    ck(parentlo<sl<su<parenthi,'both_actual_split_endpoints_strictly_improve')
    pt,pz=Q(par['t']),Q(par['z']);r=K//2
    pmin=lp.candidates(r,pt,pz)[0];pcomp=lp.candidates(r,r-pt,Q(r*(r-1),2)-pz)[0]
    actualleft=(Q(kids[0]['t']),Q(kids[0]['z']))
    minleft=prefix_stats(r,pmin,K//4);maxcompleft=prefix_stats(r,pcomp,K//4)
    ck(minleft!=actualleft and maxcompleft!=(K//4-actualleft[0],Q((K//4)*(K//4-1),2)-actualleft[1]),'both_whole_block_optimizers_violate_acquired_child_moments')
    coeff=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(coeff==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(coeff)<1,'physical_source_coefficient')
    fixed=-records[K]['X']/(K+1)**2+coeff*records[K]['Z']/(3*(K+1)**3)
    parts={'B2_mean':Q(1,6*S*S*K),'local_continuation_B2':cap*(Q(1,(cuts[-1]+1)**2)-Q(1,(B+1)**2)),'global_continuation_B2':g2/(B+1)**2,'complete_B3':abs(coeff)/3*(cap3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)}
    ck(all(Q(prior['complete_retained_radius_parts'][k])==v for k,v in parts.items()),'every_complete_continuation_radius_part_unchanged')
    rem=sum(parts.values(),Q(0));interval=(fixed+lower-rem,fixed+upper+rem);before=tuple(map(Q,prior['intersection']))
    ck(before[0]<interval[0]<interval[1]<before[1],'complete_infinite_interval_strictly_nests')
    inter=(max(before[0],interval[0]),min(before[1],interval[1]));nc,nr=sum(inter)/2,(inter[1]-inter[0])/2;oc,orr=sum(before)/2,(before[1]-before[0])/2
    ck(inter[0]<0<inter[1],'actual_complete_tail_sign_still_unresolved')
    ck(inter[0]-before[0]==sl-parentlo and before[1]-inter[1]==parenthi-su,'complete_endpoint_gain_equals_exact_split_block_gain')
    ck(nc-oc==((sl+su)-(parentlo+parenthi))/2 and orr-nr==((parenthi-parentlo)-(su-sl))/2,'complete_split_center_radius_exact_identities')
    physical=h.physical_consumer(inter,before)
    for key in ('lower','upper'):
        pre=arb(physical['prior_reference_F_direct'][key]);now=arb(physical['intersected_reference_F'][key]);expected=oc-nc+(orr-nr)*(1 if key=='lower' else -1)
        ck(abs(now-pre-aa(expected))<arb('1e-470'),'complete_physical_signed_source_subtraction')
    pp=prior['physical_consumer'];ck(physical['all_twenty_original_components']==pp['all_twenty_original_components'] and len(physical['all_twenty_original_components'])==20,'all_twenty_supplier_occurrences_preserved')
    for i in range(19):ck(physical['all_retained_centers'][i]==pp['all_retained_centers'][i] and physical['all_retained_radii'][i]==pp['all_retained_radii'][i],'nineteen_other_original_suppliers_literal')
    chart=physical['full_original_chart'];D,E,Pn,R0=[int(chart[k]) for k in ('D60','E','P','R0')];x=lambda v:(Pn*v+R0)/(D*v+E);x0=x(Q(1))
    Y=arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(rd('r519/smooth.json')['original_window_coordinate'])
    flo,fhi=[arb(physical['intersected_reference_F'][k]) for k in ('lower','upper')];mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,aa(Q(1,10**300))
    anchors=[]
    for v in map(Q,['50946/100000','509696/1000000','509459/1000000','509697/1000000','50945/100000','5097/10000','50933/100000','101967/200000','50931/100000','10197/20000','5093/10000','25493/50000']):
        pt=x(v);ds=aa(pt-x0)
        ck(pt-x0==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_original_chart_displacement')
        ck(-1<wc+Y*aa(pt-yc)<1 and 0<ds<arb(1)/2,'anchor_same_original_common_window')
        om=ds*(arb(3)/2-ds.log());lo=flo+mlo*ds-om-eps;hi=fhi+mhi*ds+om+eps;arg=(1000*pt+1)/(2001*pt+2)
        anchors.append({'v':str(v),'lower':h.outward(lo.lower()),'upper':h.outward(hi.upper()),'sign':1 if lo>0 else -1 if hi<0 else 0,'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator)})
    target=anchors[0]['sign']==1 and anchors[1]['sign']==-1
    ck(arb(1)/2-mlo<eps.log(),'both_exterior_debit_uniform_barrier')
    ck(all(p+r<=4 for p,r,*_ in MEMO),'only_total_degree_at_most_four_floor_engine')
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'no_current_round_producer_read':True,'original_input_sha256':sha(ROOT/'r519/input.json'),'original_moments':{str(n):{k:str(v) for k,v in rec.items()} for n,rec in records.items()},'cutoffs':list(map(str,cuts)),'blocks':rows,'fixed_Abel_center_exact':str(fixed),'complete_retained_radius_parts':{k:str(v) for k,v in parts.items()},'prior_interval':list(map(str,before)),'interval':list(map(str,interval)),'intersection':list(map(str,inter)),'center_exact':str(nc),'radius_exact':str(nr),'center':h.outward(aa(nc)),'radius':h.outward(aa(nr)),'saving_percent':h.outward(aa(100*(orr-nr)/orr)),'center_shift':h.outward(aa(nc-oc)),'radius_saving':h.outward(aa(orr-nr)),'lower_gain':h.outward(aa(inter[0]-before[0])),'upper_gain':h.outward(aa(before[1]-inter[1])),'physical_consumer':physical,'anchor_rows':anchors,'target_band':['50946/100000','509696/1000000'],'target_certified':target,'checks':dict(C),'lp_checks':dict(lp.C),'physical_checks':dict(h.CHECKS),'total_checks':sum(C.values())+sum(lp.C.values())+sum(h.CHECKS.values()),'floor_memo_entries':len(MEMO),'elapsed_seconds':time.monotonic()-start,'new_cutoffs':1,'new_log_grid_nodes':0,'universal_prefix_bounds_verified':False,'actual_root_membership_verified':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,'parent_min_left_moments':list(map(str,minleft)),'parent_complement_min_left_moments':list(map(str,maxcompleft)),'actual_left_moments':list(map(str,actualleft)),'dependency_sha256':{p:sha(ROOT/p) for p in sorted(READS|h.READS)}}
    dest=HERE/'subdivision_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'TARGET',target,'PERCENT',aa(100*(orr-nr)/orr).str(50),'CENTER',aa(nc).str(50),'RADIUS',aa(nr).str(50),flush=True)
    print('GAINS',result['lower_gain'],result['upper_gain'],flush=True)
    for row in anchors:print('ANCHOR',row['v'],row['sign'],arb(row['lower']).str(40),arb(row['upper']).str(40),flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
if __name__=='__main__':main()
