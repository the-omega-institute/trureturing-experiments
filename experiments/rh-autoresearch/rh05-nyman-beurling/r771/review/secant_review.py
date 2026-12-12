"""Independent exact audit of one-sided nearest-grid secant gap factors.

The finite box problem has fixed mass and index moment; crossing cut j<s<=k.
Only sealed prior independent original-phase data are used for the huge case.
No current-round owner program or output is read. This is not Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec,spec_from_file_location
from itertools import combinations,product
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
PRIOR=ROOT/'r765/review/two_moment_review.py'
spec=spec_from_file_location('independent_prior_lp',PRIOR)
lp=module_from_spec(spec);spec.loader.exec_module(lp)
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def slope(d,p,q):return (d[q]-d[p])/(q-p)
def nearest_factors(d,j,k,s):
    r=len(d);left=[i for i in range(s) if i!=j];right=[i for i in range(s,r) if i!=k]
    iL=max(left) if left else None;iR=min(right) if right else None
    aa=slope(d,j,k)-slope(d,j,iL) if iL is not None else Q(0)
    bb=slope(d,k,iR)-slope(d,k,j) if iR is not None else Q(0)
    return aa,bb,iL,iR

def weight(a,i):return Q(1,(a+1+i)**2)-Q(1,(a+2+i)**2)
def curvature(a,r):return 6*(Q(1,(a+r)**4)-Q(1,(a+r+1)**4))
def signed_residual(d,j,k,i):return d[i]-d[j]-(i-j)*slope(d,j,k)
def dot(x,y):return sum((a*b for a,b in zip(x,y)),Q(0))

@lru_cache(None)
def bounds(a,r,t,z):return lp.lp(a,r,t,z)

def coefficient_controls():
    for r in range(2,14):
      for family in ('quadratic','cubic','reciprocal'):
        d=tuple(Q(i*i) if family=='quadratic' else (Q((i+1)**3) if family=='cubic' else weight(3,i)) for i in range(r))
        for j,k in combinations(range(r),2):
          for s in range(j+1,k+1):
            aa,bb,iL,iR=nearest_factors(d,j,k,s)
            ck((aa>0)==(iL is not None) and (bb>0)==(iR is not None),'positive_nonempty_factors')
            if iL is not None:
              ratios=[abs(signed_residual(d,j,k,i))/abs(i-j) for i in range(s) if i!=j]
              ck(aa==min(ratios),'left_exact_one_sided_minimum')
              ck(sum(v==aa for v in ratios)==1,'left_unique_minimum_strict_convexity')
            if iR is not None:
              ratios=[abs(signed_residual(d,j,k,i))/abs(i-k) for i in range(s,r) if i!=k]
              ck(bb==min(ratios),'right_exact_one_sided_minimum')
              ck(sum(v==bb for v in ratios)==1,'right_unique_minimum_strict_convexity')
            for i in range(r):
              sig=signed_residual(d,j,k,i)
              ck((sig==0)==(i in (j,k)),'residual_zero_only_on_chord_endpoints')
              ck(sig<0 if j<i<k else sig>=0,'residual_sign_all_indices')
              fac,dist=(aa,abs(i-j)) if i<s else (bb,abs(i-k))
              ck(abs(sig)>=fac*dist,'nearest_grid_factor_all_indices')
            C['boundary_case_'+('left_empty' if iL is None else 'right_empty' if iR is None else 'skip_left_endpoint' if s==j+1 else 'skip_right_endpoint' if s==k else 'interior')]+=1
    for a in (0,1,7):
      for r in range(2,13):
        d=tuple(weight(a,i) for i in range(r));lam=curvature(a,r)
        for j,k in combinations(range(r),2):
          for s in range(j+1,k+1):
            aa,bb,iL,iR=nearest_factors(d,j,k,s)
            if iL is not None:ck(aa>=lam*Q(k-s+1,2),'left_dominates_global_curvature')
            if iR is not None:ck(bb>=lam*Q(s-j,2),'right_dominates_global_curvature')

def finite_fibers():
    for a in (0,3):
      for r in range(2,7):
        d=tuple(weight(a,i) for i in range(r));lam=curvature(a,r)
        for y in product((Q(0),Q(1,2),Q(1)),repeat=r):
          t=sum(y,Q(0));z=sum((i*v for i,v in enumerate(y)),Q(0));lo,hi=bounds(a,r,t,z)
          for maximum in (False,True):
            yp=tuple(1-v for v in y) if maximum else y
            tp,zp=(r-t,Q(r*(r-1),2)-z) if maximum else (t,z)
            rec=lp.candidates(r,tp,zp)[0];star=lp.materialize(r,rec)
            if rec['kind']!='block':
              ck(yp==star,'saturated_fiber_unique');continue
            j,k=rec['j'],rec['j']+rec['m']+1
            v=tuple(yi-yi0 for yi,yi0 in zip(yp,star));D=dot(d,v)
            ck(sum(v,Q(0))==sum((i*vi for i,vi in enumerate(v)),Q(0))==0,'same_two_global_moments')
            for s in range(j+1,k+1):
              aa,bb,iL,iR=nearest_factors(d,j,k,s)
              delta0=sum(v[:s],Q(0));delta1=sum((i*v[i] for i in range(s)),Q(0))
              A=delta1-j*delta0;B=k*delta0-delta1
              ck(A<=0<=B,'signed_two_residual_masses')
              ck(A==sum(((i-j)*v[i] for i in range(s)),Q(0)) and B==sum(((i-k)*v[i] for i in range(s,r)),Q(0)),'residual_sums_from_global_moments')
              if iL is None:ck(A==0,'empty_left_forces_zero_mismatch')
              if iR is None:ck(B==0,'empty_right_forces_zero_mismatch')
              cert=aa*abs(A)+bb*abs(B)
              old=lam*((k-s+1)*abs(A)+(s-j)*abs(B))/2
              ck(D>=cert>=old,'sample_gap_bounds_secant_bounds_curvature')
              tm=sum(y[:s],Q(0));zm=sum((i*y[i] for i in range(s)),Q(0));rt=t-tm;rz=z-zm-s*rt
              ll,ul=bounds(a,s,tm,zm);lr,ur=bounds(a+s,r-s,rt,rz)
              split=hi-ul-ur if maximum else ll+lr-lo
              ck(split>=cert,'refined_optimum_gain_bounds_secant')
              equality_support={j,k,iL,iR}
              ck((D==cert)==all(v[i]==0 for i in range(r) if i not in equality_support),'equality_exact_support_classification')
              for cap in (Q(1,3),Q(2)):
                ds,dp=2*cap*delta0,2*cap*delta1
                ck(aa*abs(dp-j*ds)+bb*abs(k*ds-dp)==2*cap*cert,'original_X_scaling')
              if D==cert and D>0:C['positive_feasible_equality_cases']+=1
              if cert>old:C['strict_improvement_cases']+=1

def equality_example():
    d=tuple(weight(0,i) for i in range(6));j,k,s=1,4,3
    star=(Q(0),Q(1,2),Q(1),Q(1),Q(1,2),Q(0))
    y=(Q(0),Q(3,5),Q(9,10),Q(9,10),Q(3,5),Q(0))
    v=tuple(b-a for a,b in zip(star,y));aa,bb,_,_=nearest_factors(d,j,k,s)
    A=sum(((i-j)*v[i] for i in range(s)),Q(0));B=sum(((i-k)*v[i] for i in range(s,6)),Q(0))
    ck(sum(v)==sum(i*v[i] for i in range(6))==0,'explicit_equality_preserves_both_moments')
    ck(dot(d,v)==aa*abs(A)+bb*abs(B)>0,'explicit_positive_equality_no_systematic_gap')
    return {'r':6,'j':j,'k':k,'s':s,'star':list(map(str,star)),'array':list(map(str,y)),'gap_exact':str(dot(d,v))}

def edge_equalities():
    """Exact regressions for signed right residuals and empty-sided equality."""
    out=[]
    examples=[
        ('signed_right_residual',4,1,3,2,
         (Q(0),Q(1,2),Q(1),Q(1,2)),
         (Q(1,10),Q(2,5),Q(9,10),Q(3,5))),
        ('empty_left',3,0,2,1,
         (Q(1,2),Q(1),Q(1,2)),
         (Q(3,5),Q(4,5),Q(3,5))),
        ('empty_right',3,0,2,2,
         (Q(1,2),Q(1),Q(1,2)),
         (Q(3,5),Q(4,5),Q(3,5))),
    ]
    for name,r,j,k,s,star,y in examples:
        d=tuple(weight(0,i) for i in range(r));v=tuple(b-a for a,b in zip(star,y))
        aa,bb,iL,iR=nearest_factors(d,j,k,s)
        delta0=sum(v[:s],Q(0));delta1=sum((i*v[i] for i in range(s)),Q(0))
        A=delta1-j*delta0;B=k*delta0-delta1;gap=dot(d,v)
        ck(sum(v)==sum(i*v[i] for i in range(r))==0,'edge_equality_preserves_both_moments')
        ck(all(0<=vi<=1 for vi in y),'edge_equality_actual_box_capacity')
        ck(gap==aa*abs(A)+bb*abs(B)>0,'edge_equality_positive_and_exact')
        if name=='signed_right_residual':
            ck(A==-Q(1,10) and B==Q(1,10),'right_residual_is_epsilon_not_three_epsilon')
        elif name=='empty_left':
            ck(iL is None and A==0 and B==Q(1,5),'empty_left_allows_nonzero_right_residual')
        else:
            ck(iR is None and B==0 and A==-Q(1,5),'empty_right_allows_nonzero_left_residual')
        out.append({'case':name,'r':r,'j':j,'k':k,'s':s,
                    'star':list(map(str,star)),'array':list(map(str,y)),
                    'perturbation':list(map(str,v)),'A':str(A),'B':str(B),
                    'iL':iL,'iR':iR,'alpha':str(aa),'beta':str(bb),'gap_exact':str(gap)})
    return out

def huge_original():
    path=ROOT/'r770/review/gain_review.json';subpath=ROOT/'r770/review/subdivision_review.json'
    data=json.loads(path.read_text());ck(sha(path)=='fc737eaf8235be5a3bef0bda4fe42b961426348f087a0e38b0657ce55320a410','sealed_prior_gain_result_hash')
    ck(sha(subpath)=='d09eedce86ae0d17db950c165a36b54826be0ac9673b2c81af76e182b9b00815','sealed_prior_subdivision_hash')
    for rel,h in data['huge_original_certificate']['dependency_sha256'].items():ck(sha(ROOT/rel)==h,'sealed_prior_dependencies')
    budgetpath=ROOT/'r765/review/thirteen_block_review.json';cap=Q(json.loads(budgetpath.read_text())['local_budget']['C2'])
    K=2**496;a=3*K;r=K;s=K//2;lam=curvature(a,r);rows=[]
    for row in data['huge_original_certificate']['rows']:
      j,k=map(int,[row['j'],row['k']]);ds,dp=map(Q,[row['deltaS'],row['deltaP']]);A=dp-j*ds;B=k*ds-dp
      # Direct formula for huge factors: same derivative-free rational secants.
      def sec(p,q):return (weight(a,q)-weight(a,p))/(q-p)
      il,ir=s-1,s
      ck(j<il<ir<k,'huge_cut_strictly_interior')
      aa=sec(j,k)-sec(j,il);bb=sec(k,ir)-sec(k,j)
      new=aa*abs(A)+bb*abs(B);old=Q(row['joint_bound_exact']);gain=Q(row['actual_gain_exact'])
      ck(old==lam*((k-s+1)*abs(A)+(s-j)*abs(B))/2,'prior_curvature_certificate_recomputed')
      ck(A<0<B and new>old>0,'huge_positive_strict_improvement')
      ck(aa>=lam*Q(k-s+1,2) and bb>=lam*Q(s-j,2),'huge_each_factor_dominates_curvature')
      ck(new<gain,'huge_secant_below_actual_split_gain')
      required_vL=A/(2*cap*(il-j));required_vR=B/(2*cap*(ir-k))
      # Equality forces these values; capacity 1 is necessary irrespective of
      # the chord boundary values. It is not asserted sufficient.
      equality_possible_by_interior_capacity=(-1<=required_vL<=0 and -1<=required_vR<=0)
      rows.append({'maximum':row['maximum'],'j':str(j),'k':str(k),'s':str(s),'iL':str(il),'iR':str(ir),
        'alpha_exact':str(aa),'beta_exact':str(bb),'deltaS':str(ds),'deltaP':str(dp),
        'secant_bound_exact':str(new),'prior_joint_bound_exact':str(old),'actual_gain_exact':str(gain),
        'secant_to_prior_ratio_exact':str(new/old),'secant_to_actual_ratio_exact':str(new/gain),
        'required_vL_exact':str(required_vL),'required_vR_exact':str(required_vR),
        'nearest_support_interior_capacity_possible':equality_possible_by_interior_capacity})
    return {'rows':rows,'dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (path,subpath,budgetpath)},
      'scope':'No new cutoff, moment, log grid, complete-tail or physical-enclosure change; improves the gain certificate only.'}

def main():
    coefficient_controls();finite_fibers();eq=equality_example();edges=edge_equalities();huge=huge_original()
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'prior_lp_sha256':sha(PRIOR),
      'no_current_round_producer_read':True,'positive_equality_example':eq,'edge_equality_examples':edges,'huge_original':huge,
      'validity':'Written proof and exact finite diagnostics; not Lean acceptance, physical realization or universal-prefix verification.',
      'equality_criterion':'v is supported on j,k,iL,iR (absent nearest indices omitted), subject to both global moment equations and actual box capacities.',
      'checks':dict(C),'lp_internal_checks':dict(lp.C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False}
    dest=HERE/'secant_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    ctx.prec=20000
    def dec(q):q=Q(q);return (arb(q.numerator)/arb(q.denominator)).str(40)
    print('CHECKS',sum(C.values()),'SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest))
    for row in huge['rows']:
      print('MAXIMUM',row['maximum'],'CERT',dec(row['secant_bound_exact']),'COVERAGE_PCT',dec(100*Q(row['secant_to_actual_ratio_exact'])),'FACTOR',dec(row['secant_to_prior_ratio_exact']))
      print('REQUIRED_vL',dec(row['required_vL_exact']),'REQUIRED_vR',dec(row['required_vR_exact']),'CAPACITY_OK',row['nearest_support_interior_capacity_possible'])
    print('EQUALITY_EXAMPLE_GAP',eq['gap_exact'])

if __name__=='__main__':main()
