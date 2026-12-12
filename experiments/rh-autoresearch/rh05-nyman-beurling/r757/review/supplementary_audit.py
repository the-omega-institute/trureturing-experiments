"""Supplementary stronger-anchor and source-sum relaxation audit.

This follows the independently sealed current-round review. It does not acquire
arithmetic moments or apply the proposed relaxation to the actual full source.
The finite formula optimizes over bounded arrays with prescribed sum, a larger
class than the original Bernoulli prefix arrays. Its extremizers are not claimed
to be actual source realizations. No Lean or universal supplier acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info[:2]==(3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def aa(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def out(v):return v.str(650,more=True)
def d(n):return Q(1,n*n)-Q(1,(n+1)**2)
def optimum(a,b,cap,S):
    r=b-a
    assert a>=0 and r>=1 and cap>0 and abs(S)<=r*cap
    t=(r+S/cap)/2;k=t.numerator//t.denominator;alpha=t-k
    W=Q(1,(a+1)**2)-Q(1,(b+1)**2)
    return cap*(2*(Q(1,(a+1)**2)-Q(1,(a+k+1)**2))+2*alpha*d(a+k+1)-W)
def vertices(r,t):
    k=t.numerator//t.denominator;alpha=t-k
    if not alpha:
      for chosen in combinations(range(r),k):
        yield [Q(int(i in chosen)) for i in range(r)]
    else:
      for frac in range(r):
        for chosen in combinations([i for i in range(r) if i!=frac],k):
          yield [alpha if i==frac else Q(int(i in chosen)) for i in range(r)]
def finite_formula_audit():
    examples=[]
    for a in range(0,6):
      for r in range(1,8):
        b=a+r;weights=[d(a+i+1) for i in range(r)]
        ck(all(weights[i]>weights[i+1]>0 for i in range(r-1)) and weights[-1]>0,'strictly_decreasing_positive_weights')
        W=sum(weights,Q(0));m=(a+1+b)//2;c=d(m)
        D=sum((abs(w-c) for w in weights),Q(0))
        for cap in [Q(1),Q(3,2),Q(7,5)]:
          ts=sorted(set([Q(0),Q(r),Q(r,2)]+[k+al for k in range(r) for al in [Q(0),Q(1,3),Q(1,2),Q(2,3)]]))
          for t in ts:
            S=cap*(2*t-r);A=optimum(a,b,cap,S);lo=-optimum(a,b,cap,-S)
            vals=[]
            for yy in vertices(r,t):
              xx=[cap*(2*y-1) for y in yy]
              ck(sum(xx,Q(0))==S and all(abs(z)<=cap for z in xx),'literal_bounded_vertex_and_prescribed_sum')
              value=sum((x*w for x,w in zip(xx,weights,strict=True)),Q(0));vals.append(value)
              ck(lo<=value<=A,'closed_formula_bounds_each_polytope_vertex')
              ck(abs(value-c*S)<=cap*D,'median_interval_each_vertex')
            ck(max(vals)==A and min(vals)==lo,'closed_formula_exact_vertex_extrema')
            ck(c*S-cap*D<=lo<=A<=c*S+cap*D,'sharp_relaxation_interval_inside_median_interval')
            if t==0:ck(lo==A==-cap*W,'zero_fill_edge_exact')
            if t==r:ck(lo==A==cap*W,'full_fill_edge_k_equals_r_alpha_zero')
            if S==0:ck(lo==-A and lo<=0<=A,'zero_sum_edge_symmetric')
            # Summation-by-parts certificate for rearrangement: y* fills the
            # highest weights first, so every initial partial sum of y*-y is >=0.
            k=t.numerator//t.denominator;al=t-k
            star=[Q(1) if i<k else al if i==k else Q(0) for i in range(r)]
            ck(sum(star,Q(0))==t,'rearrangement_fill_feasible')
            for yy in vertices(r,t):
              prefixes=[sum((star[i]-yy[i] for i in range(j+1)),Q(0)) for j in range(r)]
              ck(all(z>=0 for z in prefixes) and prefixes[-1]==0,'rearrangement_nonnegative_initial_excess')
              lhs=sum((weights[i]*(star[i]-yy[i]) for i in range(r)),Q(0))
              rhs=sum(((weights[j]-weights[j+1])*prefixes[j] for j in range(r-1)),Q(0))
              ck(lhs==rhs>=0,'finite_summation_by_parts_rearrangement_certificate')
            if a==0 and r in [1,2,7] and t in [0,Q(r,2),r]:
              examples.append({'a':a,'b':b,'C':str(cap),'S':str(S),'min':str(lo),'max':str(A),'median_lower':str(c*S-cap*D),'median_upper':str(c*S+cap*D)})
    return examples

def main():
    ctx.prec=60000
    ck(sha(HERE/'u_split_review.py')=='5521bbf71b9516122fdd170be687a7fa26a057c1505b1f84b00f4a3b7aa6a18f','sealed_independent_source_unchanged')
    ck(sha(HERE/'u_split_review.json')=='e261e5a1ae2ec26ac06d4bf9a31ac365a8615132df847d61c81e62fc5f595277','sealed_independent_result_unchanged')
    review=rd('r757/review/u_split_review.json');producer=rd('r757/u_split_moment.json')
    ck(Q(review['intersection']['center'])==Q(producer['intersection_center_exact']) and Q(review['intersection']['radius'])==Q(producer['intersection_radius_exact']),'same_exact_complete_source_intersection')
    phy=review['physical_consumer'];chart=phy['full_original_chart'];D,E,P,R0=map(int,[chart['D60'],chart['E'],chart['P'],chart['R0']])
    x=lambda v:(P*v+R0)/(D*v+E)
    x0=x(Q(1));F=phy['intersected_reference_F'];flo,fhi=aa(F['lower_exact']),aa(F['upper_exact'])
    ck(arb(producer['complete_parent_level_bounds'][0])<flo<fhi<arb(producer['complete_parent_level_bounds'][1]),'sealed_direct_endpoints_inside_primary_aggregate')
    differences=[flo-arb(producer['complete_parent_level_bounds'][0]),arb(producer['complete_parent_level_bounds'][1])-fhi]
    ck(all(0<z<arb('1e-305') for z in differences),'retained_outward_endpoint_aggregation_allowance')
    sm=rd('r519/smooth.json');p=rd('r558/joint_supplier.json');inp=rd('r519/input.json')
    yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(p['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(sm['original_window_coordinate'])
    mlo,mhi=Y-1-5/Y,Y+1+5/Y;eps=aa(Q(1,10**300))
    ck(arb(1)/2-mlo<eps.log(),'both_uniform_exterior_eps_debits_retained')
    prows={Q(r['v']):r for r in producer['anchor_rows']};rows=[]
    for v,wanted in [(Q(5091,10000),1),(Q(20403,40000),-1)]:
      point=x(v);disp=point-x0;h=aa(disp);wc=sc+Y*aa(point-yc)
      ck(disp==(1-v)/((D*v+E)*(D+E))>0,'literal_full_denominator_displacement')
      ck(0<h<arb(1)/2 and -1<wc<1,'stronger_anchor_same_original_W')
      ck(point.denominator==D*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
      arg=(1000*point+1)/(2001*point+2)
      ck(str(point.denominator)==prows[v]['physical_denominator'] and str(arg.denominator)==prows[v]['Hphys_denominator'],'both_full_denominators_match_primary')
      om=h*(arb(3)/2-h.log());lo=flo+mlo*h-om-eps;hi=fhi+mhi*h+om+eps
      sign=1 if lo>0 else -1 if hi<0 else 0
      ck(sign==wanted,'stronger_conditional_anchor_sign')
      plo,phi=arb(prows[v]['uniform_right_lower']),arb(prows[v]['uniform_left_upper'])
      ck(0<lo-plo<arb('1e-305') and 0<phi-hi<arb('1e-305'),'stronger_signs_match_primary_with_retained_outward_allowance')
      rows.append({'v':str(v),'sign':sign,'lower':out(lo.lower()),'upper':out(hi.upper()),'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator),'window_coordinate':out(wc),'primary_lower':prows[v]['uniform_right_lower'],'primary_upper':prows[v]['uniform_left_upper']})
    ck(Q(20403,40000)-Q(5091,10000)==Q(39,40000),'stronger_conditional_band_width')
    examples=finite_formula_audit()
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'sealed_source_sha256':sha(HERE/'u_split_review.py'),'sealed_result_sha256':sha(HERE/'u_split_review.json'),'primary_source_sha256':sha(HERE.parent/'u_split_moment.py'),'primary_result_sha256':sha(HERE.parent/'u_split_moment.json'),'stronger_anchors':rows,'conditional_stronger_band':['5091/10000','20403/40000'],'conditional_gap_upper':'39/40000','primary_outward_aggregation_differences':list(map(out,differences)),'source_sum_relaxation_formula_verified_on_exact_finite_vertices':True,'rearrangement_proof':'Write X_i=C(2y_i-1), sum y=t. Let y* fill first k positions then alpha. Its prefix sums min(j,t) dominate all feasible y. Summation by parts gives sum d_i(y*_i-y_i)=sum_(j<r)(d_j-d_(j+1))*sum_(i<=j)(y*_i-y_i)>=0. Complementation gives minimum -A(-S). Every bounded array satisfies abs(sum(d-c)X)<=C sum abs(d-c), hence both attained relaxed extrema lie inside the median interval. Actual Bernoulli prefixes form a subset; relaxed extremizers need not be arithmetic sources.','small_formula_examples':examples,'new_actual_moments_acquired':False,'complete_new_actual_envelope_evaluated':False,'actual_source_extremizer_realizability_claimed':False,'universal_prefix_validity_verified':False,'original_physical_realization_verified':False,'fresh_supplier_to_current_Lean_linkage_verified':False,'both_actual_roots_same_W_and_original_equations_required':True,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'checks':dict(C),'total_checks':sum(C.values())}
    target=HERE/'supplementary_audit.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print('NATIVE_EXIT0_CHECKS',result['total_checks'])
    print('OUTWARD_DIFFERENCE',*[z.str(35) for z in differences])
    for row in rows: print('ANCHOR',row['v'],row['sign'],arb(row['lower']).str(35),arb(row['upper']).str(35))
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(target))
if __name__=='__main__':main()
