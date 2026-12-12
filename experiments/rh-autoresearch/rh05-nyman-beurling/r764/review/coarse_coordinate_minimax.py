"""Exact small-fiber audit distinguishing coarse child estimates from pinned-coordinate LP.

For decreasing weights, both emitted child interval endpoints increase strictly
with left normalized positive mass u. Pinning the last-left coordinate z only
restricts u; emitted sharp sum-only child envelopes forget that coordinate.
The exact coordinate-constrained LP retains it and obeys unique-profile criteria.
These finite checks support the written proof and are not Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location,module_from_spec
from itertools import product
from pathlib import Path
import hashlib,json
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
spec=spec_from_file_location('historical_threshold',ROOT/'r763/review/eleven_block_review.py')
h=module_from_spec(spec);spec.loader.exec_module(h)
C=Counter()
def ck(ok,key):
    assert ok,key
    C[key]+=1

def clamp(x):return min(Q(1),max(Q(0),x))
def weight(n):return Q(1,n*n)-Q(1,(n+1)**2)
def bounds(a,c,b,t,u):
    l1,h1=h.extremal_block(a,c,Q(1),2*u-(c-a))
    l2,h2=h.extremal_block(c,b,Q(1),2*(t-u)-(b-c))
    return l1+l2,h1+h2

def vertices(r,j,s,q):
    # A hyperplane slice of a box has at most one free coordinate off bounds.
    free=[i for i in range(r) if i!=j]
    out=set()
    for fractional in free:
        other=[i for i in free if i!=fractional]
        for signs in product((-1,1),repeat=len(other)):
            value=s-q-sum(signs)
            if abs(value)>1:continue
            xs=[Q(0)]*r;xs[j]=q;xs[fractional]=value
            for i,v in zip(other,signs):xs[i]=Q(v)
            out.add(tuple(xs))
    return out

def main():
    for a in (0,2):
      for r in range(2,8):
       b=a+r
       for r1 in range(1,r):
        c=a+r1;r2=r-r1;gap=weight(c)-weight(c+1)
        ck(gap>0,'strict_left_right_weight_separation')
        for sj in range(-2*r,2*r+1):
         s=Q(sj,2);t=(r+s)/2
         gl,gu=max(Q(0),t-r2),min(Q(r1),t)
         pl,ph=h.extremal_block(a,b,Q(1),s)
         ck(bounds(a,c,b,t,gl)[0]==pl,'unconstrained_min_left_mass_attains_parent_lower')
         ck(bounds(a,c,b,t,gu)[1]==ph,'unconstrained_max_left_mass_attains_parent_upper')
         # All breakpoints of the piecewise linear functions lie at left/right
         # threshold changes; exact consecutive comparison checks each slope.
         knots=sorted({gl,gu}|{Q(k) for k in range(r1+1) if gl<=k<=gu}|
                      {t-k for k in range(r2+1) if gl<=t-k<=gu})
         for u,v in zip(knots,knots[1:]):
            bl,bh=bounds(a,c,b,t,u);nl,nh=bounds(a,c,b,t,v)
            ck(nl-bl>=2*gap*(v-u)>0 and nh-bh>=2*gap*(v-u)>0,
               'both_coarse_endpoints_strictly_increasing_with_quantitative_gap')
         for qj in range(-2,3):
            q=Q(qj,2);z=(q+1)/2
            lo,hi=max(gl,z),min(gu,z+r1-1)
            vs=vertices(r,r1-1,s,q)
            ck(bool(vs)==(lo<=hi),'pinned_coordinate_feasible_mass_interval_iff')
            if lo>hi:continue
            us=[(r1+sum(xs[:r1]))/2 for xs in vs]
            ck(min(us)==lo and max(us)==hi,'mass_interval_endpoints_attained_by_actual_pinned_arrays')
            emitted=[bounds(a,c,b,t,u) for u in us]
            worst_lower,worst_upper=min(row[0] for row in emitted),max(row[1] for row in emitted)
            ck(worst_lower==bounds(a,c,b,t,lo)[0] and worst_upper==bounds(a,c,b,t,hi)[1],
               'sharp_coarse_minimax_formula')
            ck((worst_lower>pl)==(lo>gl) and (worst_upper<ph)==(hi<gu),
               'coarse_strict_gain_criteria_depend_on_mass_interval')
            ck((worst_lower>pl)==(z>gl) and (worst_upper<ph)==(z+r1-1<gu),
               'coarse_explicit_coordinate_gain_criteria')
            actual=[sum((weight(a+i+1)*v for i,v in enumerate(xs)),Q(0)) for xs in vs]
            upper_coordinate=2*clamp(t-r1+1)-1
            lower_coordinate=2*clamp(t-r2)-1
            ck((max(actual)==ph)==(q==upper_coordinate),'exact_pinned_LP_upper_unique_profile_criterion')
            ck((min(actual)==pl)==(q==lower_coordinate),'exact_pinned_LP_lower_unique_profile_criterion')
            # Lower profile is minus the upper extremizer for negative s.
            ck(lower_coordinate==-(2*clamp((r-s)/2-r1+1)-1),
               'lower_extremizer_is_negative_upper_at_negative_sum')
    a,c,b,s,q=0,3,4,Q(0),Q(0)
    parent=h.extremal_block(a,b,Q(1),s)
    first=h.extremal_block(a,c,Q(1),Q(1));second=h.extremal_block(c,b,Q(1),Q(-1))
    ck(parent[1]==first[1]+second[1]==Q(184,225),'explicit_counterexample_upper_zero_gain')
    ck(q!=Q(-1),'explicit_counterexample_coordinate_mismatches_unique_upper')
    xs=list(map(Q,[1,0,0,-1]));actual=sum((weight(i+1)*v for i,v in enumerate(xs)),Q(0))
    ck(sum(xs)==0 and xs[2]==q and sum(xs[:3])==1 and actual==Q(291,400),
       'explicit_counterexample_actual_array_realizes_reported_mass')
    result={'scope':__doc__,'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'source_dependency_sha256':hashlib.sha256((ROOT/'r763/review/eleven_block_review.py').read_bytes()).hexdigest(),
            'counterexample':{'a':a,'c':c,'b':b,'C':'1','s':'0','q':'0','actual_array':list(map(str,xs)),
                             'parent':list(map(str,parent)),'child_intervals':[list(map(str,first)),list(map(str,second))],
                             'actual_weighted_value':str(actual),'parent_unique_upper_c_coordinate':'-1'},
            'checks':dict(C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False}
    target=HERE/'coarse_coordinate_minimax.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print('EXIT0_CHECKS',result['total_checks'])
    print('SOURCE_SHA256',result['program_sha256'])
    print('RESULT_SHA256',hashlib.sha256(target.read_bytes()).hexdigest())
if __name__=='__main__':main()
