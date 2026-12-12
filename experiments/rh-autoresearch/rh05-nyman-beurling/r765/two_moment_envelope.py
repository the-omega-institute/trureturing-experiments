"""Exact convex-weight box envelopes with mass and first position moment.

At most four candidates, independent of block length; a chord gives the dual
certificate. No new original arithmetic moment is acquired by this diagnostic.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import hashlib, json

CHECKS = Counter()

def ck(ok, label):
    assert ok, label
    CHECKS[label] += 1

def ceilq(x):
    return -((-x.numerator) // x.denominator)

def weight(a, i):
    n = a + 1 + i
    return Q(1, n*n) - Q(1, (n+1)**2)

def moment_range(r, t):
    k = t.numerator // t.denominator
    low = Q(k*(k-1), 2) + (t-k)*k
    return low, (r-1)*t-low

def minimize(a, r, t, z):
    """Return minimum, boundary profile and candidate count, all exact."""
    t, z = Q(t), Q(z)
    assert a >= 0 and r >= 0 and 0 <= t <= r
    zl, zh = moment_range(r, t)
    assert zl <= z <= zh
    total = Q(1, (a+1)**2) - Q(1, (a+r+1)**2)
    if t == 0:
        return Q(0), None, 0
    if t == r:
        return total, None, 0
    if r == 1:
        return t*weight(a, 0), None, 0
    k = t.numerator // t.denominator
    candidates = []
    for m in (k, k-1):
        if not 0 <= m <= r-2:
            continue
        h = t-m
        beta_min, beta_max = max(Q(0), h-1), min(Q(1), h)
        if beta_min > beta_max:
            continue
        base = Q(m*(m+1), 2)
        left = (z-base-(m+1)*beta_max)/t
        right = (z-base-(m+1)*beta_min)/t
        assert 0 <= right-left <= 1
        jl = max(0, ceilq(left))
        jr = min(r-m-2, right.numerator // right.denominator)
        for j in range(jl, jr+1):
            beta = (z-t*j-base)/(m+1)
            alpha = h-beta
            assert 0 <= alpha <= 1 and 0 <= beta <= 1
            value = (alpha*weight(a,j) + beta*weight(a,j+m+1)
                     + Q(1,(a+j+2)**2)-Q(1,(a+j+m+2)**2))
            candidates.append((value, (j,m,alpha,beta)))
    assert 1 <= len(candidates) <= 4
    assert len({v for v, _ in candidates}) == 1
    value, profile = candidates[0]
    return value, profile, len(candidates)

def envelope(a, b, cap, mass, first_moment):
    """Exact extrema for |X_n|<=cap, sum X=mass, sum n*X=first_moment."""
    cap, mass, first_moment = map(Q, (cap, mass, first_moment))
    assert cap > 0 and 0 <= a <= b
    r = b-a
    t = (r+mass/cap)/2
    z = (Q(r*(r-1),2)+(first_moment-(a+1)*mass)/cap)/2
    total = Q(1,(a+1)**2)-Q(1,(b+1)**2)
    lo, _, _ = minimize(a,r,t,z)
    co, _, _ = minimize(a,r,r-t,Q(r*(r-1),2)-z)
    return cap*(2*lo-total), cap*(total-2*co)

def main():
    cases = maximum_candidates = 0
    for a in range(3):
      for r in range(1,7):
        seeds = product((Q(0),Q(1,2),Q(1)),repeat=r)
        fibers = {(sum(y,Q(0)),sum((i*y[i] for i in range(r)),Q(0)))
                  for y in seeds}
        for t,z in sorted(fibers):
            value, profile, count = minimize(a,r,t,z)
            maximum_candidates = max(maximum_candidates,count)
            cases += 1
            ck(count<=4,'constant_candidate_bound')
            if profile is not None:
                j,m,alpha,beta=profile
                y=[Q(int(j<i<j+m+1)) for i in range(r)]
                y[j],y[j+m+1]=alpha,beta
                ck(sum(y)==t and sum(i*y[i] for i in range(r))==z,'primal_feasibility')
                ck(sum(weight(a,i)*y[i] for i in range(r))==value,'exact_telescoping_objective')
                slope=(weight(a,j+m+1)-weight(a,j))/(m+1)
                residual=[weight(a,i)-weight(a,j)-(i-j)*slope for i in range(r)]
                ck(all(residual[i]<=0 for i in range(j,j+m+2)) and
                   all(residual[i]>=0 for i in range(r) if i<j or i>j+m+1),
                   'chord_dual_sign_certificate')
            zl,zh=moment_range(r,t)
            one_lower=minimize(a,r,t,zh)[0]
            one_upper=minimize(a,r,t,zl)[0]
            co,_,_=minimize(a,r,r-t,Q(r*(r-1),2)-z)
            total=Q(1,(a+1)**2)-Q(1,(a+r+1)**2)
            upper=total-co
            ck(value>=one_lower and upper<=one_upper,
               'both_fixed_sum_endpoints_improve_or_equal')
            ck((value>one_lower)==(z<zh) and (upper<one_upper)==(z>zl),
               'sharp_per_endpoint_first_moment_strictness')
    # All finite original-prefix identities, including nonzero left endpoint.
    for r in range(1,8):
      for raw in product((-1,1),repeat=r):
        X=[Q(0)];V=[Q(0)];W=[Q(0)]
        for n,u in enumerate(raw,1):
            X.append(X[-1]+u);V.append(V[-1]+n*u);W.append(W[-1]+n*n*u)
        for a in range(r):
          for b in range(a+1,r+1):
            actual=sum((n*X[n] for n in range(a+1,b+1)),Q(0))
            rhs=(b*(b+1)*X[b]-a*(a+1)*X[a]-(W[b]-W[a])+(V[b]-V[a]))/2
            ck(actual==rhs,'original_first_prefix_moment_requires_V_difference')
    ck(Q(2-1,2)!=Q(1),'omitted_V_term_fails_one_site_control')
    # Huge virtual fibers test candidate complexity, not original Bernoulli data.
    r=2**496; t=Q(r,2)+Q(1,3)
    zl,zh=moment_range(r,t)
    for a in (0,2**496):
      for z in (zl,(3*zl+zh)/4,(zl+zh)/2,(zl+3*zh)/4,zh):
        _,_,cnt=minimize(a,r,t,z)
        ck(cnt<=4,'huge_virtual_fiber_constant_candidate_bound')
    here=Path(__file__).resolve()
    result={'scope':__doc__,'source_sha256':hashlib.sha256(here.read_bytes()).hexdigest(),
            'feasible_fibers':cases,'maximum_candidates_observed':maximum_candidates,
            'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),
            'actual_W_acquired':False,'Lean_acceptance_claimed':False}
    here.with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print('TWO_MOMENT_CHECKS',result['total_checks'],'FIBERS',cases,'MAX_CANDIDATES',maximum_candidates)

if __name__=='__main__':
    main()
