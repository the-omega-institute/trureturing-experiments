"""Independent exact finite diagnostics of R294's symmetry suppliers.

These checks support the written proof; they are not Lean verification or an
independent replay of any native CM block.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import itertools
import json
import random

B = Path(__file__).parent
assertions = 0

def check(p):
    global assertions
    assertions += 1
    assert p

def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), F())

def action(M, w):
    return [dot(row, w) for row in M]

def product(A, B):
    return [[sum((A[i][k]*B[k][j] for k in range(len(B))), F())
             for j in range(len(B[0]))] for i in range(len(A))]

def mass_moment_cap(v, h, total, moment):
    m, q = min(v), max(v)
    result = []
    for vi, hi in zip(v, h):
        candidates = [hi, total]
        if vi > m:
            candidates.append((moment-m*total)/(vi-m))
        if vi < q:
            candidates.append((q*total-moment)/(q-vi))
        result.append(min(candidates))
    return result

def dual_valid(v, w, i, alpha, beta):
    n = len(v)
    return (all(alpha[j]+beta[j]*v[j] >= (w[j] if i == j else 0)
                for j in range(n))
            and all(alpha[j]+alpha[k]+beta[j]*v[k]+beta[k]*v[j]
                    >= (w[k] if i == j else 0)+(w[j] if i == k else 0)
                    for j in range(n) for k in range(j+1, n)))

# The exact original-Hermitian fixed-weight separation, with a supported knot.
n = 3
Q = [[F(1, 4)]*n for _ in range(n)]
Q2 = product(Q, Q)
Q4 = product(Q2, Q2)
M = [[2*x for x in row] for row in Q4]
v = list(map(F, [1, 2, 3]))
t = list(map(F, [0, 1, 0]))
w = list(map(F, [1, 2, 1]))
b = action(M, [F(1)]*n)
c = action(M, v)
y = action(M, t)
check(M == [[F(27, 128)]*n for _ in range(n)])
check(b == [F(81, 128)]*n)
check(c == [F(81, 64)]*n)
h = [min(ci-bi, 3*bi-ci) for bi, ci in zip(b, c)]
check(h == b)
T, C = dot(b, t), dot(c, t)
u = mass_moment_cap(v, h, T, C)
check(u == [F(81, 256), F(81, 128), F(81, 256)])
old = [bi+hi for bi, hi in zip(b, h)]
new = [bi+ui for bi, ui in zip(b, u)]
check(new == [F(243, 256), F(81, 64), F(243, 256)])
for i, (alpha, beta) in enumerate([
    ([F(1), F(3,2), F(0)], [F(0), F(-1,2), F(0)]),
    ([F(0), F(2), F(0)], [F(0), F(0), F(0)]),
    ([F(0), F(-1,2), F(1)], [F(0), F(1,2), F(0)]),
]):
    check(dual_valid(v, w, i, alpha, beta))
    check(dot(alpha, b)+dot(beta, c) == new[i])
    check(action(M, w)[i] <= new[i])
r = F(5, 6)
d = 2*r*r
slack_new = [d*d*wi-2*ui for wi, ui in zip(w, new)]
slack_old = [d*d*wi-2*ui for wi, ui in zip(w, old)]
check(slack_new == [F(317,10368), F(3439,2592), F(317,10368)])
check(slack_old[0] == slack_old[2] == F(-1561,2592))
check(min(slack_new) > 0 and min(slack_old) < 0)
check(F(3,4) < r)  # Q's nonzero eigenvalue is 3/4.
check(all(d*d >= 2*bi for bi in b))  # All-ones already passes: no optimized gain.

# Individual row maxima are sharp for the symmetric moment polytope here.
for s in [F(3,4), F(1), F(3,2)]:
    X = [[s,3-2*s,s],[3-2*s,4*s-3,3-2*s],[s,3-2*s,s]]
    check(min(itertools.chain.from_iterable(X)) >= 0)
    check(action(X,[F(1)]*3) == [F(3)]*3)
    check(action(X,v) == [F(6)]*3)
    check(action(X,w) == [6-2*s,4*s,6-2*s])

# Boundary cases include zero total, zero rows, equal v and repeated extrema.
check(mass_moment_cap([F(2)]*2, [F(5),F(7)], F(0),F(0)) == [0,0])
check(mass_moment_cap([F(2)]*2, [F(5),F(7)], F(3),F(6)) == [3,3])
check(mass_moment_cap(list(map(F,[1,1,3])), list(map(F,[4,4,4])), F(2),F(3))
      == [F(3,2),F(3,2),F(1,2)])

rng = random.Random(294)
random_instances = 0
concave_instances = 0
energy_adjacent_mixtures = 0
for n in range(1, 7):
    for trial in range(80):
        M = [[F(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i,n):
                M[i][j] = M[j][i] = F(rng.randrange(6), rng.randrange(1,5))
        v = [F(rng.randrange(1,8)) for _ in range(n)]
        b = action(M,[F(1)]*n)
        c = action(M,v)
        t = [F(rng.randrange(6), rng.randrange(1,5)) for _ in range(n)]
        y = action(M,t)
        h = [yi+F(rng.randrange(3),rng.randrange(1,4)) for yi in y]
        total, moment = dot(b,t), dot(c,t)
        check(total == sum(y))
        check(moment == dot(v,y))
        u = mass_moment_cap(v,h,total,moment)
        for yi,ui,hi in zip(y,u,h):
            check(0 <= yi <= ui <= hi)
        # Global energy, pair capacities, and endpoint local-moment capacities.
        m, q = min(v), max(v)
        E = sum((vi*vi*bi-vi*ci for vi,bi,ci in zip(v,b,c)),F())
        edgeE = sum((M[i][j]*(v[i]-v[j])**2
                     for i in range(n) for j in range(i+1,n)),F())
        check(E == edgeE and E >= 0)
        for i in range(n):
            for j in range(n):
                check(M[i][j] <= min(b[i],b[j]))
                if v[i] != v[j]:
                    check(M[i][j]*(v[i]-v[j])**2 <= E)
                if v[i] > m:
                    check(M[i][j]*(v[i]-m) <= c[j]-m*b[j])
                if v[i] < q:
                    check(M[i][j]*(q-v[i]) <= q*b[j]-c[j])
        # A signed affine/global-energy dual embeds in the full symmetric dual.
        w = [F(rng.randrange(1,8),rng.randrange(1,4)) for _ in range(n)]
        for i in range(n):
            beta0 = F(rng.randrange(-3,4),2)
            lam = F(rng.randrange(4),3)
            a0 = max(w[j]-beta0*v[j]-lam*(v[j]-v[i])**2 for j in range(n))
            alpha = [lam*vj*vj+(a0 if j==i else 0) for j,vj in enumerate(v)]
            beta = [-lam*vj+(beta0 if j==i else 0) for j,vj in enumerate(v)]
            check(dual_valid(v,w,i,alpha,beta))
            upper = dot(alpha,b)+dot(beta,c)
            check(upper == a0*b[i]+beta0*c[i]+lam*E)
            check(action(M,w)[i] <= upper)
        random_instances += 1

        # Supported concave profiles: adjacent interpolation both maximizes
        # their expectation and minimizes the quadratic edge-energy cost.
        support = sorted(set(v))
        if len(support) < 2:
            continue
        values = {}
        slope = F(rng.randrange(-2,4))
        value = F(5)
        values[support[0]] = value
        for k in range(1,len(support)):
            slope -= F(rng.randrange(4),rng.randrange(1,4))
            value += slope*(support[k]-support[k-1])
            values[support[k]] = value
        shift = 1-min(values.values())
        values = {x:z+shift for x,z in values.items()}
        f = [values[x] for x in v]
        for i in range(n):
            if not b[i]:
                check(not c[i] and all(not x for x in M[i]))
                continue
            mu = c[i]/b[i]
            if mu in values:
                adjacent = {mu:b[i]}
            else:
                low = max(x for x in support if x < mu)
                high = min(x for x in support if x > mu)
                adjacent = {low:b[i]*(high-mu)/(high-low),
                            high:b[i]*(mu-low)/(high-low)}
            best = sum((z*values[x] for x,z in adjacent.items()),F())
            cost = sum((z*(x-v[i])**2 for x,z in adjacent.items()),F())
            check(sum(adjacent.values()) == b[i])
            check(sum((x*z for x,z in adjacent.items()),F()) == c[i])
            actual_cost = sum((M[i][j]*(v[j]-v[i])**2 for j in range(n)),F())
            check(cost <= actual_cost <= E)
            check(action(M,f)[i] <= best)
            for x,z in adjacent.items():
                check(z*(x-v[i])**2 <= E)  # All individual energy caps survive.
            # Check every support-pair extremal moment distribution independently.
            for x in support:
                for z in support:
                    if x >= z or not x <= mu <= z:
                        continue
                    a = b[i]*(z-mu)/(z-x)
                    beta = b[i]*(mu-x)/(z-x)
                    pair_value = a*values[x]+beta*values[z]
                    pair_cost = a*(x-v[i])**2+beta*(z-v[i])**2
                    check(pair_value <= best)
                    check(cost <= pair_cost)
            energy_adjacent_mixtures += 1
        concave_instances += 1

result = dict(status='pass',assertions=assertions,random_symmetric_instances=random_instances,
              concave_profile_instances=concave_instances,
              adjacent_mixture_energy_audits=energy_adjacent_mixtures,
              fixed_weight_example=dict(Q='J3/4',M='27 J3/128',v=['1','2','3'],
                  weight=['1','2','1'],radius='5/6',
                  symmetry_gate_slacks=list(map(str,slack_new)),
                  old_endpoint_gate_slack=str(slack_old[0]),
                  all_ones_already_passes=True,optimized_gain_claim=False),
              global_energy_alone_concave_gain=False,
              simple_cap_sharpness='exact for one target cap plus mass/moment; not full box/symmetric realization',
              Lean_verified=False,native_CM_blocks_replayed=0,
              implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'symmetry_review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
