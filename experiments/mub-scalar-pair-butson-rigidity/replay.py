#!/usr/bin/env python3
"""Exact order-six scalar enumeration and structural sign/normalization controls.

No numerical optimization, external classification, or floating arithmetic.
The proof in SCALAR_PAIR_BUTSON_RIGIDITY.md establishes why the finite
cyclotomic and trace tests are necessary at every physical rank.
"""
from collections import Counter
from itertools import combinations, product

# Literal Z[zeta_12], zeta^4 = zeta^2 - 1.
ZERO = (0, 0, 0, 0)
POW = [(1, 0, 0, 0)]
for _ in range(1, 13):
    a, b, c, d = POW[-1]
    POW.append((-d, a, b+d, c))
assert POW.pop() == POW[0]
def zsum(exponents):
    return tuple(sum(POW[k % 12][i] for k in exponents) for i in range(4))

# zsum consumes its argument four times, so always pass a list or tuple.
rows = []
row_tests = 0
for tail in product(range(12), repeat=5):
    row_tests += 1
    row = (0,) + tail
    if sum(row) % 6 == 0 and zsum(row) == ZERO:
        rows.append(row)
assert row_tests == 12**5 == 248832
assert len(rows) == 610

adj = [set() for _ in rows]
pair_tests = 0
for i, j in combinations(range(len(rows)), 2):
    pair_tests += 1
    diffs = [a-b for a,b in zip(rows[i],rows[j])]
    if zsum(diffs) == ZERO:
        adj[i].add(j)
        adj[j].add(i)
assert pair_tests == 185745
assert sum(map(len,adj)) == 2*3375

cumulative = []
survivors = []
clique_count = 0
def enumerate_cliques(L, S):
    global clique_count
    if len(L) == 5:
        clique_count += 1
        H = [(0,)*6] + [rows[i] for i in L]
        # Independent direct row/column orthogonality for each clique.
        for s,t in combinations(range(6),2):
            assert zsum([H[s][c]-H[t][c] for c in range(6)]) == ZERO
            assert zsum([H[c][s]-H[c][t] for c in range(6)]) == ZERO
        assert all(sum(row)%6 == 0 for row in H)
        if all(sum(H[r][c] for r in range(6))%6 == 0 for c in range(6)):
            survivors.append(H)
        return
    for i in sorted(S):
        S2 = {j for j in S & adj[i] if j > i}
        if len(S2) >= 4-len(L):
            enumerate_cliques(L+[i], S2)
for i,row in enumerate(rows):
    if tuple(sorted(row[1:])) == row[1:]:
        # Do NOT restrict the second-row index relative to the four others.
        enumerate_cliques([i],adj[i])
        cumulative.append((row,clique_count,len(survivors)))
assert cumulative == [
    ((0,0,0,6,6,6),18,6),
    ((0,0,3,6,6,9),24,10),
    ((0,0,4,4,8,8),50,16),
    ((0,1,2,6,7,8),51,16),
    ((0,1,5,6,7,11),52,16),
    ((0,2,4,6,8,10),55,17),
    ((0,3,3,6,9,9),61,21),
    ((0,4,5,6,10,11),62,21),
]
assert clique_count == 62 and len(survivors) == 21
# Independently enumerate every four-subset of the fixed row's neighbors.
# This is separate from the graph-intersection recursive pruning.
secondary = []
for i,row in enumerate(rows):
    if tuple(sorted(row[1:])) != row[1:]:
        continue
    for Q in combinations(sorted(adj[i]), 4):
        if all(s in adj[t] for s,t in combinations(Q,2)):
            secondary.append((i,)+Q)
assert len(secondary) == 62
second_survivors = []
for L in secondary:
    H = [(0,)*6]+[rows[i] for i in L]
    if all(sum(H[r][c] for r in range(6))%6 == 0 for c in range(6)):
        second_survivors.append(H)
assert second_survivors == survivors

# Literal matrices M_ab from separate one-entry formula and trace formula.
allowed = {(k,0,0,0) for k in (36,16,-4)}
fail = Counter()
trace_tests = 0
matrix_tests = 0
for H in survivors:
    bad = []
    for a,b in product(range(6),repeat=2):
        T = zsum([2*H[a][b]+2*H[s][c]-2*H[a][c]-2*H[s][b]
                  for s,c in product(range(6),repeat=2)])
        M = [[zsum([2*H[a][b]+H[i][c]+H[j][c]
                    -2*H[a][c]-2*H[j][b] for c in range(6)])
              for j in range(6)] for i in range(6)]
        direct = tuple(sum(M[s][s][i] for s in range(6)) for i in range(4))
        assert direct == T
        trace_tests += 1
        matrix_tests += 36
        if T not in allowed:
            bad.append((a,b,T))
    assert bad
    fail[bad[0]] += 1
assert trace_tests == 21*36 == 756
assert fail == Counter({(0,0,(12,0,0,0)):17,
                        (0,0,(6,0,0,0)):2,
                        (0,1,(12,0,0,0)):2})

# Exact sign-Hadamard controls: for real H all squared phases are 1,
# hence the literal product formula gives M_ab = H H^T = n I.
real_controls = 0
for n in (2,4,8,16,32):
    # use binary-character dot product, not ordinary multiplication
    H = [[(-1)**((a&b).bit_count()) for b in range(n)] for a in range(n)]
    for i,j in product(range(n),repeat=2):
        assert sum(H[i][c]*H[j][c] for c in range(n)) == n*(i==j)
        real_controls += 1

# Modular characteristic-polynomial comparison: for p odd, p^m>=5,
# t^(n-q)(t-4)^q differs from t^n for every positive q by the
# nonzero coefficient (-4)^q of its lowest-degree term.
modular_controls = 0
for p,m in [(3,2),(3,3),(5,1),(5,2),(7,1),(11,1),(13,1)]:
    n=p**m
    # Phi_{2p^m}(-1)=Phi_{p^m}(1)=p.
    assert sum((-(-1))**(j*p**(m-1)) for j in range(p)) == p
    for q in range(1,(n-2)//2+1):
        assert pow(-4,q,p) != 0
        modular_controls += 1

# Projection-difference and trace controls at actual balanced A.
# A is diagonal with equally many +1 and -1 eigenvalues. On matrix
# units the spectral difference equals (L_A+R_A)/2 coefficientwise.
# Every signed permutation unitary U has normalized trace of
# U* A U and U*U A equal to zero; test literal permutations.
spectral_controls = 0
unitary_trace_controls = 0
for r in (2,4,8,16):
    signs = [1]*(r//2)+[-1]*(r//2)
    for i,j in product(range(r),repeat=2):
        spectral = int(signs[i]==signs[j]==1)-int(signs[i]==signs[j]==-1)
        assert 2*spectral == signs[i]+signs[j]
        spectral_controls += 1
    for t in range(r):
        for mask in range(r):
            # entries are +-1 at (permutation(j),j)
            perm = [(j+t)%r for j in range(r)]
            d = [(-1)**((mask&j).bit_count()) for j in range(r)]
            assert sum(d[j]*signs[perm[j]]*d[j] for j in range(r)) == 0
            assert sum(d[j]*d[j]*signs[j] for j in range(r)) == 0
            unitary_trace_controls += 1

# Exact arbitrary complex antiunitary composition control in Gaussian integers.
# Z[i] represented by integer pairs; all operations below are exact.
def gadd(x,y):return (x[0]+y[0],x[1]+y[1])
def gmul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def gconj(x):return (x[0],-x[1])
def gsum(xs):
    s=(0,0)
    for x in xs:s=gadd(s,x)
    return s
def mm(A,B):
    return [[gsum(gmul(x,y) for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def star(A):return [[gconj(x) for x in col] for col in zip(*A)]
def T(w,X):return mm(mm(w,star(X)),w)
def U(p,d):return [[d[j] if i==p[j] else (0,0) for j in range(len(p))] for i in range(len(p))]
composition_controls = 0
phases=((1,0),(0,1),(-1,0),(0,-1))
for r in (2,4):
    for a,b,c in product(range(r),repeat=3):
        y=U([(j+a)%r for j in range(r)],[phases[(j+b)%4]for j in range(r)])
        z=U([(j+b)%r for j in range(r)],[phases[(2*j+c)%4]for j in range(r)])
        X=U([(j+c)%r for j in range(r)],[phases[(3*j+a)%4]for j in range(r)])
        W=mm(star(z),y)
        assert mm(star(y),T(y,T(z,mm(y,X))))==mm(mm(W,X),W)
        composition_controls += 1

print("PASS exact cyclotomic enumeration")
print("rows tested",row_tests,"candidate rows",len(rows),"row pairs",pair_tests,"edges",3375)
print("sorted patterns",len(cumulative),"cliques",clique_count,"column-product passes",len(survivors))
print("independent four-subset enumeration",len(secondary))
print("trace tests",trace_tests,"literal matrix entries",matrix_tests,"first failures",dict(fail))
print("real sign-Hadamard entries",real_controls,"modular coefficient controls",modular_controls)
print("spectral projection entries",spectral_controls,"unitary trace controls",unitary_trace_controls,
      "Gaussian antiunitary compositions",composition_controls)
