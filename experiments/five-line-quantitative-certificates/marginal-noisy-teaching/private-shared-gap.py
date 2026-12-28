"""Exact replay for the fixed-width private/shared Bayes separation.

Only Python stdlib rational arithmetic. This checks the stated finite
certificates and algebra; the uniform stability proof is in the manuscript.
"""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random

W = range(16)
units = (1, 2, 4, 8)
p = beta = F(1, 8)
r = F(23, 448)
q = [F((73, 7, 1, 1, 1)[s.bit_count()], 112) for s in W]
assert sum(q) == 1 and all(qq > 0 for qq in q)
assert all(sum(q[s] for s in W if s & i) == p for i in units)
checks = 0
for a, b in product(W, repeat=2):
    risks = [(1-beta)*q[a ^ z] for z in W], [beta*q[b ^ z] for z in W]
    val = sum(min(A, B) for A, B in zip(*risks))
    k = (a ^ b).bit_count()
    assert val == (F(1,8), F(11,112), r, r, r)[k]
    assert all((A-B)*896 == int((A-B)*896) for A,B in zip(*risks))
    if k >= 2:
        assert risks[1][b] > risks[0][b] and risks[0][a] > risks[1][a]
        for z in W:
            A,B = risks[0][z], risks[1][z]
            assert (B >= A) == (z == b or ((z^b).bit_count() == 1 and (z^a).bit_count() >= 2))
            assert (B > A) == (z == b)
            checks += 2
    else:
        assert val-r >= F(1,896)
# Direct shared construction, not a numeric LP solution.
shared = [F(0) for _ in W]
for k, prob in [(2,F(27,49)),(3,F(47,147)),(4,F(19,147))]:
    diffs = [d for d in W if d.bit_count() == k]
    def t(z,d):
        j = (z&d).bit_count(); l = (z&(~d)&15).bit_count()
        if k == 2: return F((j,l)==(2,0))
        if k == 3: return F(1) if (j,l)==(3,0) else F(29,47) if (j,l)==(3,1) else F(0)
        return F(j>=3)
    for d,s in product(diffs,W):
        shared[s] += prob/len(diffs)*((1-beta)*t(s,d)+beta*(1-t(s^d,d)))
assert shared == [F(23,224)*s.bit_count() for s in W]
assert sum(q[s]*shared[s] for s in W) == r
# All minority support cliques, strict Bayes-compatible majority supports.
cliques = []
for n in range(1,5):
    for B in combinations(W,n):
        if all((a^b).bit_count()==1 for a,b in combinations(B,2)):
            cliques.append(B)
assert len(cliques) == 16+32 and max(map(len,cliques)) == 2
for B in cliques:
    avail_A = [a for a in W if all((a^b).bit_count()>=2 for b in B)]
    assert avail_A
    if len(B)==2:
        allowed = {s for s in W if all((s^b).bit_count()<=1 for b in B)}
        assert allowed == set(B)
        for a in avail_A:
            for i in units:
                assert (a^i) not in B
        for b,i in product(B,units):
            assert ((b^i) in B) == (i == B[0]^B[1])
# All perturbation laws prove individual affine coefficients.
for s in W:
    k=s.bit_count()
    if k<2: continue
    v=[int(x==s)-sum(int(x==i) for i in units if i&s)+(k-1)*int(x==0) for x in W]
    assert sum(v)==0 and all(sum(v[x] for x in W if x&i)==0 for i in units)
    for sign in [-1,1]:
        P=[q[x]+sign*F(v[x],448) for x in W]
        assert min(P)>=0 and sum(P)==1
        assert all(sum(P[x] for x in W if x&i)==p for i in units)
# Exact affine preimage and sup-norm bound under strict diagonal dominance.
def affine(a,b,s): return a+sum(b[j] for j,i in enumerate(units) if s&i)
def conv(u,f,s): return f[s]+sum(u[j]*f[s^i] for j,i in enumerate(units))
rng=Random(20261229)
for trial in range(1000):
    u=[F(rng.randrange(0,8),40) for _ in units]
    U=sum(u)
    assert U<1
    c=F(rng.randrange(-50,51),13)
    b=[F(rng.randrange(-50,51),11) for _ in units]
    bb=[bi/(1+U-2*ui) for bi,ui in zip(b,u)]
    aa=(c-sum(ui*bi for ui,bi in zip(u,bb)))/(1+U)
    f=[affine(aa,bb,s) for s in W]
    assert all(conv(u,f,s)==affine(c,b,s) for s in W)
    g=[F(rng.randrange(-99,100),19) for s in W]
    assert max(abs(conv(u,g,s)) for s in W)>=(1-U)*max(map(abs,g))
    checks+=17
star=[F(int(s==0)+s.bit_count()-1,7) for s in W]
assert all(star[s]==0 for s in (0,*units)) and sum(star)==F(17,7)
eps=F(448,2000000);eta=F(1,10**8);delta=F(1,10**26);alpha=896*delta/eta**2
assert eps<F(1,4000) and r-F(3,64)==F(1,224)>eps
assert F(5,7)+F(320,3)*eps<F(3,4)
assert 640*eps<F(10,7)
assert eta**2/896>delta and 2*alpha<1
assert delta+32*eta+alpha<F(1,2000000)
print(f'PASS {checks} exact pointwise and affine checks; {len(cliques)} binary support cliques; 16 shared mask coefficients; positive separation > {delta}')
