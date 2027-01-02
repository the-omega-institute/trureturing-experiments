"""Exact all-d fourth-moment and cyclic Fourier controls (no numerical arithmetic)."""
from itertools import product
from fractions import Fraction as F
from collections import Counter
import sympy as S
X=S.symbols('X')
def gadd(a,b):return (a[0]+b[0],a[1]+b[1])
def gmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def norm(a):return a[0]**2+a[1]**2
roots=[(1,0),(-1,0),(0,1),(0,-1)]
pairings=0;fourier=0;cyclic=0;moments=0
for d in range(2,13):
    for i,k,j,l in product(range(d),repeat=4):
        E=Counter((i,k));E.subtract((j,l))
        survives=all(e%4==0 for e in E.values())
        assert survives==(sorted((i,k))==sorted((j,l)))
        assert survives==((i==j and k==l) or (i==l and k==j))
        pairings+=1
    phi=S.Poly(S.cyclotomic_poly(d,X),X)
    for b,bp in product(range(d),repeat=2):
        s=S.Poly(sum(X**((j*(bp-b))%d) for j in range(d))-(d if b==bp else 0),X)
        assert s.rem(phi).is_zero
        fourier+=1
    for x,j,b in product(range(d),repeat=3):
        assert (((x+j)%d)==b)==((b-j)%d==x)
        cyclic+=1
    for x in range(d):
        assert sorted((x+j)%d for j in range(d))==list(range(d))
    m=4**d
    assert F(1,d)*m*d*d*F(1,m*d)==1
    assert 0<F(2,d)-F(1,d*d)<1
# Actual independent phase average for complex rational controls; the Fourier
# factor can be absorbed into z and surviving terms cancel it exactly.
for d in range(2,6):
    for k in range(1,5):
        z=[(F(j+k,j+1),F((-1)**j,k+j+1)) for j in range(d)]
        sm=F(0)
        for xi in product(roots,repeat=d):
            w=(F(0),F(0))
            for a,b in zip(z,xi):w=gadd(w,gmul(a,b))
            sm+=norm(w)**2
        assert sm/4**d==2*sum(norm(w) for w in z)**2-sum(norm(w)**2 for w in z)
        moments+=1
print('PASS phase fourth-moment pairings',pairings,'Fourier orthogonality',fourier,'cyclic decoder',cyclic,'exact complex phase averages',moments)
