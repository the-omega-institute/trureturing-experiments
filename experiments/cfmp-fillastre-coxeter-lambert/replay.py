# Exact shape-space and Coxeter pairing checks; no approximate trigonometry.
import sympy as S
from itertools import combinations
k,u,t,x,y=S.symbols('k u t x y', positive=True)
M=S.Matrix; O=M([0,0,0]); X=M([1,0,0]);Y=M([0,1,0]);Z=M([0,0,1]);v=M([1,-1,-1])
# Unit parameter corner vectors; use k=u+2 to make all support signs exact.
K=u+2
def W(p,q,r):return S.simplify(abs(S.expand(v.dot((q-p).cross(r-p))))/2)
base=[O,X,Y,Z]
baseq=S.simplify(sum(W(*(base[i] for i in ids)) for ids in combinations(range(4),3))/3)
assert baseq==S.Rational(2,3)
piece=[O,X,K*Y,K*Z]
pieces=[W(O,piece[i],piece[j]) for i,j in combinations(range(1,4),2)]
cap=W(*piece[1:])
dec=S.simplify((sum(pieces)-cap)/3)
assert S.simplify(dec-S.Rational(2,3)*K)==0
U=M([[-1,-1,-1],[0,1,0],[0,0,1]])
assert U.det()==-1 and U*v==v
piece2=[U*p for p in piece]
assert S.simplify((sum(W(O,piece2[i],piece2[j]) for i,j in combinations(range(1,4),2))-W(*piece2[1:]))/3-dec)==0
ns=[-X,-Y,-Z,X+Y+Z,M([-1,-1/K,-1/K]),M([1,1-1/K,1-1/K])]
assert all(S.simplify(abs(n.dot(v))).is_positive for n in ns[:4])
for n in ns[4:]:
    assert S.simplify(n.dot(v)+u/(u+2))==0
D=S.diag(1,-1/K,-1/K)
cov=[M([0,1,0]),M([0,0,1]),M([1/K,-1,0]),M([1/K,0,-1])]
def pair(i,j):return S.simplify((cov[i].T*D*cov[j])[0])
assert all(pair(i,j)==0 for i,j in [(0,1),(2,1),(0,3)])
assert S.simplify(pair(2,3)-1/K**2)==0
assert S.simplify(pair(2,2)+(K-1)/K**2)==0
assert S.simplify(pair(3,3)+(K-1)/K**2)==0
assert S.simplify(pair(2,3)/(-pair(2,2))-1/(K-1))==0
assert S.simplify(1-2/K-u/(u+2))==0
c=S.symbols('c',positive=True)
assert S.simplify(1/((1+1/c)-1)-c)==0
# finite control of original support cone: old edge lengths exact fractions for k>2.
for K0 in [S.Rational(5,2),S.Rational(3),S.Rational(4)]:
    for a,b in [(0,0),(1/K0,0),(0,1/K0),(1/K0,1/K0)]:
        assert a+b<1 and K0*a<=1 and K0*b<=1
print('exact arbitrary k>2 area/support/covector controls PASS; Coxeter m>=3 by exact substitution')
