"""Exact formal noncommutative words and universal constant arithmetic."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations

# Variable t exponents tracked formally. A word only reduces adjacent idempotents.
def word(w):
    u=[]
    for x in w:
        if not u or x!=u[-1]:u.append(x)
    return tuple(u)
def add(*ps):
    r=defaultdict(int)
    for p in ps:
        for w,v in p.items():r[w]+=v
    return {w:v for w,v in r.items() if v}
def mul(p,q):
    r=defaultdict(int)
    for (w,t),x in p.items():
        for (v,s),y in q.items():r[word(w+v),t+s]+=x*y
    return {w:v for w,v in r.items() if v}
def term(w,t=0,k=1):return {(word(w),t):k}
def scale(p,k):return {w:v*k for w,v in p.items() if v*k}
def E(i,j):return add(term((i,j,i)),term((i,),1,-1))

for i,j,k in permutations(range(3)):
    paths=[(i,a,b,j) for a in range(3) for b in range(3) if i!=a and a!=b and b!=j]
    assert len(paths)==3
    actual=add(*(term(p) for p in paths),term((i,j),1,-3))
    proposed=add(mul(E(i,j),term((j,))),mul(term((i,)),E(j,k)),mul(E(i,k),term((j,))))
    assert actual==proposed
    paths=[(i,a,b,i) for a in range(3) for b in range(3) if i!=a and a!=b and b!=i]
    assert len(paths)==2
    assert add(*(term(p) for p in paths),term((i,),2,-2))==add(term((i,j,k,i)),term((i,k,j,i)),term((i,),2,-2))
# Compressed pair identity in free idempotent algebra.
X=term((0,));Y=term((1,));S=add(X,Y);S2=mul(S,S);S3=mul(S2,S)
f2=add(S3,scale(S2,-2),S,term((0,),1,-1),term((1,),1,-1))
R=term((0,1,0));lhs=mul(mul(X,f2),X)
rhs=mul(add(R,term((0,),1,-1)),add(R,X))
assert lhs==rhs
# Every bound is valid uniformly t in (0,1/2]; use rational extrema, no floating acceptance.
assert 3*2**2+2*2*2+1==21
assert 4*3**3+3*3*3**2+3*2*3+1==208
assert 3**4+3*3**3+3*3**2+3==192
# sqrt(2)+sqrt(6)<4: square both sides, 8+2sqrt(12)<16.
assert 12<16
pair=4*21+3; offdiag=3*(pair+1); triple=2*(4*208+192)+2*9*offdiag
assert pair==87 and offdiag==264 and triple==6800
assert pair+9+F(1,2)<=97 and triple+32+2*F(1,2)**2<=6840
for m in range(1,101):assert sum(1+2*l for l in range(m))==m*m
print('PASS: six oriented offdiag and six diagonal walk identities, free idempotent pair compression, uniform constants, 100 telescoping lengths')
