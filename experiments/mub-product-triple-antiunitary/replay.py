#!/usr/bin/env python3
"""Exact cyclotomic and monomial controls for a standard MUB triple."""
from itertools import permutations
# Z[z]/(z^4-z^2+1), z=primitive 12th root.
O=(0,0,0,0);ONE=(1,0,0,0);Z=(0,1,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,k):return tuple(x*k for x in a)
def mul(a,b):
    p=[0]*7
    for i,x in enumerate(a):
        for j,y in enumerate(b):p[i+j]+=x*y
    for i in range(6,3,-1):
        # z^i = z^(i-2)-z^(i-4)
        p[i-2]+=p[i];p[i-4]-=p[i]
    return tuple(p[:4])
powers=[ONE]
for _ in range(12):powers.append(mul(powers[-1],Z))
assert powers[12]==ONE
def root(n):return powers[n%12]
def conj(a):
    out=O
    for i,x in enumerate(a):out=add(out,scale(root(-i),x))
    return out
def norm(a):return mul(a,conj(a))
def inner(A,B,j,k):
    out=O
    for r in range(6):out=add(out,mul(conj(A[r][j]),B[r][k]))
    return out
Dexp=lambda r:3*(r%2)+4*(r%3)**2
F=[[root(2*r*c) for c in range(6)] for r in range(6)]
DF=[[root(Dexp(r)+2*r*c) for c in range(6)] for r in range(6)]
for M in (F,DF):
    assert all(norm(M[r][c])==ONE for r in range(6) for c in range(6))
    for j in range(6):
        for k in range(6):
            assert inner(M,M,j,k)==(scale(ONE,6) if j==k else O)
for j in range(6):
    for k in range(6):assert norm(inner(F,DF,j,k))==scale(ONE,6)
# Test affine character criterion independently over every row permutation.
chars=[tuple((t*r)%6 for r in range(6)) for t in range(6)]
def char6(exps):
    return tuple((x-exps[0])%6 for x in exps) in chars
char12=[tuple((2*t*r)%12 for r in range(6)) for t in range(6)]
def ischar12(exps):
    return tuple((x-exps[0])%12 for x in exps) in char12
affine=[]
for pi in permutations(range(6)):
    if char6(tuple(-x%6 for x in pi)):
        a=(pi[1]-pi[0])%6;b=pi[0]
        assert a in (1,5) and all(pi[r]==(a*r+b)%6 for r in range(6))
        affine.append(pi)
assert len(affine)==12
pair_count=kramers_count=third_count=0
for pi in affine:
    for t in range(6):
        pair_count+=1
        # normalized monomial phase d_r = z^(2 t r), global phase cancels.
        for c in range(6):
            assert ischar12([2*t*r-2*pi[r]*c for r in range(6)])
        if all(pi[pi[r]]==r and (2*t*(r-pi[r]))%12==6 for r in range(6)):
            kramers_count+=1
        # c=0 test for D F ray. D_r D_pi(r) must be a 6th-root character up to constant.
        if ischar12([Dexp(r)+Dexp(pi[r]) for r in range(6)]):
            third_count+=1
assert pair_count==72 and kramers_count==6 and third_count==0
print("108 exact Gram/relative entries PASS; 720 permutations, 12 affine monomials, 72 pair antiunitaries, 6 Kramers candidates, ZERO common triple antiunitaries")
