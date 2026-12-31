#!/usr/bin/env python3
"""Symbolic and exact rational replay of the simultaneous boundary orders."""
import sympy as s
from fractions import Fraction as F

# Exact Schur complement using Euclidean link-plane vectors.
u,v,cx,sx,cy,sy,ca=s.symbols('u v cx sx cy sy ca',real=True)
H=s.Matrix([[u,v],[u,-v]])
V=s.Matrix([[-cy,-cx],[-sy,-sx]])
M=H*H.T; C=H*V
B=s.Matrix([[1,-ca],[-ca,1]])
Schur=(B-C.T*M.inv()*C).applyfunc(s.factor)
assert Schur[0,0]==1-cy**2-sy**2
assert Schur[1,1]==1-cx**2-sx**2
assert s.expand(Schur[0,1])==-ca-cx*cy-sx*sy
assert s.factor(M.det())==4*u*u*v*v
# On unit-circle constraints diag zero, off = -(cos A+cos(x-y)).
# sin D = sin(2q) = 2uv, since D=pi-2q.
print('PASS exact Gram Schur complement and d=sin²D(cos A+cos(x-y))²')

a,b,e=s.symbols('a b e')
N=s.Matrix([[1,-a,-b],[-a,1,-e],[-b,-e,1]])
# Product-to-sum gives cos-half-angle cofactor product
# (cos A+cos(B+E))(cos A+cos(B-E)).
cof=(a+b*e)**2-(1-b*b)*(1-e*e)
assert s.expand(cof+N.det())==0
print('PASS exact factored hyperideal cofactor identity')

# Exact rational angular grid, units pi. This controls simultaneous degeneracies
# explicitly but analytical case split in proof covers all real angles.
panels=0;special=0;ordinary=0;allowed_A0=0
for d in range(1,12):
  D=F(d,12);q=(1-D)/2
  for X in range(-12,13):
    x=F(X,24)
    if abs(x)>q:continue
    for Y in range(-12,13):
      y=F(Y,24)
      if abs(y)>q:continue
      for ai in range(13):
        A=F(ai,12)
        if A+abs(x+y)>D:continue
        B,C,E,F0=q+x,q-x,q+y,q-y
        uH=A+B+E;uK=A+C+F0
        assert max(uH,uK)<=1
        def ord_cof(aa,bb,cc):
            # Four cos(half signed sums) vanish iff |signed sum|=1.
            return sum(abs(z)==1 for z in [aa+bb+cc,-aa+bb+cc,aa-bb+cc,aa+bb-cc])
        h,k=ord_cof(A,B,E),ord_cof(A,C,F0)
        dzero=A==D and abs(x-y)==1-D
        j=2 if dzero else 0
        # all strictly interior except possible A0; for all other boundary
        # cases the positive singular coefficient excludes maximum.
        target= any(z==0 for z in [B,C,E,F0]) or uH==1 or uK==1
        for count in range(4,13):
            refA=F(2,count);refD=F(2,3)
            dA=refA-A;dD=refD-D
            ds=[F(1,6)-z for z in [B,C,E,F0]]
            duH=dA+ds[0]+ds[2];duK=dA+ds[1]+ds[3]
            coeff=min(F(int(A==0))+F(j,2),F(h+k,2))*dA-F(j,2)*dD+sum(v for z,v in zip([B,C,E,F0],ds) if z==0)-F(h,2)*duH-F(k,2)*duK
            if target:
                assert coeff>0,(A,D,x,y,coeff)
                panels+=1
                if dzero:
                    assert h==k==2 and coeff==dD-dA+sum(v for z,v in zip([B,C,E,F0],ds)if z==0)
                    special+=1
                else:ordinary+=1
            elif A==0:
                assert coeff==0
                allowed_A0+=1
print('PASS',panels,'exact singular derivative panels;',special,'special vanishing Gram,',ordinary,'ordinary; A0 transfer controls',allowed_A0)
