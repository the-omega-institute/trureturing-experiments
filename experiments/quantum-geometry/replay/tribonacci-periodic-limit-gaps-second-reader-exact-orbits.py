#!/usr/bin/env python3
"""Second reader (note tribonacci-periodic-limit-gaps.md, Sections 6.5 and 7.3): exact facts about the two periodic points used by Theorem 6.
Everything in Z[z], z = e(1/q) = primitive root of unity, stored as integer vectors.
  1. S^16 = 1 mod 8 and S^4 = 1 mod 2 (minimal exponents), det S = 1
  2. A_16((3/8)1)^T on the plane {sum Phi_a = 0}: trace^2/det exactly, det a root of unity, irrationality of the angle
  3. A_4((1/2)1)^T and A_16((1/2)1)^T on the same plane: +-(1+P), P != 0, P^2 = 0
  4. the classification of every p/q with q <= 16 (table in Section 6.5), from scratch
No arguments; reads and writes no file; needs mpmath."""
from fractions import Fraction as F
import math
from mpmath import mp, mpf, mpc, expjpi
mp.dps=120
Smat=((1,1,0),(1,0,1),(1,0,0))
def mv(M,v,m=None):
    r=[sum(M[i][j]*v[j] for j in range(3)) for i in range(3)]
    return tuple(x%m if m else x for x in r)
def order(q):
    """least P with S^P = 1 mod q"""
    I=((1,0,0),(0,1,0),(0,0,1)); X=I; P=0
    while True:
        X=tuple(tuple(sum(Smat[i][k]*X[k][j] for k in range(3))%q for j in range(3)) for i in range(3)); P+=1
        if X==tuple(tuple(x%q for x in r) for r in I): return P
ok=True
det=Smat[0][0]*(Smat[1][1]*Smat[2][2]-Smat[1][2]*Smat[2][1])-Smat[0][1]*(Smat[1][0]*Smat[2][2]-Smat[1][2]*Smat[2][0])+Smat[0][2]*(Smat[1][0]*Smat[2][1]-Smat[1][1]*Smat[2][0])
print("det S =",det,"; order of S mod 2:",order(2),"; mod 8:",order(8)); ok&=det==1 and order(2)==4 and order(8)==16
# --- exact arithmetic in Z[x]/(cyclotomic polynomial of order q) through Z[x]/(x^q-1) reduced at the end numerically is avoided:
# we use Z[x]/(Phi_q) with Phi_q computed exactly
def polymul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return r
def polydivexact(a,b):
    a=a[:]; q=[0]*(len(a)-len(b)+1)
    for i in range(len(q)-1,-1,-1):
        c=a[i+len(b)-1]//b[-1]; q[i]=c
        for j,y in enumerate(b): a[i+j]-=c*y
    assert not any(a); return q
def cyclo(n):
    num=[-1]+[0]*(n-1)+[1]
    for d in range(1,n):
        if n%d==0: num=polydivexact(num,cyclo(d))
    return num
class R:
    def __init__(s,q):
        s.q=q; s.phi=cyclo(q); s.d=len(s.phi)-1
        s.pw=[]
        v=[1]+[0]*(s.d-1) if s.d>1 else [1]
        for k in range(q): s.pw.append(tuple(v)); v=s.shift(v)
    def shift(s,v):
        v=[0]+list(v); c=v.pop()
        # x^d = -(phi_0 + ... + phi_{d-1} x^{d-1})
        for i in range(s.d): v[i]-=c*s.phi[i]
        return v
    def mul(s,a,b):
        r=[0]*s.d
        for i,x in enumerate(a):
            if x:
                w=[0]*s.d
                # x * x^i * b
                t=list(b)
                for _ in range(i): t=s.shift(t)
                for k in range(s.d): r[k]+=x*t[k]
        return tuple(r)
    def add(s,a,b): return tuple(x+y for x,y in zip(a,b))
    def sub(s,a,b): return tuple(x-y for x,y in zip(a,b))
    def one(s): return s.pw[0]
    def zero(s): return tuple([0]*s.d)
    def val(s,a): return sum((x*expjpi(mpf(2*k)/s.q) for k,x in enumerate(a)),mpc(0))
def monodromy(p,q):
    """matrix of A_P((p/q)1)^T on {Phi: sum = 0} in the basis e1=(1,0,-1), e2=(0,1,-1): coordinates (Phi_A, Phi_B)"""
    r=R(q); P=order(q); w=(p%q,)*3
    # A = M(S^{P-1}w)...M(w); A^T = M(w)^T M(Sw)^T ... M(S^{P-1}w)^T ; apply the last factor first
    ws=[]
    for _ in range(P): ws.append(w); w=mv(Smat,w,q)
    cols=[]
    for start in ((r.one(),r.zero(),tuple(-x for x in r.one())),(r.zero(),r.one(),tuple(-x for x in r.one()))):
        v=start
        for w in reversed(ws):
            u=r.pw[w[0]%q]
            # M(w)^T v, M = [[1,u,0],[1,0,u],[1,0,0]]
            v=(r.add(r.add(v[0],v[1]),v[2]),r.mul(u,v[0]),r.mul(u,v[1]))
        assert not any(r.add(r.add(v[0],v[1]),v[2]))          # the plane is invariant after a full period
        cols.append(v)
    B=[[cols[0][0],cols[1][0]],[cols[0][1],cols[1][1]]]
    tr=r.add(B[0][0],B[1][1]); dt=r.sub(r.mul(B[0][0],B[1][1]),r.mul(B[0][1],B[1][0]))
    return r,P,B,tr,dt
def classify(p,q):
    r,P,B,tr,dt=monodromy(p,q)
    k=[i for i in range(2*q) if (r.pw[i%q] if i<q else tuple(-x for x in r.pw[i%q]))==dt]
    # det must be +- a power of the root of unity
    assert k,(p,q,dt)
    t2=r.mul(tr,tr); val=(r.val(t2)/r.val(dt)); assert abs(val.imag)<mpf(10)**-20*max(1,abs(val))
    return r,P,B,tr,dt,float(val.real)
r,P,B,tr,dt,x=classify(3,8)
# exact statement: tr^2 = (228 - 160 sqrt2) det,  sqrt2 = z + z^7 = z - z^3
s2=r.sub(r.pw[1],r.pw[3]); assert r.mul(s2,s2)==(2,0,0,0)
rhs=r.mul(r.add(tuple(228*t for t in r.one()),tuple(-160*t for t in s2)),dt)
print("p = 3/8: P =",P,", det =",dt,"(root of unity), tr^2 == (228-160 sqrt2) det exactly:",r.mul(tr,tr)==rhs,", value",x)
ok&=r.mul(tr,tr)==rhs and P==16
print("   228-160 sqrt2 = %.10f in (0,4): elliptic; conjugate 228+160 sqrt2 = %.3f > 4: so 2cos(phi) = +-(10-8 sqrt2) has a conjugate outside [-2,2], phi/pi irrational"%(228-160*2**.5,228+160*2**.5))
ok&=(10-8*2**.5)**2-(228-160*2**.5)<1e-9 and abs(10+8*2**.5)>2
# is B scalar (then it would not be a rotation)?  elliptic with tr^2 != 4 det cannot be scalar
r2,P2,B2,tr2,dt2,x2=classify(1,2)
print("p' = 1/2: P =",P2,", B on (Phi_A,Phi_B) =",[[c[0] for c in row] for row in B2],", tr",tr2[0],"det",dt2[0])
b=[[c[0] for c in row] for row in B2]; sg=1 if tr2[0]>0 else -1; N=[[sg*b[i][j]-(i==j) for j in range(2)] for i in range(2)]
sq=[[sum(N[i][k]*N[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
print("   B = %+d(1+N), N ="%sg,N,", N^2 =",sq); ok&=any(map(any,N)) and not any(map(any,sq))
b16=[[1,0],[0,1]]
for _ in range(4): b16=[[sum(b[i][k]*b16[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
print("   M' = B^4 =",b16)
ok&=b16[0][0]+b16[1][1]==2 and b16!=[[1,0],[0,1]]
print("classification for q <= 16 (p <= q/2, gcd = 1): tr^2/det")
from math import gcd
for q in range(2,17):
    line=[]
    for p in range(1,q//2+1):
        if gcd(p,q)!=1: continue
        r,P,B,tr,dt,x=classify(p,q)
        if abs(x-4)<1e-6:
            # scalar or parabolic?  compare with exact 4 det
            ex=r.mul(tr,tr)==tuple(4*t for t in dt)
            sc=not any(B[0][1]) and not any(B[1][0])
            typ="identity" if sc else "parabolic"; assert ex
        else: typ="elliptic" if x<4 else "hyperbolic"
        line.append(f"{p}/{q}: P={P} {typ} {x:.6g}")
    print("  "+"; ".join(line))
print("RESULT:","as stated" if ok else "FAILED"); raise SystemExit(0 if ok else 1)
