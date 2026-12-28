#!/usr/bin/env python3
"""Theorem 3 (note tribonacci-periodic-limit-gaps.md, Section 6.2): the explicit family nu_M = (1+beta^{-4M})/2, M >= 1, and its mirror 1-nu_M:
|c(nu_M)| >= beta^{-4(M-1)} (R_B + 2 M R_C) with R_B, R_C > 0 the real coefficients at level 4M-4.  Ball arithmetic (python-flint).
Every M >= 1 is covered: M = 1..8 one by one, M >= 9 by one ball for beta^{-4M} S^{4M}(1,1,1).
Vectors of the contracting plane are kept as y = 2 Re(l a^j r_a) (l a complex ball), so that balls do not grow along the expanding direction.
No arguments; reads and writes no file."""
import sys
sys.dont_write_bytecode = True
from flint import arb, acb, fmpz
from tribonacci_periodic_limit_gaps_chat_bounds import BETA, ALPHA, LA, ABSA, IB, IB2, IB3, bounds, self_test, fmt, outward
self_test()
F=(IB,IB2,IB3); PI=arb.pi()
def S(v): return (v[0]+v[1],v[0]+v[2],v[0])
def Si(v): return (v[2],v[0]-v[2],v[1]-v[2])
def Sn1(n):
    v=(fmpz(1),fmpz(1),fmpz(1))
    for _ in range(n): v=S(v)
    return v
lb=1/(2*IB-IB**2+IB**4)                                    # T_n = lb beta^n + 2 Re(LA alpha^n)
rb=(lb,lb*(IB+IB2),lb*IB)                                  # right eigenvector for beta, f.rb = 1
assert (sum((F[i]*rb[i] for i in range(3)),arb(0))-1).contains(0)
ia=1/ALPHA; WL=(ia,ia**2,ia**3); RA=(acb(1),ALPHA-1,ia)    # left and right eigenvectors for alpha
for t in (ALPHA*RA[0]-(RA[0]+RA[1]),ALPHA*RA[1]-(RA[0]+RA[2]),ALPHA*RA[2]-RA[0]): assert t.real.contains(0) and t.imag.contains(0)
NN=sum((WL[i]*RA[i] for i in range(3)),acb(0))
def coord(y): return sum((WL[i]*y[i] for i in range(3)),acb(0))/NN
def vec(l,j):                                              # S^j y
    c=l*ALPHA**j if j>=0 else l*ia**(-j)
    return tuple(2*(c*RA[i]).real for i in range(3))
def g(M):                                                  # beta^{-4M} S^{4M} 1
    if M<9: s=BETA**(-4*M); return tuple(arb(x)*s for x in Sn1(4*M))
    e=2*abs(LA)*ABSA**(3*(4*M-2)); r=arb(0,(2*e).upper()); return tuple(x+r for x in rb)   # |beta^-n T_n - lb| <= 2|LA| beta^{-3n/2}
def step(r,v):                                             # r(S^{n-1}y) = beta^-1 C(S^n y) r(S^n y), v = S^n y
    c=[v[a].cos_pi() for a in range(3)]; return [(c[0]*r[0]+c[1]*r[1]+c[2]*r[2])*IB, r[0]*IB, r[1]*IB]
def real_vector(l,J=80):                                   # r(y), y with coordinate l
    y=vec(l,J); tot=2*abs(l)*ABSA**J/(1-ABSA)              # sum_{i>=0} |(S^i y)_A| at level J  (r_a has A-component 1)
    r=[]
    for i in range(3):
        e=F[i]*2*PI*(tot+abs(y[i])/2+(abs(y[0])+abs(y[1])+abs(y[2]))/4); r.append(F[i]+arb(0,e.upper()))
    for j in range(J,0,-1): r=step(r,vec(l,j))
    return r
rows=[]
for M in range(1,10):
    l=coord(tuple((x-1)/2 for x in g(M)))                  # S^{4M} y = zeta_M = (beta^{-4M}S^{4M}1 - 1)/2 in E^s
    J0=60; ok=all(abs(vec(l,j)[a])<arb(1)/2 for j in range(-3,J0) for a in range(3))
    ok=ok and 2*abs(l)*ABSA**J0*3<arb(1)/2                 # all later steps
    r=real_vector(l)
    for j in range(0,-4,-1): r=step(r,vec(l,j))            # steps 4M, 4M-1, 4M-2, 4M-3
    X=(arb(1) if M==1 else (g(M-1)[0] if M<9 else g(9)[0]+arb(0,arb("1e-9").upper())))*BETA**(-4)/2     # |nu-1/2| T_{4M-4}
    assert ok and X<arb(1)/2 and r[1]>0 and r[2]>0, M
    rows.append((M,r[1],r[2]))
    print(("M = %d   "%M if M<9 else "M >= 9  ")+"R_B = %s   R_C = %s   |nu-1/2| T_{4M-4} = %s"%(r[1].str(10),r[2].str(10),X.str(8)))
RB=min((arb(x[1].lower()) for x in rows)); RC=min((arb(x[2].lower()) for x in rows))
print("for every M >= 1: R_B >=",outward(RB,8,False),"  R_C >=",outward(RC,8,False))
assert RB>arb(173)/1000 and RC>arb(1158)/10000
print("hence |c(nu_M)| >= (0.173 + 0.2316 M) beta^{-4(M-1)} for every M >= 1")
print("comparison with the direct bounds:   M  (a,b)   |c| beta^{4(M-1)}   0.173 + 0.2316 M")
v=(fmpz(1),fmpz(1),fmpz(1)); allok=True
for M in range(1,13):
    for _ in range(4): v=Si(v)
    m=[(1+x)//2 for x in v]; a,b=int(m[0]-m[2]),int(m[1]-m[2])
    n,mm,tail,c=bounds(a,b); val=abs(c)*BETA**(4*(M-1)); low=arb(173)/1000+arb(2316)/10000*M; allok=allok and val>low
    print(f"   {M:2d}  ({a},{b})  {val.str(12,radius=False)}  {low.str(8,radius=False)}")
print("RESULT:","PASS" if allok else "FAIL"); sys.exit(0 if allok else 1)
