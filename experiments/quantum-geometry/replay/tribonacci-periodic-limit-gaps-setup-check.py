#!/usr/bin/env python3
"""Floating-point checks of Section 5 of the note tribonacci-periodic-limit-gaps.md.
(1) Phi_a(y), y any point of E^s (not only labels), from the matrix recursion = (1/N) sum_{j<N, W_j=a} e(y . l(p_j)),
    l(p_j) = letter counts of the prefix of length j: the Fourier transform of the uniform measure on the pieces of the Rauzy fractal.
(2) the integer Laurent polynomials Q_n: Q_n . v_n = 0 for the block sums v_n, and |Q_n| ~ beta^{n/2} when c != 0.
No arguments; reads and writes no file; needs numpy and python-flint."""
import sys
sys.dont_write_bytecode = True
import numpy as np, cmath, math
from tribonacci_periodic_limit_gaps_chat_bounds import bounds, nu_float
beta=1.8392867552141612; f=np.array([1/beta,1/beta**2,1/beta**3]); e=lambda t: cmath.exp(2j*math.pi*t)
A,B,C=np.zeros(1,np.int8),np.array([0,1],np.int8),np.array([0,1,0,2],np.int8)
while len(C)<3_000_000: A,B,C=B,C,np.concatenate([C,B,A])
W=C; N=len(W); cnt=np.array([np.cumsum(W==a)-(W==a) for a in range(3)]).T.astype(float)
S=lambda y:(y[0]+y[1],y[0]+y[2],y[0])
rng=np.random.default_rng(3)
print("(1) y in E^s, recursion against the direct average, N =",N); w1=w3=0
for _ in range(4):
    y=rng.normal(size=3)*2; y=y-f*(f@y)/(f@f)    # f.y = 0
    # projection keeps y in E^s; the unstable part created by rounding is removed at every step
    P=np.eye(3,dtype=complex); z=y.copy()
    for _ in range(80): u=e(z[0]); P=np.array([[1,u,0],[1,0,u],[1,0,0]])@P/beta; z=np.array(S(z)); z=z-f*(f@z)/(f@f)
    ph=np.exp(2j*np.pi*((cnt@y)%1.0)); d=np.array([ph[W==a].sum()/N for a in range(3)]); p=f@P
    print("   y =",np.round(y,4)," |Phi| =",np.round(np.abs(p),7)," largest |difference| = %.1e"%np.abs(p-d).max()); w1=max(w1,np.abs(p-d).max())
print("(2) Q_0=(1,-2,1), Q_{n+1} = (u' y, u' w, x-u'(y+w)), u'=conj e(nu T_n): |Q_n| beta^{-n/2} at n = 10,20,30,40 (exact phases mod 1 from 200-bit arithmetic)")
from flint import arb,ctx
for (a,b) in ((0,1),(3,-5),(8,10),(24,-30),(5,-105)):
    ctx.prec=200; nu=nu_float(a,b); T=[1,2,4]
    while len(T)<60: T.append(T[-1]+T[-2]+T[-3])
    x,y,w=1+0j,-2+0j,1+0j; v=np.array([2,1,0],dtype=complex); r=[]; mx=0
    for n in range(41):
        if n%10==0 and n: r.append(math.sqrt(abs(x)**2+abs(y)**2+abs(w)**2)*beta**(-n/2))
        mx=max(mx,abs(x*v[0]+y*v[1]+w*v[2])/(np.abs(v).max()*max(abs(x),abs(y),abs(w))))
        t=nu*T[n]; t=float((t-t.floor()).mid()); u=e(t); uc=u.conjugate()
        x,y,w=uc*y,uc*w,x-uc*(y+w); v=np.array([v[0]+u*v[1],v[0]+u*v[2],v[0]])
    print(f"   ({a},{b}) |c|={float(abs(bounds(a,b)[3]).mid()):.3e}:",["%.4g"%t for t in r]," Q_n . v_n = 0 up to %.1e"%mx); w3=max(w3,mx)
ok=w1<N**-.5 and w3<1e-8
print("RESULT:","as stated" if ok else "FAILED"); sys.exit(0 if ok else 1)
