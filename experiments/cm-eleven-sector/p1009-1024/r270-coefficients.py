"""Exact p=1009..1024 interval coefficient producer for eleven phase sectors; no positivity claim.

All acceptance uses integers and rational intervals; no floating FFT/eigenvalue.
A finite noncommutative block-Toeplitz square retains endpoint corrections.
The exact C++ helper uses bounded signed-64 products and signed-128 row sums.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import hashlib, importlib.util, json, sys, time, subprocess, struct
import numpy as np
B=Path(__file__).parent
spec=importlib.util.spec_from_file_location('intervals',B/'r85-complete-integrals.py')
o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o)
start=time.monotonic()
N,M,m,K=512,1024,524288,149999
D,W=2**20,2**25
sample=True
carriers=list(range(1009,1025))
P=len(carriers)
sectors=list(range(-5,6))
L=len(sectors)
pi=o.pi_box();T=o.scale(pi,F(m,5));h=F(10,m)
poly=[o.box(F((-1)**j,factorial(2*j))) for j in range(21)]
tail=o.box(F(4**42,factorial(42)))[1]
def cosbox(x):
    j=(x[0]+x[1]+pi[0]+pi[1])//(2*(pi[0]+pi[1]))
    y=o.sub(x,o.scale(pi,2*j));assert max(map(abs,y))<4*o.S
    y2=o.mul(y,y);v=poly[-1]
    for c in reversed(poly[:-1]):v=o.add(o.mul(v,y2),c)
    return v[0]-tail,v[1]+tail
def unit(x):return cosbox(x),cosbox(o.sub(o.scale(pi,F(1,2)),x))
def cmul(x,y):
    a,b=x;c,d=y
    return o.sub(o.mul(a,c),o.mul(b,d)),o.add(o.mul(a,d),o.mul(b,c))
def cadd(x,y):return o.add(x[0],y[0]),o.add(x[1],y[1])
def cscale(x,q):return o.scale(x[0],q),o.scale(x[1],q)
def cdiv(x,y):
    z=cmul(x,(y[0],o.neg(y[1])))
    norm=o.add(o.mul(y[0],y[0]),o.mul(y[1],y[1]))
    return o.div(z[0],norm),o.div(z[1],norm)
def rounded(x,den):
    q=(x[0]+x[1])*den//(2*o.S)
    assert max(abs(v*den-q*o.S) for v in x)<=2*o.S
    return q
zero=(o.ZERO,o.ZERO);one=(o.ONE,o.ZERO)
root=unit(o.scale(pi,F(2,M)))
roots=[unit(o.scale(pi,F(2*j,M))) for j in range(M)]
def fold(d,s,t):
    a,b=divmod(d,M)
    if s==t:
        return [(a,cscale(roots[(t*b)%M],F(M-b,M))),
                (a+1,cscale(roots[(t*b)%M],F(b,M)))]
    numerator=(o.sub(roots[(t*b)%M][0],roots[(s*b)%M][0]),
               o.sub(roots[(t*b)%M][1],roots[(s*b)%M][1]))
    zz=roots[(t-s)%M]
    denom=cscale((o.sub(o.ONE,zz[0]),o.neg(zz[1])),M)
    c=cdiv(numerator,denom)
    return [(a,c),(a+1,cscale(c,-1))]
terms,_=o.signed_arithmetic()
assert len(terms)==len(dict(terms))==322
assert [n for n,a in terms if n in (25,625,15625)]==[25,625,15625]
absolute=sum((F(max(map(abs,a)),o.S) for n,a in terms),F(0));assert absolute<97
qr=np.zeros((P,L,L,N),dtype=np.int64);qi=qr.copy()
for number,(n,aa) in enumerate(terms):
    rr=o.logq(n);scaled=o.scale(rr,1/h);d=scaled[0]//o.S
    assert d==scaled[1]//o.S
    theta=o.sub(scaled,o.box(d));weights={}
    for si,s in enumerate(sectors):
        for ti,t in enumerate(sectors):
            for dd,ww in [(d,o.sub(o.ONE,theta)),(d+1,theta)]:
                for lag,v in fold(dd,s,t):
                    if lag>=N:continue
                    v=(o.mul(v[0],ww),o.mul(v[1],ww))
                    key=(si,ti,lag);weights[key]=cadd(weights.get(key,zero),v)
    assert 322*(100*D+4)<2**63
    phase=o.mul(T,rr);step=unit(phase);power=one
    pr=[];pc=[]
    for ix,p in enumerate(carriers):
        if sample or ix%32==0:power=unit(o.scale(phase,p))
        else:power=cmul(power,step)
        pr.append(rounded(power[0],W));pc.append(rounded(power[1],W))
    ar=np.array(pr,dtype=np.int64);ai=np.array(pc,dtype=np.int64)
    assert int(abs(ar).max())<=W+2 and int(abs(ai).max())<=W+2
    for (s,t,lag),v in weights.items():
        v=(o.scale(o.mul(aa,v[0]),F(1,2)),o.scale(o.mul(aa,v[1]),F(1,2)))
        wr,wi=rounded(v[0],W),rounded(v[1],W)
        # Every compression entry has modulus <=1; |a_n|/2<49.
        assert max(abs(wr),abs(wi))<49*W+2
        assert 2*(49*W+2)*(W+2)<2**63
        divisor=W*W//D
        qr[:,s,t,lag]+=(wr*ar-wi*ai)//divisor
        qi[:,s,t,lag]+=(wr*ai+wi*ar)//divisor
    if (number+1)%80==0:print('enclosed signed terms',number+1,'/322',flush=True)
assert not qr[:,:,:,0].any() and not qi[:,:,:,0].any()
np.savez(B/'r270-coefficients.npz',qr=qr,qi=qi,carriers=carriers)
print('p=1009..1024 complete eleven-sector interval coefficients written; not a positivity certificate',flush=True)
