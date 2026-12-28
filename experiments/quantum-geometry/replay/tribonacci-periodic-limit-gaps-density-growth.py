#!/usr/bin/env python3
"""Floating-point sanity check of the averages in Lemma 6 (note tribonacci-periodic-limit-gaps.md, Section 7.5): growth of N_i = |A_i(w)^{-1}| for w on a short
unstable segment through p'=(1/2)1, for w Haar-random, and backwards from a small stable disc around p=(3/8)1 (orbits exact in integers mod 2^64).
200000 points each, i <= 320.  No arguments; reads and writes no file; needs numpy."""
import numpy as np
rng=np.random.default_rng(7); n=200000; beta=1.8392867552141612; logb=np.log(beta); M=2.0**64; last=[]
f=np.array([1/beta,1/beta**2,1/beta**3]); g=np.array([1,beta-1,1/beta]); G=g/(f@g)
def toint(x): return (np.floor((x%1.0)*2.0**53).astype(np.uint64)<<np.uint64(11))+rng.integers(0,2**11,size=x.shape,dtype=np.uint64)
def inv(u):                                   # M^{-1} = [[0,0,1],[u',0,-u'],[0,u',-u']]
    Z=np.zeros((len(u),3,3),complex); c=u.conj(); Z[:,0,2]=1; Z[:,1,0]=c; Z[:,1,2]=-c; Z[:,2,1]=c; Z[:,2,2]=-c; return Z
def run(w,back,L,name):
    X=np.broadcast_to(np.eye(3,dtype=complex),(n,3,3)).copy(); lg=np.zeros(n); out=[]
    for i in range(1,L+1):
        if back:                              # A_i(S^{-i}w)^{-1} = M(S^{-i}w)^{-1} ... M(S^{-1}w)^{-1}
            w=np.stack([w[:,2],w[:,0]-w[:,2],w[:,1]-w[:,2]],1); X=inv(np.exp(2j*np.pi*(w[:,0]/M)))@X
        else:
            X=X@inv(np.exp(2j*np.pi*(w[:,0]/M))); w=np.stack([w[:,0]+w[:,1],w[:,0]+w[:,2],w[:,0]],1)
        if i%5==0: s=np.sqrt((np.abs(X)**2).sum((1,2))); X/=s[:,None,None]; lg+=np.log(s)
        if i in (20,40,80,160,320): 
            l=lg+np.log(np.sqrt((np.abs(X)**2).sum((1,2)))); p=1/16; q=np.log(np.exp(p*l).mean())/(p*i)
            if i==320: last.append(q)
            out.append("i=%d: mean log N/i %.4f, log E N^p/(p i) %.4f, log E N^2/(2i) %.4f"%(i,l.mean()/i,np.log(np.exp(p*l).mean())/(p*i),(np.log(np.exp(2*(l-l.max())).mean())/2+l.max())/i))
    print(name); print("   "+"\n   ".join(out),flush=True)
print("threshold (1/4) log beta = %.6f; proved exponents (Lemma 6): p=1/16: < 0.15128, p=1/64: < 0.14778, second moment: < 0.16824 (log(1.40)/2)"%(logb/4))
u=rng.uniform(-.05,.05,n); run(toint(0.5+u[:,None]*G[None,:]),False,320,"unstable segment through p', forwards")
run(rng.integers(0,2**64,size=(n,3),dtype=np.uint64),False,320,"Haar-random points, forwards")
v=rng.uniform(-.05,.05,(n,2)); s=np.stack([v[:,0],v[:,1],-(f[0]*v[:,0]+f[1]*v[:,1])/f[2]],1); run(toint(0.375+s),True,320,"stable disc around p, backwards")
ok=len(last)==3 and max(last)<0.15128
print("RESULT: log E N^p/(p i) at i = 320, p = 1/16: largest %.4f,"%max(last),"below the proved 0.15128" if ok else "NOT BELOW 0.15128"); raise SystemExit(0 if ok else 1)
