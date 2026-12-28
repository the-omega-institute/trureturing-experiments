#!/usr/bin/env python3
"""Floating-point checks of the elementary statements used for Theorem 6 (note tribonacci-periodic-limit-gaps.md, Sections 7.1 and 7.3), at random points of T^3.
(a) M(w)^T maps V_{Sw} onto e(w_A/2) V_w;  (b) |A_l^T restricted to V| = |n(w)|/|n(S^l w)| * |inverse|, inverse <= |A_l(w)^{-1}|;
(c) limits X, M, M' at p=(3/8)1, p'=(1/2)1: A_{16K}(x)^T = H_s M^k X M'^{k'} H'_{u'} + small, tested through the linear recurrence in k.
No arguments; reads and writes no file; needs numpy and python-flint."""
import numpy as np
from flint import arb, ctx
rng=np.random.default_rng(11); beta=1.8392867552141612; S=np.array([[1,1,0],[1,0,1],[1,0,0]],float); Si=np.linalg.inv(S)
f=np.array([1/beta,1/beta**2,1/beta**3]); g=np.array([1,beta-1,1/beta]); G=g/(f@g); al=-0.41964337760708056+0.6062907292071993j
e=lambda t:np.exp(2j*np.pi*t)
def M(w): u=e(w[0]); return np.array([[1,u,0],[1,0,u],[1,0,0]])
def basis(w):                                            # orthonormal real basis of V_w, columns in C^3
    n=np.sin(np.pi*w); q,_=np.linalg.qr(np.column_stack([n,rng.normal(size=(3,2))])); return np.exp(-1j*np.pi*w)[:,None]*q[:,1:]
wa=wb=wc=0
for _ in range(2000):
    w=rng.uniform(size=3); w1=S@w; B1=basis(w1); B0=basis(w); R=B0.conj().T@(np.exp(-1j*np.pi*w[0])*M(w).T@B1)   # coordinates; must be real and lossless
    wa=max(wa,np.abs(R.imag).max(),abs(np.linalg.norm(M(w).T@B1)-np.linalg.norm(R)))
    l=int(rng.integers(1,9)); A=np.eye(3,dtype=complex); x=w.copy()
    for _ in range(l): A=M(x)@A; x=S@x
    T=B0.conj().T@A.T@basis(x); s=np.linalg.svd(T,compute_uv=False); n0,nl=(np.linalg.norm(np.sin(np.pi*t)) for t in (w,x))
    wb=max(wb,abs(s[0]*s[1]*nl/n0-1)); wc=max(wc,(1/s[1])/np.linalg.norm(np.linalg.inv(A),2))
print("(a) deviation from real structure %.1e; (b) |det| nl/n0 - 1: %.1e, |inverse on V| / |A_l^-1| <= %.6f"%(wa,wb,wc))
# (c): the products along x for different k, compared with the factorised form through its consequence: 
# F(k) = B^T A_{16K}(x)^T B' in fixed bases at p+s and p'+u'G satisfies the recurrence with characteristic polynomial (t^2 - tr t + 1)^2
ctx.prec=400
b=arb("1.8392867552141611325518525646532866004241787460975922467787586394344536137143929906549")
for _ in range(6): b=arb((b-(b**3-b**2-b-1)/(3*b*b-2*b-1)).mid())
fa=[1/b,1/b**2,1/b**3]; ga=[arb(1),b-1,1/b]; fg=sum((x*y for x,y in zip(fa,ga)),arb(0)); Ga=[t/fg for t in ga]
def prod(k,K,s,u2):
    u=b**(-16*k)*(arb(1)/8+b**(-16*(K-k))*u2); x=[arb(3)/8+si+u*t for si,t in zip(s,Ga)]; P=np.eye(3,dtype=complex); lg=0.0
    for _ in range(16*K):
        P=M(np.array([float((t-(t.mid().floor())).mid()) for t in x]))@P; x=[x[0]+x[1],x[0]+x[2],x[0]]
    return P.T
s0=[arb(0.02),arb(-0.03)]; s0=[s0[0],s0[1],-(fa[0]*s0[0]+fa[1]*s0[1])/fa[2]]; u2=arb(0.03); K0,L=3,9; K=2*K0+L; Fs=[]
wS=np.array([0.375+float(t.mid()) for t in s0]); wE=0.5+0.03*G; B0=basis(wS); B1=basis(wE)
for k in range(K0,K0+L):
    T=B0.conj().T@prod(k,K,s0,u2)@B1; ph=T[np.unravel_index(np.abs(T).argmax(),(2,2))]; T=T*np.conj(ph)/abs(ph); Fs.append(T)
im=max(np.abs(T.imag).max()/np.abs(T).max() for T in Fs); Fs=[T.real for T in Fs]; tr=8*2**.5-10; best=9
import itertools
for sg in itertools.product((1,-1),repeat=4):
    for c in (tr,-tr):
        co=[1,-2*c,2+c*c,-2*c,1]; F5=Fs[2:7]; r=np.abs(co[0]*F5[0]+sum(co[j]*sg[j-1]*F5[j] for j in range(1,5))).max()/max(np.abs(t).max() for t in F5); best=min(best,r)
print("(c) K = %d, k = %d..%d: products are real up to a phase (%.1e); recurrence (t^2 -/+ %.6f t + 1)^2 holds up to %.1e"%(K,K0,K0+L-1,im,tr,best))
ok=wa<1e-12 and wb<1e-10 and wc<1+1e-9 and im<1e-7 and best<1e-9
print("RESULT:","as stated" if ok else "FAILED"); raise SystemExit(0 if ok else 1)
