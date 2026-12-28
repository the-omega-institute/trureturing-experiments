#!/usr/bin/env python3
"""Second reader (floating point, 330 digits; note tribonacci-periodic-limit-gaps.md, Sections 7.3 to 7.5): the family of labels, built exactly from (q, q', k), and the quantities of
Lemmas 4, 5, 8.  For random (q,q') in past_J x future_{J+T}:
 1. m(q,q',k) is an integer vector, nu = m.f lies in (0,1), S^J nu 1 = q + x with x = p + s + u G, S^{J+T} y = q' + p' + s' + u' G, and s, u' do not depend on k;
 2. angles between the lines kappa_J(nu_k), and between the directions Phi(S^{J+T}y_k), against k = K0; fraction of pairs exceeding beta^{-4K0} (Lemma 8);
 3. c(nu_k) = const * (vector) M^k X M'^(K-k) (vector): the real values satisfy the recursion with characteristic polynomial (t^2 -+ 2 cos(phi_p) t + 1)^2 (Lemma 4);
 4. number of sign changes in k: consistent with a rotation angle per turn, so near-zeros are rare (Lemma 5).
No arguments; reads and writes no file; needs mpmath.  Slow: 7 to 10 minutes."""
import random, sys, time
import mpmath as mp
mp.mp.dps=330; t0=time.time()
b=mp.findroot(lambda x:x**3-x*x-x-1,mp.mpf('1.839')); f=(1/b,1/b**2,1/b**3); g=(mp.mpf(1),b-1,1/b); fg=sum(x*y for x,y in zip(f,g)); G=tuple(x/fg for x in g)
S=lambda v:(v[0]+v[1],v[0]+v[2],v[0]); Si=lambda v:(v[2],v[0]-v[2],v[1]-v[2])
def it(F,v,n):
    for _ in range(n): v=F(v)
    return v
dot=lambda u,v:sum(x*y for x,y in zip(u,v))
half=mp.mpf(1)/2; p=mp.mpf(3)/8
from fractions import Fraction as Q
def I(per,n):                      # integer vector S^{16 n} per 1 - per 1
    v=it(S,(per,)*3,16*n); w=tuple(x-per for x in v); assert all(x.denominator==1 for x in w); return tuple(int(x) for x in w)
def mpv(v): return tuple(mp.mpf(x) for x in v)
def past_q(J,eps):
    i=J//32; Fr=mp.mpf(rng.random())*b**(J-16*i); lim=eps*b**(8*i)
    while True:
        e=[(2*mp.mpf(rng.random())-1)*lim for _ in range(3)]; e2=dot(f,e); e=[x-e2*y for x,y in zip(e,G)]
        q0=tuple(int(mp.nint(Fr*G[a]+e[a]-p)) for a in range(3))
        v=it(S,tuple(Q(3,8)+x for x in q0),16*i); q=tuple(int(x-Q(3,8)) for x in v)
        s=S0(q,J)
        if max(abs(x) for x in s)<eps and 0<dot(f,mpv(q))+p<b**J: return q
def S0(q,J):
    F0=(dot(f,mpv(q))+p)*b**(-J); one=ones[J]; return tuple(F0*one[a]-p-q[a] for a in range(3))
def future_q(rho,eps):
    i=2
    while True:
        Fr=(2*mp.mpf(rng.random())-1)*eps*b**(16*i); lim=rho*b**(-8*i)
        e=[(2*mp.mpf(rng.random())-1)*lim for _ in range(3)]; e2=dot(f,e); e=[x-e2*y for x,y in zip(e,G)]
        q0=tuple(int(mp.nint(Fr*G[a]+e[a]-half)) for a in range(3))
        v=it(Si,tuple(Q(1,2)+x for x in q0),16*i); q=tuple(int(x-Q(1,2)) for x in v)
        if abs(dot(f,mpv(q))+half)<=eps: return q
def Cinv(r,y1):
    """r at S^{j-1}y -> r at y1 = S^j y"""
    c=[mp.cospi(x) for x in y1]; s=[mp.sinpi(x) for x in y1]
    rA,rB=r[1],r[2]; return (rA,rB,c[2]*(r[0]-c[0]*rA-c[1]*rB)-s[2]*(s[0]*rA+s[1]*rB))
def unit(r):
    n=mp.sqrt(dot(r,r)); return tuple(x/n for x in r)
def sg(r,q): return tuple(-x if y%2 else x for x,y in zip(r,q))
def angle(u,v):                    # between lines
    c=(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]); return mp.asin(min(1,mp.sqrt(dot(c,c))/mp.sqrt(dot(u,u)*dot(v,v))))
def label(q,qq,k,K,J):
    kk=K-k; T=16*K
    a=it(S,q,T); c=it(S,I(Q(3,8),k),16*kk); d=I(Q(1,2),kk)
    mm=tuple(a[i]+c[i]+d[i]-qq[i] for i in range(3)); return it(Si,mm,J+T)
def future_r(z):
    """r(z) for z in the contracting plane: downward product from the far end; r = f + O(|z|)"""
    zs=[z]
    while max(abs(x) for x in zs[-1])>mp.mpf(10)**-30:
        zs.append(S(zs[-1])); assert len(zs)<900, "precision exhausted: the point has left the contracting plane"
    r=f
    for y1 in reversed(zs[1:]):
        r=((mp.cospi(y1[0])*r[0]+mp.cospi(y1[1])*r[1]+mp.cospi(y1[2])*r[2])/b,r[0]/b,r[1]/b)
    return r
def pair(q,qq,ks,K,J,eps):
    out=[]; T=16*K
    for k in ks:
        m=label(q,qq,k,K,J); nu=dot(f,mpv(m)); assert 0<nu<1
        w=tuple(nu*x-y for x,y in zip(ones[J],q)); s_u=dot(f,w)-p; s=tuple(w[a]-p-s_u*G[a] for a in range(3)); assert max(abs(x) for x in s)<1.2*eps
        uu=(s_u*b**(16*k)-mp.mpf(1)/8)*b**(16*(K-k)); assert abs(uu)<=1.0001*eps                  # u = beta^{-16k}(1/8+beta^{-16k'}u')
        r=(mp.mpf(1),mp.mpf(-2),mp.mpf(1)); y=(nu,)*3
        for j in range(J): y=S(y); r=unit(Cinv(r,y))
        kap=sg(r,q)
        z=tuple(nu*x-yy for x,yy in zip(ones[J+T],it(S,m,J+T))); sp=tuple(z[a]-qq[a]-half-uu*G[a] for a in range(3)); assert max(abs(x) for x in sp)<3*b**(-8*(K-k)), (sp,)
        # the plane f.z=0 holds up to the working precision: project
        e=dot(f,z); z=tuple(z[a]-e*G[a] for a in range(3)); assert abs(e)<mp.mpf(10)**-100
        out.append((k,m,nu,s,uu,kap,sg(unit(future_r(z)),qq)))
    return out
def real_value(m):
    nu=dot(f,mpv(m)); R=sg(future_r(tuple(nu-x for x in m)),m); return R[0]-R[2]
ones=[(1,1,1)]
while len(ones)<2500: ones.append(S(ones[-1]))
bad=0; rng=random.Random(6); L=4; J=64; eps=mp.mpf('0.06')
print("Lemma 8: fraction of pairs (q,q') with an angle > beta^{-4 K0}, L = 4, J = 64, |z| up to beta^40")
frac=[]
for K0 in (1,2,3,4):
    K=2*K0+L; n=150; ba=bf=0; A=[];B=[]
    for _ in range(n):
        q=past_q(J,eps); qq=future_q(b**40,eps); o=pair(q,qq,range(K0,K0+L),K,J,eps)
        assert max(abs(x-y) for t in o for x,y in zip(t[3],o[0][3]))<b**(-J) and max(abs(t[4]-o[0][4]) for t in o)<mp.mpf(10)**-30, "s, u' must not depend on k"
        a1=max(angle(t[5],o[0][5]) for t in o); a2=max(angle(t[6],o[0][6]) for t in o); A.append(float(a1)); B.append(float(a2)); ba+=a1>b**(-4*K0); bf+=a2>b**(-4*K0)
    A.sort(); B.sort(); frac.append((ba/n,bf/n))
    print(f"  K0={K0}: threshold {float(b**(-4*K0)):.2e}; past: fraction {ba/n:.3f}, median angle {A[n//2]:.1e}, 95% {A[int(.95*n)]:.1e}; future: fraction {bf/n:.3f}, median {B[n//2]:.1e}, 95% {B[int(.95*n)]:.1e}   ({time.time()-t0:.0f} s)",flush=True)
if not(frac[-1][0]<=0.02 and frac[-1][1]<=0.05 and frac[-1][1]<=frac[0][1]): bad+=1
# recursion in k
cph=(228-160*mp.sqrt(2)); two=mp.sqrt(cph)    # 2 cos phi_p
print("Lemma 4: recursion (t^2 -+ 2 cos(phi_p) t + 1)^2 for the real values along k (K = 20, k = 4..16, J = 48)")
J=48; K=20; ks=range(4,17); worst=0
for trial in range(6):
    q=past_q(J,eps); qq=future_q(b**20,eps); v=[]
    for k in ks:
        m=label(q,qq,k,K,J); v.append(real_value(m)*b**0)
    best=None
    for sgn in (1,-1):
        for s2 in (1,-1):
            x=[v[i]*(s2**i) for i in range(len(v))]
            t=sgn*two; c4=(1,-2*t,t*t+2,-2*t,1)
            res=max(abs(sum(c4[j]*x[i+j] for j in range(5))) for i in range(len(x)-4))/max(abs(y) for y in x)
            best=res if best is None else min(best,res)
    worst=max(worst,best); ch=sum(v[i]*v[i+1]<0 for i in range(len(v)-1))
    print(f"  pair {trial}: |m| ~ 10^{int(mp.log10(max(abs(x) for x in label(q,qq,8,K,J))))}, relative residual {mp.nstr(best,3)}, min |value|/max |value| {mp.nstr(min(abs(x) for x in v)/max(abs(x) for x in v),3)}")
print(f"largest relative residual {mp.nstr(worst,3)}; expected size K^2 beta^(-4*4) = {mp.nstr(K*K*b**(-16),3)}")
if worst>K*K*b**(-16): bad+=1
print("RESULT:","as stated" if not bad else "FAILED"); raise SystemExit(0 if not bad else 1)
