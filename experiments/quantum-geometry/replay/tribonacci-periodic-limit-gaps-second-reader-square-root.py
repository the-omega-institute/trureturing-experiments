#!/usr/bin/env python3
"""Second reader (note tribonacci-periodic-limit-gaps.md, Sections 2.6, 2.7 and 3.1): numerical tests of Theorem 1 (floating point).
1. Lemma R: |n_{>E}(N) - phi_N/pi| <= 3/2 for random rho in (0,1], random E and special E (0, eigenvalues of truncated chains); eigenvalues from scipy, phi_N from the lifted projective maps.
2. Square-root law: (IDS(E)-nu)/x at E = 2 cos(theta0) + x (p0+kappa) against sgn(kappa) sqrt(kappa^2-4|c|^2)/(2 pi sin theta0), for two labels and x -> 0.

usage: tribonacci-periodic-limit-gaps-second-reader-square-root.py input > INPUT
       (compiled tribonacci-periodic-limit-gaps-second-reader-count.c) < INPUT > OUTPUT
       tribonacci-periodic-limit-gaps-second-reader-square-root.py check OUTPUT          part 1, then part 2 with the counts in OUTPUT
Reads OUTPUT, writes only to standard output; needs numpy and scipy."""
import math, random, sys, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import eigh_tridiagonal
import tribonacci_periodic_limit_gaps_second_reader_chat as chat, tribonacci_periodic_limit_gaps_second_reader_fx as fx
t0=time.time(); bad=0; rng=random.Random(2252)
INPUT=sys.argv[1]=="input"                       # the same loop writes the energies (input) or uses the counts (check)
say=(lambda *a,**k: None) if INPUT else print
w="A"
while len(w)<5000: w="".join({"A":"AB","B":"AC","C":"A"}[c] for c in w)
kk={"A":2,"B":1,"C":0}
def phi(rho,E,N):
    """lift with -pi/2 -> 0: for phi in [-pi/2,pi/2) + k pi the image lies in [0,pi) + k pi; vector (u_j, t_{j-1}u_{j-1}) has direction phi"""
    p=0.0; out=[p]
    for j in range(N-1):
        t=rho**kk[w[j]]; k=math.floor((p+math.pi/2)/math.pi); x,y=math.cos(p-k*math.pi),math.sin(p-k*math.pi); X,Y=(E*x-y)/t,t*x
        a=math.atan2(Y,X); a=a if a>=0 else a+math.pi
        if a>=math.pi: a-=math.pi
        p=k*math.pi+a; out.append(p)
    return out
worst=[-9,9]; tests=0
for tr in range(0 if INPUT else 400):
    rho=rng.choice([1.0,rng.random(),1-rng.random()*0.1,0.05+0.1*rng.random()]); N=rng.choice([1,2,3,5,8,40,200,800]); t=np.array([rho**kk[c] for c in w[:N-1]]); ev=eigh_tridiagonal(np.zeros(N),t,eigvals_only=True) if N>1 else np.zeros(1)
    m=rng.randint(1,N); sub=eigh_tridiagonal(np.zeros(m),t[:m-1],eigvals_only=True) if m>1 else np.zeros(1)
    for E in (rng.uniform(-2.2,2.2),rng.choice(list(ev))+rng.choice([-1,1])*1e-9,float(rng.choice(list(sub)))+1e-10,rng.uniform(-6,6)):
        n=int((ev>E).sum()); d=n-phi(rho,E,N)[-1]/math.pi; worst=[max(worst[0],d),min(worst[1],d)]; tests+=1
say(f"1. Lemma R: {tests} random cases: n - phi/pi lies in [{worst[1]:.4f}, {worst[0]:.4f}] (statement: [-1.5, 1.5]; my derivation: [-1/2, 3/2])"); bad+=not INPUT and (worst[1]<-0.5-1e-6 or worst[0]>1.5+1e-6)
# energies at which pivots vanish exactly: rational rho and E, exact state (k, zeta), phi = k pi + arctan zeta, zeta = inf at phi = k pi + pi/2
from fractions import Fraction as Q
def exact(rho,E,N):
    k,z=0,Q(0); zero=0
    for j in range(N-1):
        t2=Q(rho)**(2*kk[w[j]])
        if z is None: k,z=k+1,Q(0)                     # phi = pi/2 + k pi is the lower end of the next branch and goes to (k+1) pi
        elif z==E: z=None; zero+=1
        else: k,z=(k+1 if z>E else k),t2/(E-z)
    return k*math.pi+(math.pi/2 if z is None else math.atan(float(z))),zero
ex=[9,-9]; nz=0; cnt=0
for rho in () if INPUT else (Q(1),Q(7,10),Q(1,2),Q(1,5)):
    for E in (Q(0),rho**2,-rho**2,Q(1),Q(-1),rho,-rho,Q(3,2)):
        for N in range(1,61):
            t=np.array([float(rho)**kk[c] for c in w[:N-1]]); ev=eigh_tridiagonal(np.zeros(N),t,eigvals_only=True) if N>1 else np.zeros(1); p,z0=exact(rho,E,N); n=int((ev>float(E)+1e-9).sum()); d=n-p/math.pi; ex=[min(ex[0],d),max(ex[1],d)]; nz+=z0>0; cnt+=1
say(f"   exact rational cases (E = 0, +-t_1, +-1, ...; N <= 60): {cnt}, of which {nz} meet a vanishing pivot: n - phi/pi in [{ex[0]:.4f}, {ex[1]:.4f}]  ({time.time()-t0:.0f} s)",flush=True); bad+=not INPUT and (ex[0]<-0.5-1e-9 or ex[1]>1.5+1e-9)
b=1.8392867552141612
NS=30_000_000; counts=None if INPUT else iter(open(sys.argv[2]).read().split())
if INPUT: print(NS)
def count(rho,E):
    if INPUT: print(repr(float(rho)),repr(float(E))); return 0
    return int(next(counts))
c0=count(1.0,2*math.cos(math.pi*0.7)); say(f"2. N = {NS}; uniform chain check: IDS(2 cos 0.7 pi) = {c0/NS:.9f} (exact 0.3)"); bad+=not INPUT and abs(c0/NS-0.3)>2/NS
for lab in ((0,3),(-2,1)):
    NU,lo,hi,_=chat.chat(*lab); nu=NU/fx.ONE; c=(lo+hi)/2/fx.ONE; th=math.pi*(1-nu); s=math.sin(th); p0=-2*math.cos(th)*(2/b+1/b**2); prev=None
    say(f"   label {lab}: nu = {nu:.9f}, |c| = {c:.9f}, theta0/pi = {th/math.pi:.6f}")
    for x in (4e-3,1e-3,2.5e-4):
        row=[]; dm=0
        for q in (-3,-1.5,-1.1,-0.9,0,0.9,1.1,1.5,3):
            ka=q*2*c; E=2*math.cos(th)+x*(p0+ka); v=(count(1-x,E)-nu*NS)/(NS*x); f=math.copysign(math.sqrt(max(0,ka*ka-4*c*c)),ka)/(2*math.pi*s); row.append((q,v,f)); dm=max(dm,abs(v-f)/(2*c))
        say(f"     x = {x}: "+"  ".join(f"{q:+.1f}: {v/(2*c):+.4f} ({f/(2*c):+.4f})" for q,v,f in row)+f"   largest deviation/(2|c|) {dm:.4f}",flush=True); prev=dm
    bad+=not INPUT and prev>0.03
if INPUT: sys.exit(0)
bad+=next(counts,None) is not None; print("RESULT:","as stated" if not bad else "FAILED"); sys.exit(1 if bad else 0)
