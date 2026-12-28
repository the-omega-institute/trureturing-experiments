#!/usr/bin/env python3
"""Second reader (note tribonacci-periodic-limit-gaps.md, Section 6.4): own enumeration of the strings {beta^{-4M} mu}, mu = 2 nu - 1 = 1 mod 2, |N(mu)| <= K, for
K = 10^3, 10^4, 10^6, and own check of their first members.
tribonacci-periodic-limit-gaps-norm-strings.py takes the representative with beta^{-4} <= |mu| < 1 and searches a box in (a,b).  Here the representative is chosen in the
OTHER factor of the norm: 1 <= |mu'|^2 < beta^4 (mu' complex conjugate; one step of a string multiplies |mu'|^2 by beta^4), so mu runs up to K and the points lie near a line.
mu = x + y/beta + z/beta^2 with x odd, y, z even.  Then every representative is moved to beta^{-4} <= mu < 1 by the exact integer map S^{-4}.

usage: tribonacci-periodic-limit-gaps-second-reader-strings.py OUT [K TABLE]
Writes the 288569 representatives for K = 10^6 to OUT (input of tribonacci-periodic-limit-gaps-second-reader-all-strings.py).  With K TABLE, K = 1000, 10000 or 1000000 and
TABLE written by tribonacci-periodic-limit-gaps-norm-strings.py K TABLE, the two lists of representatives and norms are compared, and for |N| <= 1000 the smallest
beta^(4M)|c(nu_M)| over M <= 8 as well.  Reads TABLE only.  Needs numpy."""
import numpy as np, sys, time
sys.dont_write_bytecode = True
from fractions import Fraction as Q
import tribonacci_periodic_limit_gaps_second_reader_chat as chat, tribonacci_periodic_limit_gaps_second_reader_fx as fx
from tribonacci_periodic_limit_gaps_second_reader_fx import ONE
t0=time.time(); bad=0
r=np.roots([1,-1,-1,-1]); b=r[np.argmin(abs(r.imag))].real; al=r[np.argmax(r.imag)]
ia,ia2=1/al,1/al**2; ib,ib2=1/b,1/b**2
def enum(K):
    """all (x,y,z), x odd, y,z even, mu > 0, 1 <= |mu'|^2 < beta^4, mu |mu'|^2 <= K"""
    R=b*b+1e-6
    # mu' = x + y ia + z ia2; mu as a function of (z, Re mu', Im mu'): y = (Im mu' - z Im ia2)/Im ia, x = Re mu' - y Re ia - z Re ia2
    sl=(-ia2.imag/ia.imag); mz=(-(sl*ia.real+ia2.real))+sl*ib+ib2              # d mu / d z at mu' = 0
    w=R*(1+abs(ia.real/ia.imag)+ib/abs(ia.imag))+1                              # |mu - mz z| <= w
    Z=int((K+w)/abs(mz))+4; Z+=Z%2; z=np.arange(-Z,Z+1,2,dtype=np.int64); out=[]
    ny=int(2*R/abs(ia.imag)/2)+3; nx=int(2*R/2)+3
    y0=2*np.floor((-R/abs(ia.imag)+sl*z)/2).astype(np.int64)
    for i in range(ny+1):
        y=y0+2*i; im=y*ia.imag+z*ia2.imag; ok=np.abs(im)<=R; zz,yy,ii=z[ok],y[ok],im[ok]; re0=yy*ia.real+zz*ia2.real
        x0=2*np.floor((-R-re0)/2).astype(np.int64)+1-2
        for j in range(nx+2):
            x=x0+2*j; re=x+re0; m2=re*re+ii*ii; mu=x+yy*ib+zz*ib2
            k=(mu>0)&(m2>=1-1e-9)&(m2<b**4-1e-9)&(mu*m2<=K+0.5)
            if k.any():
                Nf=(mu*m2)[k]; assert np.abs(Nf-np.rint(Nf)).max()<0.02; kk=np.rint(Nf)<=K
                out.append(np.stack([x[k][kk],yy[k][kk],zz[k][kk],np.rint(Nf)[kk].astype(np.int64)],1))
    a=np.concatenate(out); u=np.unique(a,axis=0); assert len(u)==len(a); return u
cnt={}
for K,expected in ((10**3,288),(10**4,2887),(10**6,288569)):
    E=enum(K); cnt[K]=len(E); ok=len(E)==expected; bad+=not ok
    print(f"K = {K}: {len(E)} strings with mu > 0; count stated in the note {expected}: {'agrees' if ok else 'DIFFERS'}  ({time.time()-t0:.1f} s)",flush=True)
    if K==10**4: E4=E
    if K==10**3: E3=E
    if K==10**6: E6=E
def Si(v): return (v[2],v[0]-v[2],v[1]-v[2])
def S(v): return (v[0]+v[1],v[0]+v[2],v[0])
def exact_norm(x,y,z):
    # norm of x + y/beta + z/beta^2: determinant of multiplication by it on (1,1/beta,1/beta^2), 1/beta^3 = 1 - 1/beta - 1/beta^2
    mult=lambda c:(c[2],c[0]-c[2],c[1]-c[2]); r0=(x,y,z); r1=mult(r0); r2=mult(r1)
    return r0[0]*(r1[1]*r2[2]-r1[2]*r2[1])-r0[1]*(r1[0]*r2[2]-r1[2]*r2[0])+r0[2]*(r1[0]*r2[1]-r1[1]*r2[0])
def rep(x,y,z):
    """odd vector v = 2m-1 with v.f = mu, moved into beta^{-4} <= mu < 1 (v.f = mu as v = (x+y, x+z, x), because 1 = 1/beta+1/beta^2+1/beta^3)"""
    v=(x+y,x+z,x); val=lambda v:v[0]*fx.IB+v[1]*fx.IB2+v[2]*fx.IB3; er=lambda v:8*max(map(abs,v)); lo4=fx.IB2*fx.IB2>>fx.P
    while True:
        t=val(v)
        if t-er(v)>=ONE or v==(1,1,1):                      # mu >= 1 (mu = 1 is the integer 1)
            for _ in range(4): v=Si(v)
            continue
        assert t+er(v)<ONE
        if v==(1,-1,-1) or t-er(v)>lo4+10: return v         # S^-4(1,1,1) = (1,-1,-1): mu = beta^{-4} exactly
        assert t+er(v)<lo4
        for _ in range(4): v=S(v)
def reps_of(E):
    mine={}
    for x,y,z,N in E.tolist():
        assert abs(exact_norm(x,y,z))==N; v=rep(x,y,z)
        m=tuple((c+1)//2 for c in v); assert all((c+1)%2==0 for c in v),v; mine[(m[0]-m[2],m[1]-m[2])]=(N,m)
    return mine
def compare(mine,rows,name):
    global bad
    th={(int(r[1]),int(r[2])):int(r[0]) for r in rows}; same=set(mine)==set(th) and all(mine[k][0]==th[k] for k in th)
    print(f"{name}: my set of representatives (a,b) with norms equals the table ({len(th)} entries): {same}",flush=True); bad+=not same

reps={10**3:reps_of(E3),10**4:reps_of(E4),10**6:reps_of(E6)}; m3,m6=reps[10**3],reps[10**6]; rows=[]
if len(sys.argv)>3:
    K=int(sys.argv[2]); rows=[l.split("\t") for l in open(sys.argv[3]).read().splitlines()]; compare(reps[K],rows,f"K = {K}")
with open(sys.argv[1],"w") as fo:         # representatives as mu = x + y/beta + z/beta^2, for the C program
    for (a,b_),(N,m) in sorted(m6.items(),key=lambda t:(t[1][0],t[0])): fo.write(f"{2*m[2]-1} {2*a} {2*b_} {N}\n")
print(f"   ({time.time()-t0:.0f} s)",flush=True)
# first members of every string with |N| <= 1000: M = 0..12, own enclosure of c
th={(int(r[1]),int(r[2])):(float(r[5]),int(r[6])) for r in rows if int(r[0])<=1000}
B4=fx.IB2*fx.IB2>>fx.P; smallest=None; nl=0; dev=0; bad2=0; mir=0
for (a,b_),(N,m) in m3.items():
    v=tuple(2*c-1 for c in m); best=None; nus=set()
    for M in range(13):
        mm=tuple((c+1)//2 for c in v); NU,c,z,lev=chat.enclose(mm); lo,hi=chat.bounds(c); nl+=1
        assert 0<NU<ONE and z[0]**2+z[1]**2<=(z[2]+2)**2; nus.add((mm[0]-mm[2],mm[1]-mm[2]))
        if lo<=0: bad2+=1; print("not positive",N,a,b_,M)
        x=Q(lo,ONE)/Q(B4,ONE)**M
        if smallest is None or x<smallest[0]: smallest=(x,a,b_,N,M)
        if M<=8 and (best is None or x<best[0]): best=(x,M)
        if M<=3:                                            # the mirror label, computed from its own vector 1 - m
            _,c2,_,_=chat.enclose(tuple(1-q for q in mm)); l2,h2=chat.bounds(c2); mir+=1; bad2+=not(l2>0 and l2<=hi and lo<=h2)
        for _ in range(4): v=Si(v)
    assert len(nus)==13                                    # members of a string are different labels
    if not th: continue
    q=th[(a,b_)]; dev=max(dev,abs(float(best[0])/q[0]-1)); bad2+=(best[1]!=q[1] or abs(float(best[0])/q[0]-1)>1e-5)
print(f"K = 10^3: {len(m3)} strings, M = 0..12: {nl} labels, all with a strictly positive own lower bound: {bad2==0}; {mir} mirror labels computed separately; smallest beta^(4M)|c| = {float(smallest[0]):.6e} at ({smallest[1]},{smallest[2]}), norm {smallest[3]}, M = {smallest[4]}")
if th: print(f"   min over M <= 8 of beta^(4M)|c| and its M agree with the table for every string (largest relative difference {dev:.1e})  ({time.time()-t0:.0f} s)")
bad+=bad2
# Theorem 3: the unit string
v=(1,1,1); print("Theorem 3: beta^(4(M-1))|c| for nu = (1+beta^(-4M))/2 and the bound 0.173+0.2316 M:"); line=[]
for M in range(1,13):
    for _ in range(4): v=Si(v)
    _,c,_,_=chat.enclose(tuple((q+1)//2 for q in v)); lo,hi=chat.bounds(c); x=float(Q(lo,ONE)/Q(B4,ONE)**(M-1)); line.append(f"{x:.5f}>={0.173+0.2316*M:.4f}"); bad+=x<0.173+0.2316*M
print("  "," ".join(line)); print("RESULT:","as stated" if not bad else "FAILED"); raise SystemExit(0 if not bad else 1)
