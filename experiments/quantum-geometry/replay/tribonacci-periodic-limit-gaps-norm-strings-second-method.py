#!/usr/bin/env python3
"""Theorem 5 (note tribonacci-periodic-limit-gaps.md, Section 6.4) by a second method, for smaller K: every label nu with |N(2 nu - 1)| <= K has c(nu) != 0.
Ball arithmetic (python-flint).
usage: tribonacci-periodic-limit-gaps-norm-strings-second-method.py K [TABLE]     writes one line per string to TABLE if a path is given; reads no file

mu = 2 nu - 1 is an odd element of Z[beta] (= 1 mod 2).  Multiplication by beta^{-4} (= 1 mod 2, norm 1) maps labels to labels.  The string of nu is
nu_M = (1 + beta^{-4M} mu)/2, M >= 0.  Representatives: beta^{-4} <= |mu| < 1; the mirror nu -> 1-nu is mu -> -mu, so mu > 0 is enough.
For one representative (m0 = its label vector, nu_0 = m0.f):
  zeta_M = S^{4M} y = (1 + mu g_M)/2 - m0 in E^s,  g_M = beta^{-4M} S^{4M}(1,1,1) -> r_beta;
  r(S^{n-1}y) = beta^{-1} C(S^n y) r(S^n y);  at level 4(M-k): R_a = (-1)^{(m_k)_a} r_a, m_k = label vector of nu_k.
  (1) M = 0..M1: c(nu_M) = +-phase*(R_A - R_C) at level 0, checked to be non-zero one by one;
  (2) M > M1: one ball for g_M; k is increased until R_B and R_C at level 4(M-k) have the same strict sign and
      mu beta^{-4k} (g_{M-k})_A < 1.  Then all remaining blocks have non-negative matrices >= [[1,2],[0,1]] (Lemma 2), so
      c(nu_M) != 0 for every M >= max(k, M1+1); k <= M1+1 is required.
tribonacci-periodic-limit-gaps-norm-strings.py uses Lemma 3 instead of waiting for the cone."""
import sys, time
from math import floor, log
from flint import arb, acb, ctx, fmpz
sys.dont_write_bytecode = True
import tribonacci_periodic_limit_gaps_chat_bounds as cb
K=int(sys.argv[1]); out=open(sys.argv[2],"w") if len(sys.argv)>2 else None
def setup(prec):
    ctx.prec=prec
    beta,alpha,lA=cb.constants(); ib=1/beta; ia=1/alpha
    lb=1/(2*ib-ib**2+ib**4); WL=(ia,ia**2,ia**3); RA=(acb(1),alpha-1,ia)
    NN=WL[0]*RA[0]+WL[1]*RA[1]+WL[2]*RA[2]
    return dict(beta=beta,alpha=alpha,lA=lA,ib=ib,ia=ia,F=(ib,ib**2,ib**3),rb=(lb,lb*(ib+ib**2),lb*ib),WL=[w/NN for w in WL],RA=RA,absa=ib.sqrt(),prec=prec,cache={},two_pi=2*arb.pi(),pw={0:acb(1)},lo=0,hi=0)
def power(Q,n):                                            # alpha^n (table; the balls of l are multiplied only once, no wrapping)
    while Q["hi"]<n: Q["pw"][Q["hi"]+1]=Q["pw"][Q["hi"]]*Q["alpha"]; Q["hi"]+=1
    while Q["lo"]>n: Q["pw"][Q["lo"]-1]=Q["pw"][Q["lo"]]*Q["ia"]; Q["lo"]-=1
    return Q["pw"][n]
def S(v): return (v[0]+v[1],v[0]+v[2],v[0])
def Si(v): return (v[2],v[0]-v[2],v[1]-v[2])
def g(Q,M):
    if M not in Q["cache"]:
        v=(1,1,1)
        for _ in range(4*M): v=S(v)
        s=Q["ib"]**(4*M); Q["cache"][M]=tuple(arb(fmpz(x))*s for x in v)
    return Q["cache"][M]
def gball(Q,M):                                            # contains g_M' for every M' >= M
    e=(4*abs(Q["lA"])*Q["absa"]**(3*(4*M-2))).upper(); return tuple(x+arb(0,e) for x in Q["rb"])
def descend(Q,mu,m0,gM,kmax,stop):
    """vectors R at steps 4(M-k), k = 0..kmax (or until stop(k,R) is true)"""
    z=[(1+mu*gM[i])/2-m0[i] for i in range(3)]; l=Q["WL"][0]*z[0]+Q["WL"][1]*z[1]+Q["WL"][2]*z[2]
    ib,RA=Q["ib"],Q["RA"]
    a=float(abs(l).upper())+1e-9
    J=max(8,int((log(a)+0.30*Q["prec"])/0.3046)+1)          # sum of later phases about 2^{-0.43 prec}
    c=l*power(Q,J); tot=2*abs(l)*Q["absa"]**J/(1-Q["absa"])
    y=[2*(c*RA[i]).real for i in range(3)]; ya=[abs(t) for t in y]
    r=[Q["F"][i]*(1+arb(0,(Q["two_pi"]*(tot+ya[i]/2+(ya[0]+ya[1]+ya[2])/4)).upper())) for i in range(3)]
    n=J; mk=m0; k=0; res=[]
    while True:
        if n==-4*k:
            R=[(-1)**(int(mk[i])&1)*r[i] for i in range(3)]; res.append(R)
            if k==kmax or stop(k,R): return k,R
            k+=1; mk=tuple((1+x)//2 for x in SiN(tuple(2*x-1 for x in mk)))      # m_{k} : 2m-1 -> S^{-4}(2m-1)
        c=l*power(Q,n); u=[(2*(c*RA[i]).real).cos_pi() for i in range(3)]
        r=[(u[0]*r[0]+u[1]*r[1]+u[2]*r[2])*ib, r[0]*ib, r[1]*ib]; n-=1
def SiN(v):
    for _ in range(4): v=Si(v)
    return v
def nz(x): return x>0 or x<0
def orbit(m0):
    M1=6; prec=160
    while True:
        Q=Qs.setdefault(prec,None) or setup(prec); Qs[prec]=Q; ctx.prec=prec
        mu=2*(m0[0]*Q["F"][0]+m0[1]*Q["F"][1]+m0[2]*Q["F"][2])-1
        gA=arb(114)/100
        def cone(k,R): return (R[1]>0 and R[2]>0 or R[1]<0 and R[2]<0) and mu*Q["ib"]**(4*k)*gA<1
        k0,R=descend(Q,mu,m0,gball(Q,M1+1),M1+1,cone)
        if cone(k0,R): break
        M1*=2; prec=160+int(12*M1)
        if M1>800: return None
    small=None
    for M in range(0,M1+1):
        k,R=descend(Q,mu,m0,g(Q,M),M,lambda k,R:False); c=R[0]-R[2]
        s=(R[0]+R[1]+R[2]); assert s.contains(0)
        if not nz(c): return None
        v=float((abs(c)*Q["beta"]**(4*M)).lower())
        if small is None or v<small[0]: small=(v,M)
    return M1,k0,small
if __name__=="__main__":
    cb.self_test(); Qs={}; t0=time.time()
    Q=setup(160); Qs[160]=Q; b=float(Q["beta"]); f=(1/b,1/b**2,1/b**3); al=complex(float(Q["alpha"].real),float(Q["alpha"].imag))
    # exact norm of x+y/beta+z/beta^2: determinant of the multiplication matrix; B = matrix of 1/beta on (1,1/beta,1/beta^2): 1/beta^3 = 1-1/beta-1/beta^2
    def norm(x,y,z):
        c0=(x,y,z); c1=(z,x-z,y-z); c2=(c1[2],c1[0]-c1[2],c1[1]-c1[2])
        return c0[0]*(c1[1]*c2[2]-c1[2]*c2[1])-c0[1]*(c1[0]*c2[2]-c1[2]*c2[0])+c0[2]*(c1[0]*c2[1]-c1[1]*c2[0])
    assert norm(0,1,0)==1 and norm(2,0,0)==8 and norm(1,1,0)==2*1  # N(1/beta)=1, N(2)=8, N(1+1/beta)=N(beta+1)/N(beta)=2
    lim=(K*b**4)**0.5; ia1,ia2=1/al,1/al**2
    RNG=int(lim/2/0.55)+8                                 # |a|,|b| <= RNG covers |mu'| <= lim (checked below)
    reps=[]; edge=0
    for a in range(-RNG,RNG+1):
        for bb in range(-RNG,RNG+1):
            if a==0 and bb==0: continue
            x=a*f[0]+bb*f[1]; c=-floor(x); mu=2*(x+c)-1
            if mu<b**-4-1e-9: continue
            N=norm(2*c-1,2*a,2*bb)
            if abs(N)<=K and N!=0:
                if abs(mu-b**-4)<1e-9 and not (a==1 and bb==0): continue
                reps.append((abs(N),a,bb,c)); edge=max(edge,abs(a),abs(bb))
    assert edge<RNG-2, (edge,RNG)
    reps.sort(); print(f"K = {K}: {len(reps)} strings with mu > 0 (as many again for the mirror labels); |a|,|b| of the representatives up to {edge}; search range {RNG}",flush=True)
    kmax=0; bad=0; hist={}; mn=None; M1max=0
    for i,(N,a,bb,c) in enumerate(reps):
        r=orbit((a+c,bb+c,c))
        if r is None: bad+=1; print("NOT DECIDED",N,a,bb,c,flush=True); continue
        M1,k0,sm=r; hist[min(k0,20)]=hist.get(min(k0,20),0)+1
        if k0>kmax: kmax=k0; print(f"   new largest cone entry k = {k0} (checked M <= {M1} directly) at ({a},{bb}), norm {N}",flush=True)
        if mn is None or sm[0]<mn[0]: mn=(sm[0],sm[1],a,bb,N)
        if out: out.write(f"{N}\t{a}\t{bb}\t{c}\t{M1}\t{k0}\t{sm[0]:.6e}\t{sm[1]}\n")
        if (i+1)%1000==0: print(f"   {i+1} strings done, {time.time()-t0:.0f} s",flush=True)
    print("cone entry step k: number of strings (20 = 20 or more):",dict(sorted(hist.items())))
    print(f"smallest beta^(4M)|c(nu_M)| among the directly checked M: {mn[0]:.6e} at representative ({mn[2]},{mn[3]}), M = {mn[1]}, norm {mn[4]}")
    print(f"time {time.time()-t0:.0f} s"); print("RESULT:",f"c(nu) != 0 for every label with |N(2nu-1)| <= {K}" if bad==0 else f"{bad} STRINGS NOT DECIDED"); sys.exit(0 if bad==0 else 1)
