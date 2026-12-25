"""Box certificate for the charts S1, S2 (middle region) and S1q, S2q (two equal short arms).  README sections 3-4.
Notation: q = Q(L), L in R^5 the log-multipliers (A, B1, B2, B3, C), q_tri = Q(0), rho0 = grad Q(0) (core.rho_point).
Second-order bound (Lemma H; abound.py, cells.py): if every cell of side 1/32 meeting S = {tL: t in [0,1]} has
constants c_k (upper bounds of alpha*p_k on the cell), then
   q - q_tri = rho0.L + int_0^1 (1-t) L^T Hess(tL) L dt  >=  Phi(L) := rho0.L - (1/2) sum_k c_k L_k^2 .
Each leaf box of the chart is accepted by ONE of:
 (Qb)   Phi > 0 on the box, directly: L_k = sum_r CK[k][r] log s_r (exact identity), centred form of Phi in the
        chart variables intersected with the natural form;
 (Qa)   Phi/fac > 0 on the box, desingularised: chart identity m_k - 1 = fac*G_k/D_k (desing.py, exact),
        lt_k = L_k/fac = e_k psi(y_k), Phi/fac = rho0.e + rho0.(e(psi-1)) - (1/2) sum_k c_k lt_k L_k;
        either way q > q_tri at every point of the box with fac > 0;
 (I_K)  infeasibility: parametric Krawczyk with a mean-value form encloses the fit and every point of the
        enclosure violates one cone inequality;
 (I_LP) infeasibility: the linear necessary conditions are refuted by a Farkas certificate (lpcert.py).
Boxes without any point of the chart region (exact rational tests in outside()) are skipped.  A float fit at the
box centre only ORDERS the tests and is not part of any proof: boxes whose centre is float-infeasible by more
than DELTA try the infeasibility tests first, boxes whose centre is float-feasible never try them.
Usage: python3 cert_mid3.py CHART lo1 hi1 lo2 hi2 lo3 hi3 lo4 hi4 [--prog FILE] [--mut rhoA|rhoB|noQ] [--nofeas]
  --nofeas  never use the infeasibility tests; an ok=True result then holds without feasibility.
  --mut     mutation controls: rhoA / rhoB flip the sign of the A / B components of rho0, noQ switches the
            positivity tests off (every box tries only the infeasibility tests).  A mutated run must FAIL.
  --prog    append progress lines to FILE every 120 s."""
import sys, pickle, time, os, sympy as sp
from flint import arb, fmpq, ctx
import core, kfit, lpcert, cells
ctx.prec=96
args=sys.argv[1:]; CH=args.pop(0)
prog=None; MUT=''; NOFEAS=False
if '--prog' in args: i=args.index('--prog'); prog=args[i+1]; del args[i:i+2]
if '--mut' in args: i=args.index('--mut'); MUT=args[i+1]; del args[i:i+2]
assert MUT in ('','rhoA','rhoB','noQ'), MUT
if '--nofeas' in args: args.remove('--nofeas'); NOFEAS=True
fq=lambda s: fmpq(*map(int,s.split('/'))) if '/' in s else fmpq(int(s))
d=pickle.load(open('desing_%s.pkl'%CH,'rb')); V=list(d['vars']); NV=len(V)
box0=[(fq(args[2*i]),fq(args[2*i+1])) for i in range(NV)]
KEYS=['A','B1','B2','B3','C']
names=[str(x) for x in V]
def mk(e):
    e=sp.expand(e)
    hh=sp.horner(e,wrt=V) if e.free_symbols else e
    return eval('lambda %s: arb(0)+(%s)'%(','.join(names),hh))
Gs={};Ds={}
for k in KEYS:
    G=d['G'][k]; D=d['D'][k]
    Gs[k]=(mk(G),[mk(sp.diff(G,x)) for x in V]); Ds[k]=(mk(D),[mk(sp.diff(D,x)) for x in V])
SF=[(mk(s),[mk(sp.diff(s,x)) for x in V]) for s in d['S']]
if CH=='S1':     # V = v,x,z1,z ; x1 = 1/v >= x ; arms 2,3 = (x,z) ; cone: z1 >= 2-1/v, z >= 2-x
    fac=lambda U: U[0]
    def outside(b):
        (vl,vh),(xl,xh),(z1l,z1h),(zl,zh)=b
        return vl*xl>1 or (vl>0 and z1h+1/vl<2) or zh+xh<2
elif CH=='S2':   # V = u1,a1,x,z ; x1 = 1+u1 <= x, z1 = 1-a1 u1 >= 0 ; arms 2,3 = (x,z) ; z >= 2-x
    fac=lambda U: U[0]
    def outside(b):
        (ul,uh),(al,ah),(xl,xh),(zl,zh)=b
        return 1+ul>xh or al*ul>1 or zh+xh<2
elif CH=='S1q':  # V = v,u,z1,a ; x1=1/v ; arms 2,3 = (1+u, 1-a u) ; fac = v u^2
    fac=lambda U: U[0]*U[1]**2
    def outside(b):
        (vl,vh),(ul,uh),(z1l,z1h),(al,ah)=b
        return vl>0 and z1h+1/vl<2
elif CH=='S2q':  # V = u1,a1,u,a ; arm 1 = (1+u1, 1-a1 u1) ; arms 2,3 = (1+u, 1-a u) ; fac = u1 u^2
    fac=lambda U: U[0]*U[2]**2
    def outside(b):
        (u1l,u1h),(a1l,a1h),(ul,uh),(al,ah)=b
        return a1l*u1l>1
rho0=core.rho_point([arb(0)]*5)
if MUT=='rhoB': rho0=[rho0[0]]+[-r for r in rho0[1:4]]+[rho0[4]]
if MUT=='rhoA': rho0=[-rho0[0]]+rho0[1:]
_CL=kfit.CL; _ix=_CL.index
_sdd=[_ix(r) for r in [(0,1,1),(1,0,1),(1,1,0)]]; _cdd=[_ix(r) for r in [(2,1,1),(1,2,1),(1,1,2)]]
_spcc=[_ix(r) for r in [(0,2,2),(2,0,2),(2,2,0)]]; _D=_ix((1,1,1))
def _row(num,den):
    c=[0]*12
    for r in num: c[r]+=1
    for r in den: c[r]-=1
    assert sum(c)==0; return c
CK=[_row([_ix((0,0,0)),_D,_D],_sdd)]
for p_ in range(3):
    q_=[0,1,2]; q_.remove(p_); CK.append(_row([_spcc[p_],_D,_D],[_sdd[p_],_cdd[q_[0]],_cdd[q_[1]]]))
CK.append(_row([_ix((2,2,2)),_D,_D],_cdd))
def isect(a,b):
    lo=max(a.lower(),b.lower()); hi=min(a.upper(),b.upper())
    return arb.union(lo,hi) if lo<=hi else None
def Lenc(U,C,Dl):
    sU=[SF[r][0](*U) for r in range(12)]; sC=[SF[r][0](*C) for r in range(12)]
    if not all(v>0 for v in sU): return None
    dS=[[f(*U)/sU[r] for f in SF[r][1]] for r in range(12)]
    lsC=[v.log() for v in sC]; lsU=[v.log() for v in sU]
    Lc=[sum((CK[k][r]*lsC[r] for r in range(12) if CK[k][r]),arb(0)) for k in range(5)]
    dL=[[sum((CK[k][r]*dS[r][j] for r in range(12) if CK[k][r]),arb(0)) for j in range(NV)] for k in range(5)]
    Lb=[]
    for k in range(5):
        nat=sum((CK[k][r]*lsU[r] for r in range(12) if CK[k][r]),arb(0))
        cen=Lc[k]+sum((dL[k][j]*Dl[j] for j in range(NV)),arb(0))
        x=isect(nat,cen)
        if x is None: return None
        Lb.append(x)
    return Lc,Lb,dL
def sq(a): return abs(a)**2
ERR=[]
def testQb(Lc,Lb,dL,c,Dl):
    nat=sum((rho0[k]*Lb[k]-c[k]*sq(Lb[k])/2 for k in range(5)),arb(0))
    cen=sum((rho0[k]*Lc[k]-c[k]*sq(Lc[k])/2 for k in range(5)),arb(0))
    err=[]
    for j in range(NV):
        t=sum(((rho0[k]-c[k]*Lb[k])*dL[k][j] for k in range(5)),arb(0))*Dl[j]
        cen+=t; err.append(float(abs(t).upper()))
    lo=max(nat.lower(),cen.lower())
    ERR[:]=err
    return lo if lo>0 else None
def testQa(U,C,Dl,Lb):
    e=[];F0c=arb(0);gr=[arb(0)]*NV
    for i,k in enumerate(KEYS):
        g,gg=Gs[k]; dd,dg=Ds[k]
        GU=g(*U); DU=dd(*U)
        if not DU>0: return None,None
        GC=g(*C); DC=dd(*C)
        gU=[f(*U) for f in gg]; dU=[f(*U) for f in dg]
        de=[(gU[j]*DU-GU*dU[j])/(DU*DU) for j in range(NV)]
        nat=GU/DU; cen=GC/DC+sum((de[j]*Dl[j] for j in range(NV)),arb(0))
        x=isect(nat,cen)
        if x is None: return None,None
        e.append(x)
        F0c+=rho0[i]*GC/DC
        for j in range(NV): gr[j]+=rho0[i]*de[j]
    F0=F0c+sum((gr[j]*Dl[j] for j in range(NV)),arb(0))
    F0=arb.union(max(F0.lower(),sum((rho0[i]*e[i] for i in range(5)),arb(0)).lower()),F0.upper())
    if F0.upper()<=0: return None,gr
    P=fac(U)
    y=[P*ek for ek in e]
    if not all(yk>-1 for yk in y): return None,gr
    ps1=[arb.union(arb(0),-yk/(1+yk)) for yk in y]
    lt=[e[i]*(1+ps1[i]) for i in range(5)]
    L=[(1+y[k]).log() for k in range(5)]
    if Lb is not None: L=[isect(L[k],Lb[k]) for k in range(5)]
    if any(x is None for x in L): return None,gr
    if max(float(x.rad()) for x in L)>RADMAX: return None,gr
    c=cells.cmax(L)
    if c is None: return None,gr
    D1=sum((rho0[i]*e[i]*ps1[i] for i in range(5)),arb(0))
    S=sum((c[k]*arb((lt[k]*L[k]).upper()) for k in range(5)),arb(0))   # lt_k L_k = L_k^2/fac >= 0
    tot=F0.lower()+D1.lower()-S.upper()/2
    if tot>0: return tot,gr
    return None,gr
def testI(U,C,Dl,thc=None):
    cb=[]; lo=[]; hi=[]
    for r in range(12):
        v=SF[r][0](*U)
        if not v.lower()>=0: v=arb.union(arb(0),v.upper())
        cb.append(kfit.NK[r]*v); lo.append(v.lower()); hi.append(v.upper())
    if all(float(l)>0 for l in lo):
        cc=[kfit.NK[r]*SF[r][0](*C) for r in range(12)]
        dc=[[kfit.NK[r]*f(*U) for f in SF[r][1]] for r in range(12)]
        th=kfit.krawczyk_mv(cc,cb,dc,Dl,t0f=thc)
        if th is not None:
            if kfit.cone_violated(th): return 'K'
    if lpcert.check(lo,hi) is not None: return 'LP'
    return None
RADMAX=float(os.environ.get('RADMAX','0.06'))
# 'skip_T1' stays 0: no box is delegated to another theorem (the key keeps the RESULT format, README section 9)
stats={'vol':0.0,'leaves':0,'Qa':0,'Qb':0,'I_K':0,'I_LP':0,'skipped':0,'skip_out':0,'skip_T1':0,'maxdepth':0,'minmargin':None,'minQa':None,'minQb':None}
DELTA=float(os.environ.get('DELTA','1e-3'))
import numpy as _np
def fmargin(C):
    cm=_np.array([max(float((kfit.NK[r]*SF[r][0](*C)).mid()),1e-300) for r in range(12)])
    th=kfit.ffit(_np.log(cm)); X=_np.exp(th[:3]); Z=_np.exp(th[3:])
    m=min((X-1).min(),(1-Z).min(),(X+Z-2).min())
    if not _np.isfinite(m) or not _np.all(_np.isfinite(th)): return -1.0, None   # unknown: allow the infeasibility test
    return m, th
def iv(a,b): return arb.union(arb(a),arb(b))
t0=time.time(); last=[t0]
WID=[float(b-a) for a,b in box0]
def run():
    stack=[(box0,0)]
    while stack:
        box,dep=stack.pop()
        bv=1.0
        for i,(a,b) in enumerate(box): bv*=float(b-a)/WID[i]
        if outside(box):
            stats['skipped']+=1; stats['vol']+=bv; stats['skip_out']+=1; continue
        U=[iv(a,b) for a,b in box]; C=[arb((a+b)/2) for a,b in box]; Dl=[arb(0,(b-a)/2) for a,b in box]
        ok=None; gr=None; m=None; ERR[:]=[]
        mc,thc=fmargin(C) if not NOFEAS else (1.0,None)
        if MUT=='noQ': mc=-1.0                         # negative control: try the infeasibility test on every box
        triedI=False
        if not NOFEAS and mc<-DELTA:
            w=testI(U,C,Dl,thc); triedI=True
            if w: ok='I_'+w
        le=Lenc(U,C,Dl) if (ok is None and MUT!='noQ') else None; Lb=None
        if le is not None:
            Lc,Lb,dL=le
            c=cells.cmax(Lb) if max(float(x.rad()) for x in Lb)<=RADMAX else None
            if c is not None:
                m=testQb(Lc,Lb,dL,c,Dl)
                if m is not None: ok='Qb'
        if ok is None and MUT!='noQ':                 # --mut noQ: negative control, positivity tests off
            m,gr=testQa(U,C,Dl,Lb)
            if m is not None: ok='Qa'
        if ok in ('Qa','Qb'):
            if stats['minmargin'] is None or m<stats['minmargin']: stats['minmargin']=m
            kk='min'+ok
            if stats[kk] is None or m<stats[kk]: stats[kk]=m
        if ok is None and not NOFEAS and not triedI and mc<=0:
            w=testI(U,C,Dl,thc)
            if w: ok='I_'+w
        if ok:
            stats['vol']+=bv; stats['leaves']+=1; stats[ok]+=1; stats['maxdepth']=max(stats['maxdepth'],dep)
            if prog and time.time()-last[0]>120:
                last[0]=time.time(); open(prog,'a').write('%.0fs %s cells=%s stack=%d\n'%(time.time()-t0,stats,cells.stats,len(stack)))
            continue
        if dep>60: print('FAIL',[(str(a),str(b)) for a,b in box]); return False
        wid=[float(b-a) for a,b in box]
        if ERR and dep%3!=2:
            jj=max(range(NV),key=lambda i:ERR[i])
        elif gr is not None and dep%2==1:
            sc=[float(abs(gr[j]).upper())*wid[j] for j in range(NV)]
            jj=max(range(NV),key=lambda i:sc[i])
        else: jj=max(range(NV),key=lambda i:wid[i]/WID[i])
        a,b=box[jj]; mid=(a+b)/2
        for half in ((a,mid),(mid,b)):
            nb=list(box); nb[jj]=half; stack.append((nb,dep+1))
    return True
ok=run()
import hashlib
_files=['cert_mid3.py','cells.py','abound.py','kfit.py','core.py','lpcert.py','gmodel.pkl','desing_%s.pkl'%CH]
_sha=' '.join('%s:%s'%(f,hashlib.sha256(open(f,'rb').read()).hexdigest()[:16]) for f in _files)   # provenance
msg='RESULT mid3 %s box=%s ok=%s %s cells=%s %.1fs sha=[%s]'%(CH,[(str(a),str(b)) for a,b in box0],ok,stats,cells.stats,time.time()-t0,_sha)
print(msg)
if prog: open(prog,'a').write(msg+'\n')
