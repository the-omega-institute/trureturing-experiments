"""Rigorous core (python-flint arb, outward rounding) for the 12-class multiplier model.  README section 2.
w_r = n_r * exp(ell_r + theta . phi_r); ell = 0 on the 7 gauge classes and ell = (L_A, L_B1, L_B2, L_B3, L_C) on
the classes (0,0,0), (0,2,2), (2,0,2), (2,2,0), (2,2,2).  The fit theta solves sum_r w_r (phi_r - tgt) = 0 with
tgt = (23/200)^3, (9/40)^3.  Float numpy only chooses centres and preconditioners; every decision uses arb."""
import pickle, numpy as np
from flint import arb, fmpq, ctx
ctx.prec=128
g=pickle.load(open('gmodel.pkl','rb')); CL=g['CL']; NK=g['n']
PHI=[[int(r[p]==0) for p in range(3)]+[int(r[p]==2) for p in range(3)] for r in CL]
TG=[fmpq(23,200)]*3+[fmpq(9,40)]*3
TGf=np.array([23/200]*3+[9/40]*3)
IDX=[CL.index(r) for r in [(0,0,0),(0,2,2),(2,0,2),(2,2,0),(2,2,2)]]
# float fit (only to choose centres / preconditioner)
Tf=np.array(PHI,float)-TGf
def ffit(ell):
    lc=np.log(np.array(NK,float))+ell; th=np.zeros(6)
    def fv(t):
        v=lc+Tf@t; M=v.max(); return M+np.log(np.exp(v-M).sum())
    for _ in range(200):
        v=lc+Tf@th; v-=v.max(); p=np.exp(v); p/=p.sum()
        gg=Tf.T@p; H=(Tf*p[:,None]).T@Tf-np.outer(gg,gg)
        d=np.linalg.solve(H,-gg); f0=fv(th); s=1.0
        while fv(th+s*d)>f0+1e-4*s*(gg@d) and s>1e-14: s/=2
        th=th+s*d
        if np.abs(s*d).max()<1e-16: break
    return th
def weights(ellb,th):
    """ellb: 12 arb (log multipliers), th: 6 arb -> 12 arb weights"""
    return [NK[r]*(ellb[r]+sum((th[j] for j in range(6) if PHI[r][j]),arb(0))).exp() for r in range(12)]
def Fjac(ellb,th):
    w=weights(ellb,th)
    F=[sum((w[r]*(PHI[r][a]-TG[a]) for r in range(12)),arb(0)) for a in range(6)]
    J=[[sum((w[r]*(PHI[r][a]-TG[a]) for r in range(12) if PHI[r][b]),arb(0)) for b in range(6)] for a in range(6)]
    return F,J
def ell12(Lbox):
    e=[arb(0)]*12
    for k,i in enumerate(IDX): e[i]=Lbox[k]
    return e
def krawczyk(Lbox,tries=15):
    """Lbox: 5 arb balls. Returns 6 arb balls Theta s.t. for every L in Lbox the fit theta(L) is the unique
    root in Theta (parametric Krawczyk).  None on failure."""
    Lmid=np.array([float(b.mid()) for b in Lbox]); em=np.zeros(12); em[IDX]=Lmid
    t0f=ffit(em); t0=[arb(v) for v in t0f]
    _,Jm=Fjac(ell12([arb(v) for v in Lmid]),t0)
    Jf=np.array([[float(Jm[a][b].mid()) for b in range(6)] for a in range(6)])
    Yf=np.linalg.inv(Jf); Y=[[arb(Yf[a][b]) for b in range(6)] for a in range(6)]
    eb=ell12(Lbox)
    F0,_=Fjac(eb,t0)
    YF=[sum((Y[a][b]*F0[b] for b in range(6)),arb(0)) for a in range(6)]
    r=[2*float(abs(v).upper())+1e-30 for v in YF]
    for _ in range(tries):
        B=[t0[a]+arb(0,r[a]) for a in range(6)]
        _,J=Fjac(eb,B)
        K=[]
        for a in range(6):
            s=t0[a]-YF[a]
            for b in range(6):
                YJ=sum((Y[a][c]*J[c][b] for c in range(6)),arb(0))
                s+=((1 if a==b else 0)-YJ)*arb(0,r[b])
            K.append(s)
        if all(B[a].contains_interior(K[a]) for a in range(6)): return K
        r=[1.5*float(abs(K[a]-t0[a]).upper())+1e-30 for a in range(6)]
    return None

# ---------- matrix form (arb_mat):  M = P(I - H P), H = Phi~ G^{-1} Phi~^T, G = Phi~^T P Phi~.
# rho_i = M[i,O];  d p/d ell = M;  d rho_i / d ell_k = sum_r A[r,i] A[r,O] M[r,k],  A = I - H P.
from flint import arb_mat
OI=CL.index((2,2,2))
PT=arb_mat([[1]+PHI[r] for r in range(12)])
def mats(p):
    P=arb_mat(12,12)
    for r in range(12): P[r,r]=p[r]
    G=PT.transpose()*P*PT
    H=PT*G.inv()*PT.transpose()
    A=arb_mat(12,12)
    HP=H*P
    for i in range(12):
        for j in range(12): A[i,j]=(1 if i==j else 0)-HP[i,j]
    return P*A, A
def pvec(Lbox,th):
    w=weights(ell12(Lbox),th); S=sum(w[1:],w[0]); return [v/S for v in w]
def rho_point(L0):
    """L0: 5 exact/arb values (narrow). returns 5 arb rho_k"""
    th=krawczyk(L0)
    if th is None: return None
    M,_=mats(pvec(L0,th))
    return [M[i,OI] for i in IDX]
