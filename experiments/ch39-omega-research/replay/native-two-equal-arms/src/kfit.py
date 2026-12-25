"""Rigorous fit enclosure (python-flint arb).  README sections 2.2 and 3.5.
Given interval weights c_r (r = 12 classes, c_r = n_r * s_r up to a common positive factor), the fit theta in R^6
(theta_p = log X_p, theta_{3+p} = log Z_p) is the unique root of
    F(theta) = sum_r c_r exp(phi_r . theta) (phi_r - tgt) = 0 ,  tgt = (23/200)^3,(9/40)^3.
(The map is scale free in c; existence and uniqueness: strict convexity and coercivity of
log sum_r c_r exp(phi_r.theta - tgt.theta), README Lemma 1.)  krawczyk(cbox) returns arb balls Theta with: for
EVERY c in cbox the root theta(c) lies in Theta (parametric Krawczyk: K inside interior(B) proves a root in B for
each c; uniqueness is global by strict convexity).  Float numpy only chooses the centre and the preconditioner."""
import pickle, os, numpy as np
from flint import arb, arb_mat, fmpq, ctx
ctx.prec=96
_d=pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gmodel.pkl'),'rb'))
CL=_d['CL']; NK=_d['n']
PHI=[[int(r[p]==0) for p in range(3)]+[int(r[p]==2) for p in range(3)] for r in CL]
TG=[fmpq(23,200)]*3+[fmpq(9,40)]*3
TGf=np.array([23/200]*3+[9/40]*3)
Tf=np.array(PHI,float)-TGf
DM=arb_mat([[arb(PHI[r][a])-arb(TG[a]) for a in range(6)] for r in range(12)])   # 12x6, phi - tgt (exact)
iC=CL.index((2,2,2))
def ffit(logc):
    th=np.zeros(6)
    def fv(t):
        v=logc+Tf@t; M=v.max(); return M+np.log(np.exp(v-M).sum())
    for _ in range(200):
        v=logc+Tf@th; v-=v.max(); p=np.exp(v); p/=p.sum()
        g=Tf.T@p; H=(Tf*p[:,None]).T@Tf-np.outer(g,g)
        d=np.linalg.solve(H,-g); f0=fv(th); s=1.0
        while fv(th+s*d)>f0+1e-4*s*(g@d) and s>1e-14: s/=2
        th=th+s*d
        if np.abs(s*d).max()<1e-15: break
    return th
def _w(c,th):
    return [c[r]*(sum((th[a] for a in range(6) if PHI[r][a]),arb(0))).exp() for r in range(12)]
def _FJ(c,th):
    w=_w(c,th)
    Wd=arb_mat([[w[r]] for r in range(12)])
    F=DM.transpose()*Wd                                   # 6x1
    # J[a][b] = sum_r w_r (phi_ra - tg_a) phi_rb
    WP=arb_mat([[w[r]*PHI[r][b] for b in range(6)] for r in range(12)])
    J=DM.transpose()*WP
    return F,J
def krawczyk(c,tries=12):
    cm=[float(b.mid()) for b in c]
    if min(cm)<=0: cm=[max(v,1e-300) for v in cm]
    t0f=ffit(np.log(np.array(cm)))
    W=np.array(cm)*np.exp(np.array(PHI,float)@t0f)
    Jf=(Tf*W[:,None]).T@np.array(PHI,float)
    try: Yf=np.linalg.inv(Jf)
    except np.linalg.LinAlgError: return None
    Y=arb_mat([[arb(Yf[a][b]) for b in range(6)] for a in range(6)])
    t0=[arb(v) for v in t0f]
    F0,_=_FJ(c,t0)
    YF=Y*F0
    r=[2*float(abs(YF[a,0]).upper())+1e-30 for a in range(6)]
    I6=arb_mat([[1 if a==b else 0 for b in range(6)] for a in range(6)])
    for _ in range(tries):
        B=[t0[a]+arb(0,r[a]) for a in range(6)]
        _,J=_FJ(c,B)
        Mx=I6-Y*J
        Dv=arb_mat([[arb(0,r[b])] for b in range(6)])
        Kv=Mx*Dv
        K=[t0[a]-YF[a,0]+Kv[a,0] for a in range(6)]
        if all(B[a].contains_interior(K[a]) for a in range(6)): return K
        if any(not K[a].is_finite() for a in range(6)): return None
        r=[1.5*float(abs(K[a]-t0[a]).upper())+1e-30 for a in range(6)]
        if max(r)>50: return None
    return None
def cone_violated(th):
    """True if every theta in the boxes violates the radial cone: some X_p<1, Z_p>1 or X_p+Z_p<2."""
    for p in range(3):
        if th[p]<0: return 'X%d<1'%(p+1)
        if th[3+p]>0: return 'Z%d>1'%(p+1)
        if th[p].exp()+th[3+p].exp()<2: return 'X+Z%d<2'%(p+1)
    return None
def qenc(c,th):
    w=_w(c,th); W=sum(w[1:],w[0]); return w[iC]/W
def krawczyk_mv(cc,cbox,dc,dx,tries=12,t0f=None):
    """Parametric Krawczyk with a mean-value form in the box parameters x.
    cc[r]   : c_r(x_c) at the box centre (arb),
    cbox[r] : enclosure of c_r over the box,
    dc[r][j]: enclosure of dc_r/dx_j over the box,  dx[j]: arb ball [-h_j,h_j] (x - x_c).
    For x in the box: F(x,t0) in F(x_c,t0) + sum_j (sum_r dc_r/dx_j(box) e^{phi_r.t0}(phi_r-tgt)) dx_j.
    K = t0 - Y F(x,t0) + (I - Y J(cbox,B))(B - t0);  K inside interior(B) proves: for every x in the box the
    unique fit theta(x) lies in K."""
    cm=[max(float(b.mid()),1e-300) for b in cc]
    if t0f is None: t0f=ffit(np.log(np.array(cm)))      # a caller may pass the float centre (any centre is admissible)
    W=np.array(cm)*np.exp(np.array(PHI,float)@t0f)
    Jf=(Tf*W[:,None]).T@np.array(PHI,float)
    try: Yf=np.linalg.inv(Jf)
    except np.linalg.LinAlgError: return None
    Y=arb_mat([[arb(Yf[a][b]) for b in range(6)] for a in range(6)])
    t0=[arb(v) for v in t0f]
    E=[(sum((t0[a] for a in range(6) if PHI[r][a]),arb(0))).exp() for r in range(12)]
    nj=len(dx)
    Fx=[sum((cc[r]*E[r]*(PHI[r][a]-TG[a]) for r in range(12)),arb(0)) for a in range(6)]
    for j in range(nj):
        for a in range(6):
            Fx[a]+=sum((dc[r][j]*E[r]*(PHI[r][a]-TG[a]) for r in range(12)),arb(0))*dx[j]
    YF=Y*arb_mat([[f] for f in Fx])
    r=[2*float(abs(YF[a,0]).upper())+1e-30 for a in range(6)]
    I6=arb_mat([[1 if a==b else 0 for b in range(6)] for a in range(6)])
    for _ in range(tries):
        B=[t0[a]+arb(0,r[a]) for a in range(6)]
        _,J=_FJ(cbox,B)
        Kv=(I6-Y*J)*arb_mat([[arb(0,r[b])] for b in range(6)])
        K=[t0[a]-YF[a,0]+Kv[a,0] for a in range(6)]
        if all(B[a].contains_interior(K[a]) for a in range(6)): return K
        if any(not K[a].is_finite() for a in range(6)): return None
        r=[1.5*float(abs(K[a]-t0[a]).upper())+1e-30 for a in range(6)]
        if max(r)>50: return None
    return None
