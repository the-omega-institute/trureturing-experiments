"""Linear refutation of feasibility (README section 3.6, Lemma 4).  Premises: p >= 0, sum p = 1, (E) the six
marginal equations, (R1) the 39 class comparisons p_r/(n_r s_r) >= p_r'/(n_r' s_r') implied by X_p >= 1 >= Z_p,
(R2) the three inequalities 4 p_{s_p dd}/sigma_p + (4/3) p_{c_p dd}/tau_p >= 2 p_ddd implied by X_p + Z_p >= 2
(sigma_p = s_{s_p dd}/s_ddd, tau_p = s_{c_p dd}/s_ddd).  Every row is written as  sum_r a_r p_r <= 0  with interval
coefficients a_r.
rows(lo,hi): rows from interval values lo[r] <= t*s_r <= hi[r] on a box, for one common positive factor t (the
inequalities are homogeneous of degree 0 in the s_r).  check_rows(R): a float LP proposes a dual vector, which is
rounded to rationals and re-verified in arb; returns the Farkas gap > 0 (box refuted) or None."""
import numpy as np
from flint import arb, fmpq
from scipy.optimize import linprog
import kfit
CL=kfit.CL; NN=kfit.NK
PH=[[int(r[p]==0) for p in range(3)]+[int(r[p]==2) for p in range(3)] for r in CL]
iD=CL.index((1,1,1)); iSd=[CL.index(r) for r in [(0,1,1),(1,0,1),(1,1,0)]]; iCd=[CL.index(r) for r in [(2,1,1),(1,2,1),(1,1,2)]]
TG=[fmpq(23,200),fmpq(9,40)]
EQ=[]
for p in range(3):
    EQ.append(([1 if CL[r][p]==0 else 0 for r in range(12)],TG[0]))
    EQ.append(([1 if CL[r][p]==2 else 0 for r in range(12)],TG[1]))
PAIRS=[(r,r2) for r in range(12) for r2 in range(12) if r!=r2 and all(PH[r][j]>=PH[r2][j] for j in range(3)) and all(PH[r][j]<=PH[r2][j] for j in range(3,6))]
assert len(PAIRS)==39
def rows(lo,hi):
    out=[]
    for (r,r2) in PAIRS:
        Alo=NN[r]*lo[r]; Ahi=NN[r]*hi[r]; Blo=NN[r2]*lo[r2]; Bhi=NN[r2]*hi[r2]
        al=(Alo/(Alo+Bhi),Ahi/(Ahi+Blo))
        out.append({r2:al, r:(al[0]-1,al[1]-1)})          # al p_r2 - (1-al) p_r <= 0
    for p in range(3):
        a1,a2,a3=lo[iCd[p]],lo[iSd[p]],lo[iSd[p]]*lo[iCd[p]]/hi[iD]
        b1,b2,b3=hi[iCd[p]],hi[iSd[p]],hi[iSd[p]]*hi[iCd[p]]/lo[iD]
        f1=(a1/(a1+b2+b3),b1/(b1+a2+a3)); f2=(a2/(b1+a2+b3),b2/(a1+b2+a3)); f3=(a3/(b1+b2+a3),b3/(a1+a2+b3))
        out.append({iSd[p]:(-4*f1[1],-4*f1[0]), iCd[p]:(-4*f2[1]/3,-4*f2[0]/3), iD:(2*f3[0],2*f3[1])})
    return out
NU=len(PAIRS)+3
Aeq=np.array([e[0] for e in EQ],float); beq=np.array([float(e[1]) for e in EQ])
def dual_float(Aub):
    m1=len(EQ); m2=Aub.shape[0]
    c=np.concatenate([beq,-beq,np.zeros(m2),[-1.0]])
    A=np.hstack([-Aeq.T,Aeq.T,-Aub.T,np.ones((12,1))]); b=np.zeros(12)
    A=np.vstack([A,np.concatenate([np.ones(2*m1+m2),[0]])[None,:]]); b=np.concatenate([b,[1.0]])
    res=linprog(c,A_ub=A,b_ub=b,bounds=[(0,None)]*(2*m1+m2)+[(None,None)],method='highs')
    if res.status!=0 or -res.fun<=1e-12: return None
    x=res.x; return x[:m1]-x[m1:2*m1], x[2*m1:2*m1+m2]
def rat(x,den=2**30): return fmpq(int(round(x*den)),den)
def check(lo,hi): return check_rows(rows(lo,hi))
def check_rows(R):
    Alo=np.zeros((NU,12))
    for j,row in enumerate(R):
        for r,(a,b) in row.items():
            l=float(arb.union(a,b).lower())
            if not np.isfinite(l): return None
            Alo[j,r]=l
    y=dual_float(Alo)
    if y is None: return None
    ye=[rat(x) for x in y[0]]; yu=[rat(max(x,0)) for x in y[1]]
    by=sum((ye[i]*EQ[i][1] for i in range(len(EQ))),fmpq(0))
    cmin=None
    for r in range(12):
        tot=arb(sum((ye[i]*EQ[i][0][r] for i in range(len(EQ))),fmpq(0)))
        for j,row in enumerate(R):
            if yu[j]!=0 and r in row:
                a,b=row[r]; tot+=yu[j]*arb.union(a,b)
        cmin=tot.lower() if cmin is None else min(cmin,tot.lower())
    gap=cmin-by
    return gap if gap>0 else None
