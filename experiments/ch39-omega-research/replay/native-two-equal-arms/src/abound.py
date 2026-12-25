"""Rigorous bound for the second-order term of Q along rays (Lemma H, README section 3.1).
For the fitted law p (any L), with a_i = residual of the class indicator e_i after the p-weighted projection Pi
onto span(1, phi) (a_i(r) = A[r,i], A = I - H P):
   Hess_ik = sum_r p_r a_i(r) a_O(r) a_k(r)          (M = P A)
so for any vector L:  L^T Hess L = E_p[(a.L)^2 a_O] >= -alpha E_p[(a.L)^2] >= -alpha sum_k p_k L_k^2,
alpha = max_r max(0,-a_O(r)); the last step because Pi is an orthogonal projection in L2(p) and the five class
indicators are disjoint.  Hence over a cube K: L^T Hess(L') L >= - sum_k c_k L_k^2 for all L' in K with
c_k = sup_{L' in K} alpha(L') p_k(L').
cvec(Lbox): upper bounds of alpha*p_k over an L-box, using mean-value forms
  A(Lbox) in A(Lc) + sum_s dA_s(Lbox) (L_s - Lc_s),  dA_s = -H dP_s A,  dP_s = diag(M[:,s]),
  p(Lbox) in p(Lc) + sum_s M[:,s](Lbox) (L_s - Lc_s),
intersected with the direct (naive) enclosures.  alpha is the exact maximum of the arb upper endpoints (no
conversion to floats), so alpha >= sup(-a_O)^+ rigorously."""
from flint import arb, arb_mat
import core
O=core.OI; IDX=core.IDX
def _all(Lbox):
    th=core.krawczyk(Lbox)
    if th is None: return None
    p=core.pvec(Lbox,th); M,A=core.mats(p)
    P=arb_mat(12,12)
    for r in range(12): P[r,r]=p[r]
    G=core.PT.transpose()*P*core.PT; H=core.PT*G.inv()*core.PT.transpose()
    return p,M,A,H
def isect(a,b):
    lo=max(a.lower(),b.lower()); hi=min(a.upper(),b.upper())
    assert lo<=hi
    return arb.union(lo,hi)
def cvec(Lbox):
    Lc=[arb(b.mid()) for b in Lbox]
    c=_all(Lc); b=_all(Lbox)
    if c is None or b is None: return None
    pc,Mc,Ac,Hc=c; pb,Mb,Ab,Hb=b
    dL=[Lbox[s]-Lc[s] for s in range(5)]
    aO=[Ac[r,O] for r in range(12)]; pk=[pc[k] for k in IDX]
    for si,s in enumerate(IDX):
        dP=arb_mat(12,12)
        for r in range(12): dP[r,r]=Mb[r,s]
        dA=-(Hb*dP*Ab)
        for r in range(12): aO[r]+=dA[r,O]*dL[si]
        for j,k in enumerate(IDX): pk[j]+=Mb[k,s]*dL[si]
    aO=[isect(aO[r],Ab[r,O]) for r in range(12)]
    pk=[isect(pk[j],pb[IDX[j]]) for j in range(5)]
    # alpha: exact maximum of the arb upper endpoints (a float conversion could round down)
    al=arb(0)
    for r in range(12):
        u=(-aO[r]).upper()
        if u>al: al=u
    return [al*pk[j].upper() for j in range(5)], al
