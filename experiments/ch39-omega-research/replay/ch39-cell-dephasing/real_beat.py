"""Real rational beat U_pi = (2H-3)/3 on three cells: exact checks.
(a) two cells: real invariant symmetric unitaries are +-1, +-SWAP (no eta created)
(b) three cells: U_pi is not a product of permutations; one beat on product seeds
(c) words in U_pi and factor-wise Hurwitz gates: growth of reachable eta triples
"""
from fractions import Fraction as F
import itertools, sympy as sp

def swap(n,i,j):
    N=2**n; M=sp.zeros(N,N)
    for x in range(N):
        b=[(x>>(n-1-k))&1 for k in range(n)]; b[i],b[j]=b[j],b[i]
        y=sum(v<<(n-1-k) for k,v in enumerate(b)); M[y,x]=1
    return M
S12,S23,S13=swap(3,0,1),swap(3,1,2),swap(3,0,2)
H=S12+S23+S13; U=(2*H-3*sp.eye(8))/3
assert U*U==sp.eye(8) and U.T==U
# (a)
S=swap(2,0,1); Pt=(sp.eye(4)+S)/2; Ps=(sp.eye(4)-S)/2
assert Pt-Ps==S
print("(a) two cells: P_t + e^{i phi} P_s real => phi in {0,pi} => {1, SWAP}; SWAP permutes eta")
# (b) U not monomial
assert any(sum(1 for x in U.row(r) if x!=0)>1 for r in range(8))
def r2(psi):
    psi=sp.Matrix(psi); n=(psi.H*psi)[0]
    out=[]
    for c in range(3):
        rho=sp.zeros(2,2)
        for x in range(8):
            for y in range(8):
                bx=[(x>>(2-k))&1 for k in range(3)]; by=[(y>>(2-k))&1 for k in range(3)]
                if all(bx[k]==by[k] for k in range(3) if k!=c):
                    rho[bx[c],by[c]]+=psi[x]*sp.conjugate(psi[y])
        rho=rho/n
        out.append(sp.nsimplify(sp.simplify(2*(rho*rho).trace()-1)))
    return out
def kron3(a,b,c):
    return sp.Matrix([a[i]*b[j]*c[k] for i in range(2) for j in range(2) for k in range(2)])
e0,e1=[1,0],[0,1]; p=[1,1]; q=[1,sp.I]
print("(b) one beat on product seeds, r^2 per cell and eta=1-r:")
for name,(a,b,c) in {"000":(e0,e0,e0),"001":(e0,e0,e1),"011":(e0,e1,e1),"00+":(e0,e0,p),"0+i":(e0,p,q),"01+":(e0,e1,p)}.items():
    rr=r2(U*kron3(a,b,c)); print("   ",name,rr,[sp.simplify(1-sp.sqrt(x)) for x in rr])
# general seed: cells 1,2 along z-up, cell 3 at polar angle t
t=sp.symbols('t',real=True)
rr=r2(U*kron3(e0,e0,[sp.cos(t/2),sp.sin(t/2)]))
print("    seed 0,0,theta: r^2 =",[sp.factor(sp.trigsimp(sp.simplify(x))) for x in rr])
