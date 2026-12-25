"""Rigorous L vector and feasibility of one rational arm configuration (README section 6.3; arb, prec 128).
Same fit and cone check as feaspt_cert.py; in addition L = log(A,B1,B2,B3,C) is enclosed from the exact rational
class sums.  Purpose: exhibit FEASIBLE points with max_k |L_k| > 1/4; such a point can never be accepted by Qa/Qb
with the cell grid R = 1/4 (cmax needs max|L| < R) nor by I_K/I_LP (they only accept boxes without feasible
points), so any certificate run with R = 1/4 on a piece containing it must end in FAIL.
Usage: python3 Lpoint_cert.py x1 x2 x3 z1 z2 z3"""
import sys, pickle, sympy as sp
from flint import arb, fmpq, ctx
import kfit
ctx.prec=128
fq=lambda s: fmpq(*map(int,s.split('/'))) if '/' in s else fmpq(int(s))
vals=[fq(a) for a in sys.argv[1:7]]
g=pickle.load(open('gmodel.pkl','rb')); CL=g['CL']; NN=g['n']; S=g['s']
xs=sp.symbols('x1:4'); zs=sp.symbols('z1:4')
def classsums(v):
    sub=dict(zip(list(xs)+list(zs),[sp.Rational(int(a.p),int(a.q)) for a in v]))
    return [fmpq(int(sp.Rational(e.subs(sub)).p),int(sp.Rational(e.subs(sub)).q)) for e in S]
x1,x2,x3,z1,z2,z3=vals
for x,z in [(x1,z1),(x2,z2),(x3,z3)]: assert x>=1 and 1>=z>=0 and x+z>=2, 'arm not in the arm cone'
s=classsums(vals); assert all(v>0 for v in s)
ls=[arb(v).log() for v in s]; I=CL.index
iA=I((0,0,0)); iC=I((2,2,2)); iB=[I(r) for r in [(0,2,2),(2,0,2),(2,2,0)]]
iSd=[I(r) for r in [(0,1,1),(1,0,1),(1,1,0)]]; iCd=[I(r) for r in [(2,1,1),(1,2,1),(1,1,2)]]; iD=I((1,1,1))
L=[ls[iA]+2*ls[iD]-sum(ls[i] for i in iSd)]
for p in range(3):
    q=[0,1,2]; q.remove(p); L.append(ls[iB[p]]+2*ls[iD]-ls[iSd[p]]-ls[iCd[q[0]]]-ls[iCd[q[1]]])
L.append(ls[iC]+2*ls[iD]-sum(ls[i] for i in iCd))
c=[arb(NN[r]*s[r]) for r in range(12)]; th=kfit.krawczyk(c); assert th is not None, 'Krawczyk failed'
X=[th[p].exp() for p in range(3)]; Z=[th[3+p].exp() for p in range(3)]
ok=all(X[p]>1 for p in range(3)) and all(Z[p]<1 for p in range(3)) and all(X[p]+Z[p]>2 for p in range(3))
mn=min([X[p]-1 for p in range(3)]+[1-Z[p] for p in range(3)]+[X[p]+Z[p]-2 for p in range(3)],key=lambda a: float(a.mid()))
print('arms x=',[str(a) for a in (x1,x2,x3)],' z=',[str(a) for a in (z1,z2,z3)])
print('L =',[a.str(8) for a in L])
big=[k for k in range(5) if abs(L[k])>arb(1)/4]
print('max_k|L_k| > 1/4 certified for k =',[k+1 for k in big])
print('feasible, all 9 cone inequalities strict:',ok,'  smallest cone margin',mn.str(5))
