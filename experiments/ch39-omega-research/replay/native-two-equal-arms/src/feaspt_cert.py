"""Rigorous feasibility of one rational arm configuration (README section 4.7, Proposition F).
Class sums s_r are exact rationals (gmodel.pkl); kfit.krawczyk encloses the unique fit theta for the point
weights c_r = n_r s_r (Krawczyk with a point parameter; uniqueness by strict convexity, README Lemma 1); then the
nine radial-cone inequalities X_p >= 1, Z_p <= 1, X_p + Z_p >= 2 are checked on the enclosure (arb), and
q - q_tri is enclosed (q_tri from the constant arms).
Usage: python3 feaspt_cert.py x1 x2 x3 z1 z2 z3   (fractions a/b)"""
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
    out=[]
    for e in S:
        r=sp.Rational(e.subs(sub)); out.append(fmpq(int(r.p),int(r.q)))
    return out
x1,x2,x3,z1,z2,z3=vals
for x,z in [(x1,z1),(x2,z2),(x3,z3)]: assert x>=1 and 1>=z>=0 and x+z>=2, 'arm not in the arm cone'
def fitq(v):
    s=classsums(v); c=[arb(NN[r]*s[r]) for r in range(12)]
    th=kfit.krawczyk(c); assert th is not None, 'Krawczyk failed'
    return th, kfit.qenc(c,th)
th,q=fitq(vals)
X=[th[p].exp() for p in range(3)]; Z=[th[3+p].exp() for p in range(3)]
ok=all(X[p]>=1 for p in range(3)) and all(Z[p]<=1 for p in range(3)) and all(X[p]+Z[p]>=2 for p in range(3))
print('arms x=',[str(a) for a in (x1,x2,x3)],' z=',[str(a) for a in (z1,z2,z3)])
print('X =',[a.str(10) for a in X]); print('Z =',[a.str(10) for a in Z])
print('X+Z-2 =',[(X[p]+Z[p]-2).str(6) for p in range(3)])
th0,q0=fitq([fmpq(1)]*6)
print('feasible (all 9 cone inequalities certified):',ok)
print('q - q_tri =',(q-q0).str(10))
print('q > q_tri certified:',(q-q0)>0)
