"""Exact desingularisation of the multipliers in the chart variables (sympy).  README section 3.4.
For each chart (a substitution of x1..z3 by chart variables and a monomial factor 'fac'):
  m_k = num_k/den_k (multipliers A, B1, B2, B3, C); after the substitution, and after clearing powers of v when
  the chart uses x1 = 1/v, we get polynomials Nh, Dh with m_k = Nh/Dh, and the exact polynomial division
  Nh - Dh = fac * G_k (zero remainder is asserted).  Hence m_k - 1 = fac * G_k / D_k exactly.
Charts (arms 2 and 3 equal in all four):
  S1  : x1 = 1/v, x2 = x3 = x, z2 = z3 = z.                                 fac = v
  S2  : x1 = 1+u1, z1 = 1-a1*u1, x2 = x3 = x, z2 = z3 = z.                  fac = u1
  S1q : x1 = 1/v, x2 = x3 = 1+u, z2 = z3 = 1-a*u.                           fac = v*u^2
  S2q : x1 = 1+u1, z1 = 1-a1*u1, x2 = x3 = 1+u, z2 = z3 = 1-a*u.           fac = u1*u^2
Output: desing_<chart>.pkl with {'vars','G','D','S'}; S are the 12 class sums in chart variables (multiplied by
v when the chart uses v; the fit is scale free).  Usage: python3 desing.py CHART"""
import sys, pickle, sympy as sp
g=pickle.load(open('gmodel.pkl','rb')); CL=g['CL']; S=dict(zip(CL,g['s']))
xs=sp.symbols('x1:4'); zs=sp.symbols('z1:4')
v,u1,a1,x,z,z1,z2,x2,u3,a3,u,a=sp.symbols('v u1 a1 x z z1 z2 x2 u3 a3 u a')
CH={'S1':([v,x,z1,z],{xs[0]:1/v,xs[1]:x,xs[2]:x,zs[0]:z1,zs[1]:z,zs[2]:z},v,v),
    'S2':([u1,a1,x,z],{xs[0]:1+u1,zs[0]:1-a1*u1,xs[1]:x,xs[2]:x,zs[1]:z,zs[2]:z},u1,None),
    'S1q':([v,u,z1,a],{xs[0]:1/v,xs[1]:1+u,xs[2]:1+u,zs[0]:z1,zs[1]:1-a*u,zs[2]:1-a*u},v*u**2,v),
    'S2q':([u1,a1,u,a],{xs[0]:1+u1,zs[0]:1-a1*u1,xs[1]:1+u,xs[2]:1+u,zs[1]:1-a*u,zs[2]:1-a*u},u1*u**2,None)}
ch=sys.argv[1]; V,sub,fac,vv=CH[ch]
sdd=[S[(0,1,1)],S[(1,0,1)],S[(1,1,0)]]; cdd=[S[(2,1,1)],S[(1,2,1)],S[(1,1,2)]]; spcc=[S[(0,2,2)],S[(2,0,2)],S[(2,2,0)]]
D=S[(1,1,1)]
rat={'A':(S[(0,0,0)]*D**2, sdd[0]*sdd[1]*sdd[2]), 'C':(S[(2,2,2)]*D**2, cdd[0]*cdd[1]*cdd[2])}
for p in range(3):
    q=[0,1,2]; q.remove(p); rat['B%d'%(p+1)]=(spcc[p]*D**2, sdd[p]*cdd[q[0]]*cdd[q[1]])
out={'vars':V,'G':{},'D':{},'S':[]}
for k in ['A','B1','B2','B3','C']:
    nm,dn=rat[k]
    nm=sp.expand(nm.subs(sub)); dn=sp.expand(dn.subs(sub))
    if vv is not None:
        dg=max(sp.degree(nm.subs(v,1/sp.Symbol('t')),sp.Symbol('t')),sp.degree(dn.subs(v,1/sp.Symbol('t')),sp.Symbol('t')))
        nm=sp.expand(nm*v**dg); dn=sp.expand(dn*v**dg)
    assert sp.Poly(nm,*V) is not None and sp.Poly(dn,*V) is not None
    Q,r=sp.div(sp.Poly(nm-dn,*V),sp.Poly(fac,*V)); assert r.is_zero, (k,'not divisible')
    out['G'][k]=Q.as_expr(); out['D'][k]=dn
    print(k,'ok  deg G',sp.Poly(Q,*V).total_degree(),' nterms',len(Q.terms()))
for r in CL:
    e=sp.expand(S[r].subs(sub)*(v if vv is not None else 1))
    out['S'].append(e)
pickle.dump(out,open('desing_%s.pkl'%ch,'wb'))
