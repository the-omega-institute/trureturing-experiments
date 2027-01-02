#!/usr/bin/env python3
"""Exact symbolic and literal replay for the universal five-scalar theorem.
The analytic and semialgebraic proof is in the accompanying document.
"""
import sympy as S
from itertools import product
from fractions import Fraction as Q

a,b,u,v,r,c,p,s,t,h=S.symbols('a b u v r c p s t h',real=True)
F=a*b+r
N=c*F+p*(a*a*b+b*u+2*a*r)+s*(a*b*b+a*v+2*b*r)+t*(a*a*b*b+4*a*b*r+r*r+b*b*u+a*a*v)
subs={p:h/b-t*b,s:h/a-t*a,c:-2*h*(r+a/b+b/a)-2*t*r}
def eq(x,y=0): assert S.factor(x-y)==0, (x,y,S.factor(x-y))
def norm(x): return S.factor(x.subs({u:1,v:1}).subs(subs))
eq(norm(S.diff(N,u)),h)
eq(norm(S.diff(N,v)),h)
eq(norm(S.diff(N,r)),-2*r*h)
eq(norm(N-h*(u*v-r*r)),-t*(a*b+r)**2+h*(1-r*r-a*a-b*b-2*a*b*r))
eq(norm(S.diff(N,a)),-(b*b-1)*(a*a*b*t+2*a*r*h+b*h)/(a*b))
eq(norm(S.diff(N,b)),-(a*a-1)*(a*b*b*t+a*h+2*b*r*h)/(a*b))
# Exceptional stationarity branch identities
z=S.symbols('z')
E=-z*(a*b+r)**2+1-r*r-a*a-b*b-2*a*b*r
for a0 in [-1,1]:
    eq(E.subs({a:a0,z:-1-2*a0*r/b}),2*a0*r*(a0*b+r)**2/b)
    for b0 in [-1,1]:
        eq(E.subs({a:a0,b:b0}),-(z+1)*(a0*b0+r)**2)
        eq(((-p/c).subs(subs)).subs({a:a0,b:b0,t:-h}),S.Rational(1,2*a0))
        eq(((-s/c).subs(subs)).subs({a:a0,b:b0,t:-h}),S.Rational(1,2*b0))
# zero-mean branches: eliminate the prescribed derivative equations
N0=N.subs({u:1,v:1,a:0,p:-b*t,c:-2*b*s-2*r*t})
eq(N0,-t*r*r)
eq(S.diff(N,b).subs({u:1,v:1,a:0,r:0,p:-b*t}),b*t)
# Marginal translation polynomial and bivariate translation leading coefficient
l,m,M2,M3=S.symbols('l m M2 M3',real=True)
eq((l*l+M2)**2-(-l)*(-l**3-3*l*M2+M3),-M2*l*l+M3*l+M2*M2)
x1,x2,x3,x1y,x2y,x3y,x1yy,x1yyy=S.symbols('x1 x2 x3 x1y x2y x3y x1yy x1yyy')
A=x2y-m*x2; B=x1yy-2*m*x1y+m*m*x1
C=x3y-m*x3; D=x1yyy-3*m*x1yy+3*m*m*x1y-m**3*x1
eq(S.Poly(S.expand(A*A*D-B*B*C),m).coeff_monomial(m**5),-x1*(x2*x2-x1*x3))
# Axis minimal mass formula and exact bad cross example
m1,m2,m3,m4=S.symbols('m1 m2 m3 m4')
tail=S.Matrix([[m2,m3],[m3,m4]])
ell=(S.Matrix([[m1,m2]])*tail.inv()*S.Matrix([m1,m2]))[0]
eq(ell*m2-m1*m1,(m2*m2-m1*m3)**2/(m2*m4-m3*m3))
moms=[sum(w*x**j for x,w in [(-1,Q(1,11)),(1,Q(1)),(2,Q(1))]) for j in range(5)]
assert moms[2]**2==moms[1]*moms[3] and moms[2]*moms[4]>moms[3]**2
# Exact line-axis Hankel witness and controlling pair dimension formulas
x,y,wa,wb=S.symbols('x y wa wb')
eq((wa*x+wb*y)*(wa*x**3+wb*y**3)-(wa*x*x+wb*y*y)**2,wa*wb*x*y*(x-y)**2)
# Literal Pauli evaluation, unscaled input pair comparison for the all-six rows
I=S.eye(2); Z=S.diag(1,-1); X=S.Matrix([[0,1],[1,0]])
literal=0
for a0,b0,x0,x1,y0,y1 in product([-1,0,2],repeat=6):
    u0=x0*x0+x1*x1; v0=y0*y0+y1*y1; r0=x0*y0+x1*y1
    d0=u0*v0-r0*r0
    if d0<=0: continue
    A0=a0*I+x0*Z+x1*X; B0=b0*I+y0*Z+y1*X
    G=(A0*B0+B0*A0)/2
    tr=lambda K: S.trace(K)/2
    assert tr(A0*A0*B0*B0)-tr(A0*B0*A0*B0)==2*d0
    f=a0*b0+r0
    gx=b0*u0+a0*r0; gy=a0*v0+b0*r0
    expect=[f,a0*f+gx,b0*f+gy,(a0*a0+u0)*f+2*a0*gx,
            f*f+b0*b0*u0+a0*a0*v0+2*a0*b0*r0,
            (b0*b0+v0)*f+2*b0*gy]
    assert [tr(G*K) for K in [I,A0,B0,A0*A0,G,B0*B0]]==expect
    literal+=1
# Symmetric fibre reconstruction all branches; literal rational covariance data.
def recover(a0,u0,r0):
    assert a0 and u0>abs(r0)
    d=u0-r0; T=u0+r0; w=Q(1,2*d*T)  # delta'=1
    F=w*(a0*a0+r0)
    if not F: return None
    A=w*a0*(a0*a0+r0+T)
    J=w*((a0*a0+r0)**2+2*a0*a0*T)
    C=J+F*d
    d2=(C-J)/F; k=2*d2*F
    assert d2==d
    if k==-1:
        assert A==0 and C==-T/d
        T2=(d-2*d*J)/2
    else:
        a2=2*d*A/(k+1); assert a2==a0
        if k==Q(1,2): T2=(2*d*J-2*a2*a2)/(k*k)
        else: T2=(a2*a2-d/2)/(k-Q(1,2))
    assert T2==T and (k-Q(1,2))*T+d/2==a0*a0
    return k
n=0; branches=set()
for a0,u0,r0 in product([Q(-2),Q(-1,2),Q(1,2),Q(1),Q(2)],[Q(1),Q(2),Q(3)],[Q(-5,8),Q(-1,2),Q(0),Q(1,2)]):
    k=recover(a0,u0,r0)
    if k is not None: n+=1; branches.add('minus1' if k==-1 else 'half' if k==Q(1,2) else 'general')
assert branches=={'minus1','half','general'}, branches
# Case II fixed-fibre formulas including signed means and covariance.
n2=0
for a0,b0,v0 in product([Q(-2),Q(-1,2),Q(1)],repeat=3):
    if not a0*b0 or v0<=0: continue
    u0=a0*a0; w=Q(1,2*u0*v0); F=w*a0*b0
    A=2*a0*F; B=w*a0*(b0*b0+v0)
    aa=A/(2*F); bb=B/F-Q(1,2)/(aa*F)
    assert aa==a0 and bb==b0 and v0==bb/(2*aa*F)
    n2+=1
for a0,b0,r0 in product([Q(-2),Q(-1,2),Q(1)],[Q(-2),Q(-1,2),Q(1)],[Q(-1,2),Q(0),Q(1,2)]):
    d=a0*a0*b0*b0-r0*r0
    if d<=0: continue
    w=1/(2*d); F=w*(a0*b0+r0)
    assert r0==a0*b0-1/(2*F)
    n2+=1
print('PASS symbolic stationarity/elimination/translation/cross minimum; literal noncommuting pair panels',literal,'symmetric fixed fibres',n,sorted(branches),'case II fibres',n2)
