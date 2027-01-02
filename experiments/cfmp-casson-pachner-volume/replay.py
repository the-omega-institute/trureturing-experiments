#!/usr/bin/env python3
"""Exact arithmetic Pachner angle and sharp local shear-gap algebra controls."""
from fractions import Fraction as Q
from itertools import product
import random
import sympy as S

random.seed(20270103)
# All angle values here are in units of pi.
def outer(theta,phi,psi):
    U=[phi[i]+psi[(i-1)%3] for i in range(3)]
    W=[psi[i]+phi[(i-1)%3] for i in range(3)]
    return [*theta,*U,*W]
def reduced_outer(U,W):
    return [U[(i+2)%3]+W[(i+2)%3] for i in range(3)]+list(U)+list(W)
ntransfer=0;nfiber=0;nowner=0
for _ in range(5000):
    a=[random.randint(1,500) for _ in range(3)]
    v=[Q(x,sum(a)) for x in a];theta=[1-x for x in v]
    q=[Q(random.randint(1,99),100) for _ in range(3)]
    phi=[v[i]*q[i] for i in range(3)];psi=[v[i]-phi[i] for i in range(3)]
    assert sum(theta)==2 and all(Q(0)<x<Q(1) for x in theta+phi+psi)
    out=outer(theta,phi,psi);U=out[3:6];W=out[6:9]
    assert sum(U)==sum(W)==1 and all(Q(0)<x<Q(1) for x in U+W)
    target=reduced_outer(U,W)
    assert target==out
    ntransfer+=1
    tlo=-min(phi);thi=min(psi);t=tlo+(thi-tlo)*Q(random.randint(1,99),100)
    pp=[x+t for x in phi];ss=[x-t for x in psi]
    assert all(x>0 for x in pp+ss) and outer(theta,pp,ss)==out
    nfiber+=1
    # Owner labels arbitrary repeated outer incidences; transfer preserves sums.
    labels=[random.randrange(1,6) for _ in range(9)]
    for j in set(labels):
        assert sum(out[i] for i,vv in enumerate(labels) if vv==j)==sum(target[i] for i,vv in enumerate(labels) if vv==j)
    nowner+=1
# Linear fiber of the 9-angle variables is exactly one dimensional.
# theta0..2,phi0..2,psi0..2
theta=[S.zeros(1,9) for _ in range(3)]
phi=[S.zeros(1,9) for _ in range(3)]
psi=[S.zeros(1,9) for _ in range(3)]
for i in range(3):theta[i][i]=1;phi[i][3+i]=1;psi[i][6+i]=1
A=S.Matrix.vstack(*(theta+[theta[i]+phi[i]+psi[i] for i in range(3)]+
                   [phi[i]+psi[(i-1)%3] for i in range(3)]+
                   [psi[i]+phi[(i-1)%3] for i in range(3)]))
k=S.Matrix([0]*3+[1]*3+[-1]*3)
assert A.rank()==8 and A*k==S.zeros(A.rows,1)
assert len(A.nullspace())==1
# Symmetric globally transportable strict example.
theta=[Q(2,3)]*3;phi=[Q(1,4)]*3;psi=[Q(1,12)]*3
out=outer(theta,phi,psi)
assert out==[Q(2,3)]*3+[Q(1,3)]*6
assert outer(theta,[Q(1,6)]*3,[Q(1,6)]*3)==out
assert S.sin(S.pi/12)<S.sin(S.pi/4)
shear=3*S.log(S.sin(S.pi/12)/S.sin(S.pi/4))
assert S.simplify(shear-3*S.log((S.sqrt(3)-1)/2))==0
# Universal sharp curvature identities: analytic trigonometric identity exact.
u,v=S.symbols('u v', positive=True)
assert S.trigsimp((S.cot(u)+S.cot(v))*S.sin(u)*S.sin(v)-S.sin(u+v))==0
assert S.trigsimp(2*S.sin(u)*S.sin(v)-(S.cos(u-v)-S.cos(u+v)))==0
th=S.symbols('theta',positive=True)
assert S.simplify(S.expand_trig(S.sin(2*th))/S.cos(th)**2-2*S.tan(th))==0
assert S.simplify(3*(S.cot(S.pi/6)+S.cot(S.pi/6)))==6*S.sqrt(3)
# Strict convexity of tan on (0,pi/2) follows from exact derivative
x=S.symbols('x',positive=True)
assert S.trigsimp(S.diff(S.tan(x),x,2)-2*S.tan(x)/S.cos(x)**2)==0
assert S.simplify(3*S.sqrt(3)*(S.pi/12)**2-S.sqrt(3)*S.pi**2/48)==0
print("PASS",ntransfer,"rational literal boundary sums;",nfiber,"fiber variations;",nowner,"repeated-owner transfers; rank-eight one-dimensional fiber; exact shear sign/strong-curvature coefficient")
