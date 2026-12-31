#!/usr/bin/env python3
"""Exact component covariance and quaternionic block localizer controls."""
import sympy as s
from itertools import product
Q=s.Rational
def qmul(x,y):
    a,b,c,d=x;e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def conj(q):return (q[0],-q[1],-q[2],-q[3])
def norm2(q):return sum(z*z for z in q)
def zero(q):return all(s.simplify(a)==0 for a in q)
def eq(x,y):return zero(tuple(a-b for a,b in zip(x,y)))
def qadd(x,y):return tuple(a+b for a,b in zip(x,y))
def qsum(qs):
    q=(0,0,0,0)
    for x in qs:q=qadd(q,x)
    return q
def scalar(a):return (a,0,0,0)
def e(t):return tuple(int(a==t) for a in range(4))
def mat(d,typ):
    if typ==0:return [[scalar(int(a==b)) for b in range(d)] for a in range(d)]
    return [[(s.cos(2*s.pi*a*b/d)/s.sqrt(d),s.sin(2*s.pi*a*b/d)/s.sqrt(d),0,0) for b in range(d)] for a in range(d)]
cnt=0;covcnt=0
for beta,d in [(1,2),(2,2),(2,3),(2,4),(2,6),(4,2),(4,3),(4,4),(4,6)]:
    for typ in (0,1):
        U=mat(d,typ)
        for a,b in product(range(d),repeat=2):
            z=qsum(qmul(conj(U[k][a]),U[k][b]) for k in range(d))
            assert eq(z,scalar(int(a==b)));cnt+=1
        samples=[]
        for j,t in product(range(d),range(beta)):
            vec=[qmul(U[a][j],e(t)) for a in range(d)]
            assert all(all(s.simplify(x)==0 for x in w[beta:]) for w in vec)
            samples.append(s.Matrix([x for w in vec for x in w[:beta]]))
        N=beta*d
        C=sum((v*v.T for v in samples),s.zeros(N))/N
        assert all(s.simplify(x)==0 for x in C-s.eye(N)/N);covcnt+=N*N

# Literal noncommutative quaternion block identity; arbitrary symbolic r.
a,b,u,v,c=s.symbols('a b u v c',real=True)
r=(a,b,u,v); rc=conj(r); p=c*c-norm2(r); g=(scalar(c),tuple(-x for x in rc))
Mg=(qadd(qmul(scalar(c),g[0]),qmul(r,g[1])),
    qadd(qmul(rc,g[0]),qmul(scalar(c),g[1])))
assert eq(Mg[0],scalar(p)) and eq(Mg[1],scalar(0))
assert eq(qsum(qmul(conj(x),y) for x,y in zip(g,Mg)),scalar(c*p))
# Real representation of left multiplication, symmetric adjoint.
L=lambda q:s.Matrix.hstack(*[s.Matrix(qmul(q,e(t))) for t in range(4)])
assert L(rc)==L(r).T
assert (L(rc)*L(r)).applyfunc(s.expand)==norm2(r)*s.eye(4)
print(f'PASS exact F orthogonality identities={cnt}, real-coordinate covariance entries={covcnt}; quaternion left representation and localizer identities exact')
