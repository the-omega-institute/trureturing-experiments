"""Certify an explicit fifteen-qubit eight-core measurement using complex balls."""
from math import comb
from functools import cache
from fractions import Fraction
from flint import arb, acb, acb_mat, ctx
import sympy as sp
from sympy.physics.wigner import clebsch_gordan

ctx.prec = 192
R = sp.Rational
one = arb(1)
g = Fraction(280,369)
def root(x):
    return arb(x).sqrt()
def adj(M):
    return M.conjugate().transpose()
def eye(n):
    return acb_mat([[int(i==j) for j in range(n)] for i in range(n)])
@cache
def coefficient(j1,j2,j,m1,m2,m):
    value=clebsch_gordan(R(j1,2),R(j2,2),R(j,2),R(m1,2),R(m2,2),R(m,2))
    sq=sp.simplify(value**2)
    assert sq.is_Rational
    return int(sp.sign(value))*((arb(int(sq.p))/int(sq.q)).sqrt())
phase3=acb(-one/2,root(3)/2)
phase6=acb(one/2,root(3)/2)
v=[(1,0)]
for k in [0,1]:
    cs=root(2)/root(3) if k==0 else one/root(3)
    sn=one/root(3) if k==0 else root(2)/root(3)
    for i in range(3):
        v.append((cs,sn*phase6**k*phase3**i))
v.append((0,1))
def septic(exclude):
    coeff=[acb(1)]
    for i,(x,y) in enumerate(v):
        if i==exclude:continue
        new=[acb(0)]*(len(coeff)+1)
        for k,z in enumerate(coeff):
            new[k]+=x*z
            new[k+1]+=y*z
        coeff=new
    unitnorm=(arb(41)/2835).sqrt()
    return [z/(root(comb(7,k))*unitnorm) for k,z in enumerate(coeff)]
f=[septic(i) for i in range(8)]
targets=[(0,j) for j in range(8)]+[(j,0) for j in range(1,8)]
@cache
def projected(a,b,ell,m):
    return sum(f[a][k]*f[b][t]*coefficient(7,7,2*ell,7-2*k,7-2*t,2*m)
               for k in range(8) for t in range(8) if 7-k-t==m)
def columns(J,ell):
    mat=acb_mat(J+1,len(targets))
    for col,(a,b) in enumerate(targets):
        for T in range(J+1):
            for c in (0,1):
                h=v[max(a,b)][c]
                twice_m=J-2*T-(1-2*c)
                if abs(twice_m)>2*ell:continue
                assert twice_m%2==0
                mat[T,col]+=h*projected(a,b,ell,twice_m//2)*coefficient(1,2*ell,J,1-2*c,twice_m,J-2*T)*root(J+1)/root(2)*(root(2) if a==b else one)
    return mat
H=acb_mat(15,15)
for J,tau in zip(range(1,16,2),[24,41,91,131,166,201,223,123]):
    zs=[columns(J,ell) for ell in range(8) if abs(J-2*ell)==1]
    if J==15:
        H+=adj(zs[0])*zs[0]*(arb(1000)/tau)
        continue
    S=eye(J+1)*(one/10000)
    for Y in zs:S+=Y*adj(Y)
    G=S.inv()*(S.trace().real*1000/tau)
    for Y in zs:H+=adj(Y)*G*Y
# Sylvester's criterion. These are successive real Schur-complement pivots.
A=eye(15)*253-H
pivots=[]
for j in range(15):
    pivot=A[j,j].real
    assert pivot > arb(149)/100
    pivots.append(float(pivot.lower()))
    for p in range(j+1,15):
        for q in range(j+1,15):A[p,q]-=A[p,j]*A[j,q]/pivot
print('minimum certified pivot lower endpoint',min(pivots))
rate=g*g/(4*253)
print('all-cell lower bound',rate,float(rate))
