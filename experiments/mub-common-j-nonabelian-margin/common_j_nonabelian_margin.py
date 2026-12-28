#!/usr/bin/env python3
"""Exact rational margin controls for the common-J nonabelian triple obstruction."""
from fractions import Fraction as F
from itertools import product,permutations
from random import Random
E=F(1,10**13); eta=F(1,10); tau=F(1,100)
assert (E+eta)/F(99,100)<F(1,8)
assert (E+F(1,64))/F(63,64)<F(1,50)
assert 4*F(2,50)<F(3,4)
assert (1-tau*tau)/2>F(49,100)
assert 2*(E+tau)/F(49,100)<F(1,16)
assert F(127,128)>E
theta=tau*eta**2
delta=6*E/eta**3
assert theta-12*E>theta/2
e=4*delta/theta
assert 3*e<F(1,8)
assert 1/eta+delta<11
xi=E/eta+delta+8*e
assert xi<F(1,4000)
assert 2*64*xi<F(1,2)-E
b=F(1,10**30); e0=18*b; h=F(1,10**15)
assert 9*e0<F(1,8) and 3*b<(2*h)**2
assert 507*b+2*h<3*h
assert 12*h<E
T=F(1,10**16)
assert 25*T*T<b
print("all rigorous rational threshold margins PASS")
# Exact Q(sqrt3) arithmetic, physical phase formulas.
Z=(F(0),F(0)); ONE=(F(1),F(0));R=(F(0),F(1))
def v(n):return F(n),F(0)
def a(x,y):return x[0]+y[0],x[1]+y[1]
def n(x):return -x[0],-x[1]
def m(x,y):return x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def sc(x,k):return m(x,v(k))
def sm(xs):
    z=Z
    for x in xs:z=a(z,x)
    return z
def cm(x,y):return a(m(x[0],y[0]),n(m(x[1],y[1]))),a(m(x[0],y[1]),m(x[1],y[0]))
def ca(x,y):return a(x[0],y[0]),a(x[1],y[1])
def cn(x):return n(x[0]),n(x[1])
def cc(x):return x[0],n(x[1])
def csc(x,k):return m(x[0],k),m(x[1],k)
def cns(x):return a(m(x[0],x[0]),m(x[1],x[1]))
W=[(ONE,Z),(v(F(-1,2)),sc(R,F(1,2))),(v(F(-1,2)),sc(R,F(-1,2)))]
I=(Z,ONE)
def rot(x,k):
    y=cm((x[1],x[2]),W[k%3])
    return x[0],y[0],y[1]
def dot(x,y):return sm(m(a,b) for a,b in zip(x,y))
def qm(q,r):
    x,y=q;u,w=r
    return ca(cm(x,u),cn(cm(y,cc(w)))),ca(cm(x,w),cm(y,cc(u)))
def qc(q):return cc(q[0]),cn(q[1])
def qnorm(q):return a(cns(q[0]),cns(q[1]))
def qsub(q,r):return ca(q[0],cn(r[0])),ca(q[1],cn(r[1]))
def ce(z):return z,(Z,Z)
rng=Random(2929)
def phase():
    t=F(rng.randint(-11,11),rng.randint(1,9))
    return v((1-t*t)/(1+t*t)),v(2*t/(1+t*t))
# Sum of three squared imaginary parts is 3/2: at least two >= 1/4.
for _ in range(512):
    p=phase()
    vals=[m(cm(p,w)[1],cm(p,w)[1]) for w in W]
    assert sm(vals)==v(F(3,2))
print("512 exact cubic sine-square panels")
# Canonical mixed normals, physical A/B and A/C gates, and B/C closure.
for t in (F(1,10000),F(1,10),F(1),F(3),F(11)):
    aa=[(v(t),*W[i*i%3]) for i in range(3)]
    bb=[(ONE,*csc(W[(2-p*p)%3],v(2*t))) for p in range(3)]
    cc0=[(ONE,*csc(W[(1+p*p)%3],v(2*t))) for p in range(3)]
    for i,j in product(range(3),repeat=2):
        assert dot(aa[i],rot(bb[j],2*i*j))==Z
        assert dot(aa[i],rot(cc0[j],2*(i*i+i*j)))==Z
        # Normalized B-C quaternion g=I*omega^(-(j-i)^2), hence rotation -omega^((j-i)^2).
        zz=cn(W[(j-i)**2%3])
        yz=cm((cc0[j][1],cc0[j][2]),zz)
        assert dot(bb[i],(cc0[j][0],*yz))==v(1+2*t*t)
        assert F(1+2*t*t,1+4*t*t)>=F(1,2)
print("135 exact canonical mixed orientation checks and closure lower bound")
# Intrinsic normalized quaternion link commutator and conjugation identities.
def quat():
    x,y,z=(F(rng.randint(-6,6),rng.randint(1,7)) for _ in range(3))
    s=x*x+y*y+z*z
    return ((v((1-s)/(1+s)),v(2*x/(1+s))),(v(2*y/(1+s)),v(2*z/(1+s))))
for _ in range(512):
    q=quat()
    assert qnorm(q)==ONE
    om=ce(W[1])
    com=qsub(qm(q,om),qm(om,q))
    assert qnorm(com)==sc(cns(q[1]),3)
    h=qm(qm(q,om),qc(q))
    assert cns(h[1])==sc(m(cns(q[0]),cns(q[1])),3)
print("512 exact quaternion commutator and conjugation norm controls")

# Stronger exact SOS spectral margin, replacing conservative endpoint constants.
eps=F(1,10**6); D=625*eps; P=315000*eps
assert F(31)*eps<F(1,3)
assert F(9,20)**2<F(2,9)
assert F(31)/F(9,20)<70 and 3<F(7,4)**2
assert 252/F(9,20)<625
assert 9*9*D<F(1,8)
assert 2*D+183*eps+4*P<F(3,2)
b0=F(1,10**14)
assert 3*b0<F(18,10**8)**2 and F(18,10**8)+507*b0< F(2,10**7)
assert F(8,10**7)<eps and 25*F(1,10**8)**2<b0
# Exact complex Q(sqrt3) matrices; normalized Fourier.
sqrt3c=(R,Z); invsqrt3=sc(R,F(1,3))
def csum(xs):
    z=(Z,Z)
    for x in xs:z=ca(z,x)
    return z
def cvecmat(M,x):return [csum(cm(a,b) for a,b in zip(row,x)) for row in M]
def inner(x,y):return csum(cm(cc(a),b) for a,b in zip(x,y))
FC=[[csc(W[(i*j)%3],invsqrt3) for j in range(3)] for i in range(3)]
TB=[[cc(z) for z in row] for row in FC]
TC=[[cm(W[-i*i%3],TB[i][j]) for j in range(3)] for i in range(3)]
zero=(Z,Z); one=(ONE,Z)
M=[[zero,sqrt3c,sqrt3c],[sqrt3c,zero,csc(I,n(R))],[sqrt3c,csc(I,R),zero]]
beta=(sc(R,F(-1,2)),v(F(-1,2)))
gamma=cc(beta)
V=[one,beta,gamma]
Vplus=[one,(sc(R,F(1,2)),v(F(-1,2))),(sc(R,F(1,2)),v(F(1,2)))]
V0=[one,I,cn(I)]
for v0,ev in ((V,-3),(Vplus,3),(V0,0)):
    assert cvecmat(M,v0)==[csc(z,v(ev)) for z in v0]
    assert inner(v0,v0)==(v(3),Z)
assert all(inner(a0,b0)==zero for a0,b0 in [(V,Vplus),(V,V0),(Vplus,V0)])
def cnorm2(x):return sm(cns(z) for z in x)
def dag(M):return [[cc(M[i][j]) for i in range(3)] for j in range(3)]
def mm(A,B):return [[csum(cm(A[i][k],B[k][j]) for k in range(3)) for j in range(3)] for i in range(3)]
# Exact shared flux phase relative matrices for both harmonics.
BC1=mm(dag(TB),TC); BC2=mm(dag([[cc(z) for z in row] for row in TB]),[[cc(z) for z in row] for row in TC])
for p,j in product(range(3),repeat=2):
    assert cm(cn(I),csc(BC1[p][j],R))==cn(W[(j-p)**2%3])
    assert cm(cn(I),csc(BC2[p][j],R))==W[-(j-p)**2%3]
# Exact chirp square transform incompatibility.
for e0,b0 in product((-1,1),range(3)):
    q=[W[(e0*i*i+b0*i)%3] for i in range(3)]
    fq=cvecmat(FC,q)
    out=cvecmat(FC,[cm(x,x) for x in fq])
    assert out==[cm(csc(I,v(-e0)),cm(x,x)) for x in q]
    assert cns(ca(cm(csc(I,v(-e0)),beta),cn(one)))[0] in (1,3)
print("stronger exact SOS spectral and chirp incompatibility constants PASS")
# Exact orientation energy SOS controls, arbitrary rational unit Bloch vectors.
def vec():
    q,r=(F(rng.randint(-9,9),rng.randint(1,10)) for _ in range(2))
    d=1+q*q+r*r
    return v((1-q*q-r*r)/d),v(2*q/d),v(2*r/d)
def harm_energy(X):
    T=Z
    for i,j in product(range(3),repeat=2):
        T=a(T,cm(M[i][j],inner(X[i],X[j]))[0])
    return a(T,sc(sm(cnorm2(u) for u in X),3))
def gate(x,y,p):
    z=cm((y[1],y[2]),p)
    return dot(x,(y[0],*z))
for _ in range(256):
    FF=[[vec() for _ in range(3)] for f in range(3)]
    E0=Z
    for i,j in product(range(3),repeat=2):
        for f,g,ph in ((0,1,W[2*i*j%3]),(0,2,W[2*(i*i+i*j)%3]),(1,2,cn(W[(j-i)**2%3]))):
            v0=gate(FF[f][i],FF[g][j],ph); E0=a(E0,m(v0,v0))
    Ts=[sm(m(t,t) for t,z,w in f) for f in FF]; Tsum=sm(Ts)
    var=sm(m(a(m(t,t),n(sc(Ts[f],F(1,3)))),a(m(t,t),n(sc(Ts[f],F(1,3))))) for f in range(3) for t,z,w in FF[f])
    xx=[[csc((z,w),t) for t,z,w in f] for f in FF]
    yy=[[cm((z,w),(z,w)) for t,z,w in f] for f in FF]
    X=[xx[0],cvecmat(TB,xx[1]),cvecmat(TC,xx[2])]
    Y=[yy[0],cvecmat([[cc(z) for z in row] for row in TB],yy[1]),cvecmat([[cc(z) for z in row] for row in TC],yy[2])]
    d=a(Tsum,v(-3))
    rhs=sm([sc(m(d,d),F(3,4)),sc(var,F(9,4)),harm_energy(X),sc(harm_energy(Y),F(1,4))])
    assert E0==rhs,(E0,rhs)
print("256 exact rational physical energy SOS controls")

# Final simpler circle incompatibility: convolution, no approximate chirp
# projection in the robust physical energy argument.
EPS=F(1,4000); DEL=625*EPS
assert 31*EPS<F(1,3)
assert 3*DEL+183*EPS<F(3,5)
assert F(13,5)**2<7
assert cns(ca(cc(beta),cn((invsqrt3,Z))))==v(F(7,3))
for _ in range(512):
    p=[phase() for _ in range(3)]
    fp=cvecmat(FC,p); lhs=cvecmat(FC,[cm(z,z) for z in fp])
    rhs=[csc(ca(cm(p[k],p[k]),csc(cm(p[(k+1)%3],p[(k+2)%3]),v(2))),invsqrt3) for k in range(3)]
    assert lhs==rhs
    for k in range(3):
        ratio=cm(lhs[k],cc(cm(p[k],p[k])))
        assert cns(ca(ratio,cn((invsqrt3,Z))))==v(F(4,3))
print("512 exact arbitrary-unit-phase Fourier convolution/circle controls")
bbound=F(1,10**9)
assert 9*18*bbound<F(1,8) and 3*bbound<F(55,10**6)**2
assert F(55,10**6)+507*bbound<F(6,10**5)
assert F(24,10**5)<EPS
Tbound=F(5,10**6)
assert 25*Tbound*Tbound<bbound
print("final circle-gap, endpoint and commutator rational margins PASS")
