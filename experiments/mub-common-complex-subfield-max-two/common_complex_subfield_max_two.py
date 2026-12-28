#!/usr/bin/env python3
"""Exact finite endpoint controls for the common complex-subfield no-go."""
from itertools import product,combinations
# Z[omega], omega^2=-1-omega, exact.
O=(0,0); ONE=(1,0); W=[ONE,(0,1),(-1,-1)]
def a(x,y):return x[0]+y[0],x[1]+y[1]
def m(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1]
def c(x):return x[0]-x[1],-x[1]
def sm(xs):
    s=O
    for x in xs:s=a(s,x)
    return s
def w(n):return W[n%3]
def ns(x):return m(x,c(x))
# Unit 3-cycle autocorrelation zero forces three terms a permutation of roots.
qs=[]
for a0,b0 in product(range(3),repeat=2):
    q=(0,a0,b0)
    corr=sm(w(q[i]-q[(i+1)%3]) for i in range(3))
    if corr==O:
        assert sorted((q[i]-q[(i+1)%3])%3 for i in range(3))==[0,1,2]
        qs.append(q)
chirps={tuple((k*i*i+b*i)%3 for i in range(3)) for k in (1,2) for b in range(3)}
assert len(qs)==6 and set(qs)==chirps
orbits={k:{tuple((k*i*i+b*i)%3 for i in range(3)) for b in range(3)} for k in (1,2)}
assert len(orbits[1])==len(orbits[2])==3 and not orbits[1]&orbits[2]
for u,z in product(qs,repeat=2):
    diff=tuple((z[i]-u[i])%3 for i in range(3))
    mu=all(ns(sm(w(diff[i]+k*i) for i in range(3)))==(3,0) for k in range(3))
    assert mu==any(u in orbits[k] and z in orbits[3-k] for k in (1,2))
print("six chirps in two modulation classes; 36 exact relative MU checks")
# Conjugation by q_i*=omega^(-s i^2) rotates transverse by omega^(-2s i²).
# L coefficients = conj(rot_{i+1}) rot_{i+2}; rows s=0,+1,-1.
M=[]
for s in (0,1,-1):
    e=[(-2*s*i*i)%3 for i in range(3)]
    row=[w(e[(i+2)%3]-e[(i+1)%3]) for i in range(3)]
    M.append(row)
for i,j in product(range(3),repeat=2):
    assert sm(m(c(M[s][i]),M[s][j]) for s in range(3))==((3,0) if i==j else O)
print("exact orientation coefficient matrix is scaled unitary DFT")
# A=axial (z=0,t nonzero), T=transverse (z nonzero,t=0), M=mixed.
allowed=[]
for status in product("ATM",repeat=3):
    terms=[status[i]!="T" and status[(i+1)%3]!="A" and status[(i+2)%3]!="A" for i in range(3)]
    if not any(terms):
        assert status==("T",)*3 or status.count("A")>=2
        allowed.append(status)
print("27 orientation support patterns; allowed",len(allowed),allowed)
# Cross ratio of any proper 2x2 Fourier minor is primitive cubic.
q=0
for i,k in combinations(range(3),2):
    for j,l in combinations(range(3),2):
        e=((i-k)*(j-l))%3
        assert e in (1,2) and w(2*e)[1]!=0
        q+=1
print("all",q,"primitive cubic cross-ratio square obstructions")

# Stronger three-frame obstruction: all mixed A orientations after sign/scale.
# Null T = kappa*(1,omega^2,omega), kappa^3=1, transverse z_i follows chirp.
for k in range(3):
    z=[(i*i+k*i)%3 for i in range(3)]
    T=[w(z[(i+2)%3]-z[(i+1)%3]) for i in range(3)]
    assert T==[w(k),w(k+2),w(k+1)]
    assert all(sm(m(M[s][i],T[i]) for i in range(3))==O for s in (0,1))
print("three mixed transverse chirps exactly in harmonic nullspace")
# k=0 wlog; k shifts both B,C column labels by k.
def missing(s,j):
    exps={(s*i*i+i*j)%3 for i in range(3)}
    assert len(exps)==2
    return next(iter(set(range(3))-exps))
B=[missing(1,j) for j in range(3)]
C=[missing(2,j) for j in range(3)]
assert B==[(2-j*j)%3 for j in range(3)] and C==[(1+j*j)%3 for j in range(3)]
def twice_real(z):return 2*z[0]-z[1]
for s,L in ((1,B),(2,C)):
    for i,j in product(range(3),repeat=2):
        # x_j=(1,2t omega^(missing)); its A-edge dot = t*(1+2Re(...)).
        assert 1+twice_real(w(s*i*i+i*j-L[j]))==0
print("all 18 actual A-edge mixed normal gates exactly zero")
for p,s in product(range(3),repeat=2):
    # unnormalized relative overlap G= sum omega^(i²+i(s-p)); G² = -3 omega^((s-p)²)
    G=sm(w(i*i+i*(s-p)) for i in range(3))
    assert ns(G)==(3,0)
    assert m(G,G)==tuple(-3*x for x in w((s-p)**2))
    e=(-B[p]+(s-p)**2+C[s])%3
    assert e==(-1+2*(p+s)**2)%3 and twice_real(w(e))==-1
    # 3 times actual homogeneous physical dot = 1 - 4t² Re(omega^e)=1+2t²
    assert -2*twice_real(w(e))==2
print("all 9 B-C physical gate polynomials exactly 1+2t^2, strictly positive")

# Intrinsic Sp(1) link holonomy controls on complete tripartite graph.
from fractions import Fraction as F
from random import Random
def qm(a,b):
    x,y,z,w=a; u,v,h,k=b
    return (x*u-y*v-z*h-w*k,x*v+y*u+z*k-w*h,
            x*h-y*k+z*u+w*v,x*k+y*h-z*v+w*u)
def qstar(a):return a[0],-a[1],-a[2],-a[3]
Q1=(F(1),F(0),F(0),F(0));QI=(F(0),F(1),F(0),F(0));QJ=(F(0),F(0),F(1),F(0))
def qnorm(a):return qm(a,qstar(a))
edges=[(i,j) for i,j in combinations(range(9),2) if i//3!=j//3]
tree=[(0,j) for j in range(3,9)]+[(3,1),(3,2)]
tree_edges={tuple(sorted(e)) for e in tree}
assert len(edges)==27 and len(tree)==8
def link(E,i,j):return E[i,j] if i<j else qstar(E[j,i])
def hol(E):
    g={0:Q1}
    for i,j in tree:g[j]=qm(qstar(link(E,i,j)),g[i])
    gauge={e:qm(qm(qstar(g[e[0]]),E[e]),g[e[1]]) for e in edges}
    assert all(gauge[e]==Q1 for e in tree_edges)
    return [gauge[e] for e in edges if e not in tree_edges]
def commute(H):return all(qm(x,y)==qm(y,x) for x,y in combinations(H,2))
rng=Random(2929)
def randq():
    x,y,z=(F(rng.randrange(-4,5)) for _ in range(3));n=x*x+y*y+z*z
    q=((1-n)/(1+n),2*x/(1+n),2*y/(1+n),2*z/(1+n));assert qnorm(q)==Q1
    return q
def randc():
    x=F(rng.randrange(-4,5));n=x*x
    return ((1-n)/(1+n),2*x/(1+n),F(0),F(0))
ng=0
for _ in range(32):
    for nonab in (False,True):
        E={e:Q1 if e in tree_edges else randc() for e in edges}
        non=[e for e in edges if e not in tree_edges]
        if nonab:E[non[0]]=QI;E[non[1]]=QJ
        H=hol(E);assert len(H)==19 and commute(H)==(not nonab)
        g=[randq() for _ in range(9)]
        Ep={e:qm(qm(qstar(g[e[0]]),E[e]),g[e[1]]) for e in edges}
        Hp=hol(Ep)
        assert Hp==[qm(qm(qstar(g[0]),h),g[0]) for h in H]
        assert commute(Hp)==(not nonab)
        ng+=1
print("64 exact synthetic link connections, all19 fundamental holonomies gauge covariant")
