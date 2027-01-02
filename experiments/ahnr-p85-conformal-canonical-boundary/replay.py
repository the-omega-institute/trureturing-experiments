"""Exact finite checks for the conformal-boundary and topological-alignment argument.

These checks complement, not replace, the analytic subharmonic, crosscut,
properness and invariant-law proofs. No numerical approximations are used.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
# Vertex cone chart q_M=2^(-6/M). A rational larger radius works uniformly.
cone=0
for M in range(1,201):
    q=1-Q(1,2*M)
    assert 0<q<1 and q**M>=Q(1,64)
    assert 2/(1-q)+16==4*M+16
    cone+=1
# The four disks of radius 1/8 lie in the two-triangle rhombus:
# squared perpendicular distance to a nonshared side is at least 75/1024.
centers=[Q(j,16) for j in [5,7,9,11]]
intervals=[(c-Q(1,16),c+Q(1,16)) for c in centers]
assert intervals[0][0]==Q(1,4) and intervals[-1][1]==Q(3,4)
assert all(b==c for (_,b),(c,_) in zip(intervals,intervals[1:]))
for c in centers:
    assert min(c,1-c)**2*Q(3,4)>Q(1,64)
# Exact complex rational subharmonic-derivative panels: area/pi=sum k|a_k|^2.
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scal(c,x):return c*x[0],c*x[1]
def sq(x):return x[0]**2+x[1]**2
derivative=0
for n in range(1,9):
    for s in [-2,-1,0,1,2]:
        a=[(Q((-1 if (k+s)%2 else 1),2+k+s*s),Q(s,k+3)) for k in range(1,n+1)]
        area=sum(k*sq(v) for k,v in enumerate(a,1))
        for den in [3,4,5,8]:
            q=1-Q(1,den)
            for i in range(-den+1,den):
                for j in range(-den+1,den):
                    z=(Q(i,den),Q(j,den))
                    if sq(z)>q*q:continue
                    v=(Q(0),Q(0)); p=(Q(1),Q(0))
                    for k,b in enumerate(a,1):
                        v=add(v,scal(k,mul(b,p)));p=mul(p,z)
                    assert sq(v)*(1-q)**2<=4*area
                    derivative+=1
# Ordered finite endpoint bijections preserve all separator side tests.
order=0
for n in range(4,31):
    # orientation preserving, nonlinear order-preserving map after cutting
    x=[Q(i,n) for i in range(n)]
    y=[Q(i*i,n*n) for i in range(n)]
    for i,j,k in combinations(range(n),3):
        assert x[i]<x[j]<x[k] and y[i]<y[j]<y[k]
        for a,b,c in [(i,j,k),(i,k,j),(j,k,i)]:
            assert ((x[c]-x[a])%1 < (x[b]-x[a])%1)==((y[c]-y[a])%1 < (y[b]-y[a])%1)
            order+=1
# North-south conjugation of translation by rational dilations:
# h_t(x)=t*h(x/t)=x+t; chordal distances decay without floating point.
mobius=0
for x,y in combinations(range(-3,4),2):
    for t in [8,16,32,64,128,256,512,1024]:
        d=Q((x-y)**2,(1+(x+t)**2)*(1+(y+t)**2))
        assert d<=Q(16*(x-y)**2,t**4)
        mobius+=1
print(f"PASS {cone} exact cone-radius inequalities; 4 flat chart disks; {derivative} rational derivative bounds; {order} cyclic-order separator panels; {mobius} exact north-south chordal controls")
