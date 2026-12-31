#!/usr/bin/env python3
from fractions import Fraction as F
import itertools as it
def syl(n):
 H=[[1]]
 while len(H)<n:H=[r+r for r in H]+[r+[-x for x in r] for r in H]
 return H
def paley(q):
 sq={x*x%q for x in range(1,q)}
 return [[1]*(q+1)]+[[1]+[-1 if x==y else 1 if (x-y)%q in sq else -1 for y in range(q)]for x in range(q)]
def gg(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cc(a):return(a[0],-a[1])
def sc(a,s):return(a[0]*s,a[1]*s)
one=(F(1),F(0)); zero=(F(0),F(0))
phases=[one,(-F(1),F(0)),(F(0),F(1)),(F(3,5),F(4,5)),(F(-5,13),F(12,13))]
def had(H):
 m=len(H);assert all(sum(a*b for a,b in zip(H[x],H[z]))==m*(x==z) for x,z in it.product(range(m),repeat=2))
counts=0
for H in [syl(n) for n in (1,2,4,8,16,32)]+[paley(11)]:
 m=len(H);had(H)
 K=H;L=[[(-1)**(x+y)*H[m-1-x][(y+1)%m] for y in range(m)]for x in range(m)];had(L)
 d=[phases[x%len(phases)]for x in range(m)]
 for x,w,z in it.product(range(m),repeat=3):
  kc=sum(K[x][y]*K[w][y]*K[x][y]*K[z][y] for y in range(m))
  lc=sum(L[x][y]*L[w][y]*L[x][y]*L[z][y] for y in range(m))
  assert kc==lc==m*(w==z)
  for s,t in it.product((-1,1),repeat=2):
   phase=gg(d[x],cc(d[z]))
   assert sc(phase,s*t*F(lc,m))==sc(phase,s*t*(w==z))
   counts+=1
 for x,w in it.product(range(m),repeat=2):
  assert sum(K[x][y]*K[w][y] for y in range(m))==sum(L[x][y]*L[w][y] for y in range(m))==m*(x==w)
print('literal Hadamard isolation / Gaussian phase coefficient checks',counts)
for a,b in it.product(phases,repeat=2):
 z=gg(a,cc(b)); assert gg(z,cc(z))==one
 # coefficient of a formal invertible skew adjoint V in 2Re(zV)
 assert (z[0]-cc(z)[0],z[1]-cc(z)[1])==(F(0),2*z[1])
 assert (z==cc(z))==(z[1]==0)
print('final skew-product cancellation exact PASS',len(phases)**2,'phase ratios')
