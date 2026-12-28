# Independent exact stationary iff controls and beyond-spread literal fixtures.
from fractions import Fraction as F
from itertools import product
from random import Random
import sympy as S
C=dict(fixtures=0,gate_floor=0,row_col=0,cap=0,price_spread=0,pf_nullity=0,dual=0,cycle_arcs=0,threshold_layers=0)
for d in range(40,180):
 r=1-F(1,d);z=[F(1),r,r*r];W=[x*x for x in z]
 beta=(1+r*r)/r;v=[F(1),-beta,F(1)];eta=(1-r)/(beta+r)
 assert sum(x*y for x,y in zip(v,z))==0
 S0=[[1+eta*v[i]*v[j]for j in range(3)]for i in range(3)]
 M=[[z[i]/z[j]*S0[i][j]for j in range(3)]for i in range(3)]
 t=r*r*(1+eta);assert t==r*(1-eta*beta) and 0<t<1
 assert all(x>=t for row in M for x in row);C['gate_floor']+=9
 N=[[W[j]for j in range(3)]for i in range(3)];L=[[z[i]*z[j]for j in range(3)]for i in range(3)]
 A=sum(z);B=sum(W)
 for i in range(3):
  a=sum(M[i][j]*W[j]for j in range(3));b=sum(M[j][i]for j in range(3))
  assert a==A*z[i] and b==A/z[i] and a==W[i]*b;C['row_col']+=3
 caps=[sum(M[i][j]-t for i in range(3))for j in range(3)];assert all(0<c<1 for c in caps);C['cap']+=3
 assert r**-4>t**-2 and r**-4<=t**-4;C['price_spread']+=1
 Q=S.Matrix([[M[i][j]-(sum(M[k][j]for k in range(3))if i==j else 0)for j in range(3)]for i in range(3)])
 assert Q.rank()==2 and Q*S.Matrix(W)==S.zeros(3,1);C['pf_nullity']+=1
 assert sum(map(sum,L))==t*sum(map(sum,N))+sum(w*c for w,c in zip(W,caps));C['dual']+=1;C['fixtures']+=1
# Balanced-flow AM-GM with arbitrary rational positive sqrt-prices:
# independent exact cycle decomposition controls (not feasible-optimum samples).
rng=Random(2929)
for n in range(2,9):
 for j in range(70):
  z=[F(rng.randint(1,12),rng.randint(1,7))for i in range(n)]
  F0=[[F(0)for i in range(n)]for j in range(n)]
  for _ in range(8):
   seq=rng.sample(range(n),rng.randint(2,n));w=F(rng.randint(1,9),rng.randint(1,5))
   for i,j in zip(seq,seq[1:]+seq[:1]):F0[i][j]+=w;C['cycle_arcs']+=1
  assert all(sum(F0[i])==sum(F0[j][i]for j in range(n))for i in range(n))
  assert sum(F0[i][j]*z[i]/z[j]for i,j in product(range(n),repeat=2))>=sum(map(sum,F0));C['threshold_layers']+=1
print(C)
