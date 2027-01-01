from fractions import Fraction as F
from itertools import combinations,permutations
M=[[1,1,0,0,1],[1,2,0,1,0],[0,0,1,2,2],[0,1,1,1,1],[1,0,1,1,4]]
# a+b sqrt(2) pairs, arithmetic exact
z=(0,0);one=(1,0);s=(0,1);ns=(0,-1);u=(1,1);nu=(-1,-1);neg=(-1,0)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def dot(a,b):
 v=z
 for x,y in zip(a,b):v=add(v,mul(x,y))
 return v
rows=[(one,z,z),(z,one,z),(u,nu,one),(z,z,one),(neg,z,one)]
cols=[(one,one,z),(one,s,one),(z,z,one),(z,one,one),(one,z,neg)]
for i in range(5):
 for j in range(5):
  a=dot(rows[i],cols[j]);assert mul(a,a)==(M[i][j],0)
R=[[(1,0,0,0)],[(0,1,0,0),(0,0,1,0)],[(1,-1,0,0),(0,0,-1,1)],[(0,0,0,1)],[(-1,0,0,1)]]
C=[[(1,1,0,0)],[(1,1,1,1)],[(0,0,0,1)],[(0,1,0,1)],[(1,0,0,-1)]]
def outer_sum(V):return [[sum(v[i]*v[j] for v in V) for j in range(4)] for i in range(4)]
A=list(map(outer_sum,R));B=list(map(outer_sum,C))
for i in range(5):
 for j in range(5):
  assert sum(A[i][a][b]*B[j][b][a] for a in range(4) for b in range(4))==M[i][j]
  assert sum(sum(u*v for u,v in zip(x,y))**2 for x in R[i] for y in C[j])==M[i][j]
# exact ordinary rank, rational size3 forced contacts, cross ratio
from math import isqrt
def det(A):
 n=len(A);return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*__import__('math').prod(A[i][p[i]] for i in range(n)) for p in permutations(range(n)))
assert det(M)==0
minors=[det([[M[i][j] for j in c] for i in r]) for r in combinations(range(5),4) for c in combinations(range(5),4)]
assert any(minors)
for r,c,d in [(0,2,3),(1,2,4)]:
 assert M[r][c]==M[r][d]==0
 assert [bool(M[i][c]) for i in range(5)]!=[bool(M[i][d]) for i in range(5)]
for c,r,t in [(0,2,3),(1,2,4)]:
 assert M[r][c]==M[t][c]==0
 assert list(map(bool,M[r]))!=list(map(bool,M[t]))
ratio=F(M[0][0]*M[1][1],M[0][1]*M[1][0]);assert ratio==2 and isqrt(ratio.numerator)**2!=ratio.numerator
print('PASS: 25 Q(sqrt2) Gram squares, 25 rational PSD traces, 25 independent integer dot traces, 25 rank4 minors, 4 exact forcing contacts, cross ratio',ratio)
