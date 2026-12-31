from fractions import Fraction as F
from itertools import product
from math import lcm
# L=(1/2)[[1+x,y],[y,1-x]], unit disk. Q=2,H=4,J=8.
H,J=4,8;n=2;d=2;N=6
# slots X=0,1;Y=2,3; u=4..9, v=10..15.
X=[0,1];Y=[2,3];u=list(range(4,10));v=list(range(10,16))
# Z entries order 00,01,10,11; t=x,y. Z+t equation rows.
eq=[([1,0,0,0,-1,0],-3),([0,1,0,0,0,-1],0),
    ([0,0,1,0,0,-1],0),([0,0,0,1,1,0],-3)]
left=X+u;right=Y+v
L=[{i:1} for i in range(16)]
for i,j in product(range(2),repeat=2):
 e=2*i+j;L+=[{X[i]:1,u[e]:1},{Y[j]:1,v[e]:-1}]
for a,b in eq:L+=[{u[i]:a[i] for i in range(N) if a[i]},{v[i]:1 for i in range(N)}]
def matrix(x,y):
 z=[x-3,y,y,-x-3];w=z+[x,y]
 B=[[F(0)]*16 for _ in range(16)]
 for i in range(16):B[i][i]=H if i<4 else J
 for i,j in product(range(2),repeat=2):B[X[i]][Y[j]]=B[Y[j]][X[i]]=z[2*i+j]
 for i in range(N):B[u[i]][v[i]]=B[v[i]][u[i]]=w[i]
 M=[[sum(a*b*B[k][l] for k,a in i.items() for l,b in j.items()) for j in L]for i in L]
 obs={}
 for i in range(16):
  for j in range(i,16):
   if (i in X and j in Y) or any((i,j)==(a,b) for a,b in zip(u,v)):continue
   obs[i,j]=M[i][j]
 for k in range(16,len(L),2):
  for a,side in [(k,left),(k+1,right)]:
   obs[a,a]=M[a][a]
   for i in side:obs[i,a]=M[i][a]
  obs[k,k+1]=M[k][k+1]
 assert [obs[k,k+1] for k in range(16,24,2)]==[0]*4
 assert [obs[k,k+1] for k in range(24,32,2)]==[b for a,b in eq]
 assert M[u[4]][v[4]]==x and M[u[5]][v[5]]==y
 assert all(M[i][i]%2==0 for i in range(len(L)))
 D=[[F(0)]*(len(L)+1) for _ in range(len(L)+1)]
 for i in range(len(L)):
  D[0][i+1]=D[i+1][0]=M[i][i]/2
 for i,j in product(range(len(L)),repeat=2):
  D[i+1][j+1]=D[0][i+1]+D[0][j+1]-M[i][j]
  assert D[0][i+1]+D[0][j+1]-D[i+1][j+1]==M[i][j]
 den=lambda xs:lcm(*(F(t).denominator for t in xs))
 assert den([x,y])==den(t for row in M for t in row)==den(t for row in D for t in row)
 return obs
o=matrix(F(0),F(0));ct=0
for x,y in product([F(-1),F(-1,2),F(0),F(1,2),F(1)],repeat=2):
 if x*x+y*y<=1:
  assert matrix(x,y)==o;ct+=1
print('PASS rational disk parameter-integral affine PSD/EDM',ct,'points on one literal mask',len(L),'Gram vertices',len(o),'observed entries')
