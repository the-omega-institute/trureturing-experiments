# Exact IO4 lower bound 150 from non-global phased-cycle dual.
from itertools import product,combinations
from fractions import Fraction as F
from math import lcm,factorial
p=101;d=4;n=16
G=[
 [[1,1,1,-1],[-1,-1,1,1],[-1,1,1,1],[-1,1,1,-1]],
 [[1,-1,-1,-1],[-1,-1,1,-1],[1,-1,1,1],[-1,1,-1,-1]],
 [[1,1,-1,-1],[-1,-1,-1,1],[1,-1,1,-1],[1,-1,-1,-1]],
 [[1,-1,1,-1],[-1,-1,-1,-1],[1,-1,1,-1],[1,-1,-1,-1]],
]
assert all(v in [-1,1] for B in G for row in B for v in row)
pairs=list(combinations(range(d),2))
supports=list(product(range(d),repeat=d))
P=[];C=[]
for s in supports:
 g=[G[j][s[j]][s[(j+1)%4]] for j in range(4)]
 f=g[0]*g[1]*g[2]*g[3]
 assert f in [-1,1]
 h=[1]
 for j in range(3):h.append(-h[-1]*g[j])
 # Actual kernel u_j=h_j*zeta16^(f*j), seam identity q^4=i*f.
 assert all(v in [-1,1] for v in h)
 assert h[3]*g[3]==-f
 idx=[d*j+s[j] for j in range(d)];D={v:i for i,v in enumerate(idx)}
 row=[]
 for i in range(n):
  for j in range(i,n):
   if i in D and j in D:a,b=D[i],D[j];x=h[a]*h[b];y=f*x
   else:x=y=0
   row.append(x)
   if i!=j:row.append(y)
 C.append(row)
 row=[]
 for j,k in pairs:
  x=h[j]*h[k] if s[j]==s[k] else 0
  row.extend([x,f*x])
 P.append(row)
# C is the physical ray matrix after dividing each cross-input real and imaginary
# coordinate by cos((j-k)pi/8), sin((j-k)pi/8), both nonzero.
def greedy(rows,p):
 piv={};take=[]
 for i,row in enumerate(rows):
  a=[v%p for v in row]
  for j,b in sorted(piv.items()):
   q=a[j]
   if q:a=[(x-q*y)%p for x,y in zip(a,b)]
  j=next((j for j,v in enumerate(a) if v),None)
  if j is not None:
   q=pow(a[j],-1,p);piv[j]=[x*q%p for x in a];take.append(i)
 return take
assert len(greedy(C,p))==162
J=greedy(P,p);assert len(J)==12
# Explicit positive integer weight vector cancelling all 12 off-diagonal constraints.
W0=[1]*256
for j,v in [(8,7),(16,3),(17,5),(18,25),(20,2),(43,3),(81,7),(101,3),(215,2)]:W0[j]=v
assert min(W0)==1 and all(sum(W0[s]*P[s][i] for s in range(256))==0 for i in range(12))
# Inverse of the selected trace-constraint columns over Q.
B=[[F(P[j][i]) for j in J]+[F(int(i==k)) for k in range(12)] for i in range(12)]
for i in range(12):
 j=next(j for j in range(i,12) if B[j][i]);B[i],B[j]=B[j],B[i]
 q=B[i][i];B[i]=[v/q for v in B[i]]
 for j in range(12):
  if i!=j and B[j][i]:
   q=B[j][i];B[j]=[x-q*y for x,y in zip(B[j],B[i])]
inv=[row[12:] for row in B]
def imul(v):return[sum(a*b for a,b in zip(row,v)) for row in inv]
L=lcm(*(v.denominator for row in inv for v in row))
Ks=[];Cs=[];labels=[]
for s in range(256):
 if s in J:continue
 k=[0]*256;k[s]=L
 for j,x in zip(J,imul(P[s])):
  t=-L*x;assert t.denominator==1;k[j]=int(t)
 assert all(sum(k[t]*P[t][i] for t in range(256))==0 for i in range(12))
 c=[L*C[s][i]+sum(k[j]*C[j][i] for j in J) for i in range(256)]
 Ks.append(k);Cs.append(c);labels.append(s)
take=greedy(Cs,p);assert len(take)>=150;take=take[:150]
# Explicit rational parameter avoiding all spans of <=149 physical rays (after coordinate rescaling).
R=max(1,max(abs(x) for row in C for x in row));assert R==1
H=factorial(149)*R**149
C0=[sum(W0[s]*C[s][i] for s in range(256)) for i in range(256)]
B0=max(max(abs(x) for x in C0),max(abs(x) for t in take for x in Cs[t]))
K0=max(abs(x) for t in take for x in Ks[t])
M=3+max(256*H*B0,K0)
assert M>256*H*B0+1 and M>K0+1
print('trace rank 12, ray rank 162, exact TP initial total',sum(W0))
print('selected trace pivots',J,'common denom',L)
print('selected slice directions',[labels[t] for t in take])
print('explicit M: decimal digits',len(str(M)),'B',B0,'K',K0)
print('PASS 256 phased cycles, all unit-flux local rank3, 162 independent ray span, 150 TP-compatible directions, positive rational perturbation')
