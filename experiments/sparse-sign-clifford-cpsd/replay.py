"""Exact Gaussian-rational symbolic Pauli Gram and projection replay."""
from fractions import Fraction as F
from itertools import combinations
Z=(F(0),F(0));O=(F(1),F(0))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
ph=[O,(F(0),F(1)),(-F(1),F(0)),(F(0),-F(1))]
# XY=iZ, YZ=iX, ZX=iY; reverse order gives -i.
pos={('X','Y'):'Z',('Y','Z'):'X',('Z','X'):'Y'}
def stringmul(a,b):
 phase=0;out=[]
 for x,y in zip(a,b):
  if x=='I':out.append(y)
  elif y=='I':out.append(x)
  elif x==y:out.append('I')
  elif (x,y)in pos:out.append(pos[x,y]);phase+=1
  else:out.append(pos[y,x]);phase-=1
 return ''.join(out),ph[phase%4]
def pmul(A,B):
 C={}
 for a,x in A.items():
  for b,y in B.items():
   c,p=stringmul(a,b)
   C[c]=add(C.get(c,Z),mul(mul(x,y),p))
 return {a:x for a,x in C.items()if x!=Z}
def padd(A,B):
 C=A.copy()
 for a,x in B.items():C[a]=add(C.get(a,Z),x)
 return {a:x for a,x in C.items()if x!=Z}
def scale(A,c):return {a:mul(x,(F(c),F(0)))for a,x in A.items()if c}
def vec(r,entries):
 v=[F(0)]*r
 for i,a in entries:v[i]=F(a)
 return v
panels=0;labels_total=0;gram_checks=0;anti=0
for k in range(1,11):
 r=2*k;I={'I'*k:O};gam=[]
 for j in range(k):
  for a in ('X','Y'):
   gam.append({'Z'*j+a+'I'*(k-j-1):O})
 assert all(pmul(G,G)==I for G in gam)
 for i,j in combinations(range(r),2):
  assert not padd(pmul(gam[i],gam[j]),pmul(gam[j],gam[i]))
  anti+=1
 labels=[vec(r,[(i,a)])for i in range(r)for a in (1,-1)]
 for j in range(1,r):
  labels += [vec(r,[(0,F(3*a,5)),(j,F(4*a,5))])for a in (1,-1)]
 for i,j in combinations(range(1,r),2):
  labels.append(vec(r,[(i,F(3,5)),(j,F(4,5))]))
 n=2*k*k+5*k-1
 assert len(labels)==n and n<4*k*k+2*k+2 and n<=r*r+r and (k==1 or n<r*r+r)
 Fs=[]
 for x in labels:
  assert sum(a*a for a in x)==1
  G={}
  for a,P in zip(x,gam):G=padd(G,scale(P,a))
  assert pmul(G,G)==I
  E=scale(padd(I,G),F(1,2))
  assert pmul(E,E)==E
  assert all(v[1]==0 for v in E.values()) # Hermitian Pauli expansion
  Fs.append(E)
 for i in range(n):
  for j in range(i,n):
   g=(1+sum(a*b for a,b in zip(labels[i],labels[j])))/4
   assert 0<=g<=F(1,2) and (100*g).denominator==1
   assert pmul(Fs[i],Fs[j]).get('I'*k,Z)==(g,F(0))
   gram_checks+=1
 panels+=1;labels_total+=n
print('PASS',panels,'Clifford families',labels_total,'rational labels',gram_checks,'exact trace Gram identities',anti,'generator anticommutations')
