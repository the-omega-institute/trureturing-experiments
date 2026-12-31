from fractions import Fraction
from itertools import product
N=200
best=[0]*(N+1); counts=[0]*(N+1); walks=0
for a in range(1,N-1):
 for b in range(1,N-a):
  for c in range(1,N-a-b+1):
   walks+=1
   x,y,z=a,b,c; n=a+b+c; k=4
   while n<=N:
    if k>best[n]:best[n]=k;counts[n]=1
    elif k==best[n]:counts[n]+=1
    x,y,z=y,z,n;n=x+y+z;k+=1
assert (best[61],counts[61])==(7,9)
assert all(best[n]>=4 and counts[n]>0 for n in range(3,N+1))
print('direct distinct ordered triples',walks,'range',N,'source p61',counts[61],'max observed',max(counts))
A=((0,1,0),(0,0,1),(1,1,1)); B=((-1,-1,1),(1,0,0),(0,1,0))
I=((1,0,0),(0,1,0),(0,0,1))
def mul(a,b):return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in zip(*b)) for r in a)
def mv(a,x):return tuple(sum(i*j for i,j in zip(r,x)) for r in a)
assert mul(A,B)==mul(B,A)==I
a=b=I; checks=0; plane=0
for k in range(1,81):
 a=mul(a,A);b=mul(b,B)
 assert mul(a,b)==I
 if k<3:continue
 E=max(abs(r[1])+abs(r[2]) for r in b)
 H=sum(x*y for x,y in zip(a[0],(1,1,4)))
 for shift in (1,2,3,19):
  n=3*E*H+shift
  r=Fraction(n,H)
  target=mv(a,(r,r,4*r))
  # Different rounding: floor coordinates, no nearest-integer assumption.
  y=(n,target[1].__floor__(),target[2].__floor__())
  x=mv(b,y)
  assert min(x)>0 and x[2]>x[0]+x[1]
  assert mv(a,x)[0]==n and mv(mul(a,A),mv(B,x))[0]==n
  checks+=1
 for s,t in product(range(-2,3),repeat=2):
  z=(0,s,t);x=mv(b,z)
  assert mv(a,x)==z and sum(c*d for c,d in zip(a[0],x))==0
  plane+=1
print('independent floor rounding extensions',checks,'integer plane inverse checks',plane)
print('bound',14155777**2)
