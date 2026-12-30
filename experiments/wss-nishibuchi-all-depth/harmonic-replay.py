from math import gcd, comb
from fractions import Fraction as F
def chi(x):return 1 if x%5 in (1,4) else -1
weights={1:(0,0,-1,0,1),2:(0,0,0,-1,1),3:(0,1,-1,0,0),4:(0,1,0,-1,0)}
def test(M):
 inv={x:pow(x,-1,M) for x in range(1,M) if gcd(x,M)==1}
 def h(a,b):return sum(v for k,v in inv.items() if a*M<k<b*M)%M
 def A(a,b):return sum((-1 if k%2 else 1)*v for k,v in inv.items() if a*M<k<b*M)%M
 H=sum(weights[M%5][b%5]*v for b,v in inv.items())%M
 S=h(F(1,5),F(2,5));B=h(0,F(1,2))
 assert 5*H%M==2*chi(M)*S%M
 assert h(0,F(1,6))-h(0,F(1,3))==B or (h(0,F(1,6))-h(0,F(1,3))-B)%M==0
 assert A(0,F(1,3))==B and A(0,F(1,5))==(B-S)%M
 assert A(F(1,5),F(1,3))==S and A(F(1,3),F(3,5))==S
 # Match the exact folded multiplication-three partition coordinate by coordinate.
 fold=[]
 for k in inv:
  if 2*k>=M:continue
  if 6*k<M:v=3*k
  elif 3*k<M:v=M-3*k
  else:v=3*k-M
  assert 0<2*v<M and gcd(v,M)==1
  fold.append(v)
 assert sorted(fold)==[k for k in inv if 2*k<M]
 return H,S,len(inv)
def fib(n):
 a,b=0,1
 for _ in range(n):a,b=b,a+b
 return a
def modrat(z,M,p):
 n,d=z.numerator,z.denominator
 while d%p==0:
  assert n%p==0
  d//=p;n//=p
 return n*pow(d,-1,M)%M
panels=points=0
for M in [7,11,13,17,19,23,49,77,91,121,143,169,187,209,221,323,343,529,625+6,1001]:
 if gcd(M,30)!=1:continue
 H,S,N=test(M);panels+=1;points+=N
primepanels=0
for p,kmax in [(7,5),(11,4),(13,4),(17,4),(19,3),(23,3),(29,3),(31,3)]:
 for k in range(1,kmax+1):
  M=p**k;H,S,N=test(M);G=fib(p-chi(p))
  z=sum(F((-1)**j*comb(2*j,j)*5**j*G**(2*j),16**j*(2*j+1)) for j in range(k))*F(chi(p)*G,p)
  assert H==modrat(z,M,p)
  assert S==5*pow(2*chi(M),-1,M)*modrat(z,M,p)%M
  primepanels+=1;points+=N
print('composite-inclusive panels',panels,'prime-power panels',primepanels,'exact unit summands per primary pass',points)
