from fractions import Fraction as F
from math import factorial,lcm

def val(x,p):
 x=F(x);assert x;e=0
 a,b=x.numerator,x.denominator
 while a%p==0:a//=p;e+=1
 while b%p==0:b//=p;e-=1
 return e
def mod(x,N):x=F(x);return x.numerator*pow(x.denominator,-1,N)%N

# Rational equal-slope Binet with arbitrary polynomial factors (repeated roots).
normchecks=0
for p,s,roots,polys in [
 (2,1,[2,6,10],[(1,2),(3,),(-1,)]),
 (3,0,[2,4,5],[(1,),(1,-3,2),(2,)]),
 (5,2,[25,50,75],[(1,1),(-2,), (5,)])]:
 def P(c,n):return sum(a*n**j for j,a in enumerate(c))
 units=[r//p**s for r in roots]
 T=1
 for u in units:
  h=1
  while pow(u,h,p**2)!=1:h+=1
  T=lcm(T,h)
 S=s*T
 betas=[r**T//p**S for r in roots]
 assert all(b%p**2==1 for b in betas)
 for r in range(T):
  for n in range(20):
   direct=sum(P(c,r+T*n)*a**(r+T*n)for c,a in zip(polys,roots))
   Fnorm=sum(P(c,r+T*n)*a**r*b**n for c,a,b in zip(polys,roots,betas))
   assert direct==p**(S*n)*Fnorm;normchecks+=1

# Fractional common slope with actual arbitrary seeds, characteristic X³-p.
for p in (2,3,5,7):
 for seeds in [(1,2,3),(0,-5,2),(-1,0,4)]:
  x=list(seeds)
  for n in range(3,90):x.append(p*x[n-3])
  for r in range(3):
   for n in range(30):
    assert x[r+3*n]==p**n*seeds[r];normchecks+=1

# Q(sqrt(3)) exact coordinates, roots 1±sqrt3, p2 common slope 1/2,
# T even; normalized squared roots 2±sqrt3 non-torsion units.
D=3
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]+D*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scale(x,c):return x[0]*c,x[1]*c
def conj(x):return x[0],-x[1]
def power(x,n):
 z=(F(1),F(0))
 for _ in range(n):z=mul(z,x)
 return z
A=(F(1),F(1));Ab=conj(A);b=(F(2),F(1));bb=conj(b)
assert power(A,2)==scale(b,2)
h=1
while tuple(mod(i,4)for i in power(b,h))!=(1,0):h+=1
T=2*h;S=h
B=power(b,h);Bb=conj(B)
assert power(A,T)==scale(B,2**S)
for r in range(T):
 for n in range(28):
  # Arbitrary algebraic-conjugate weights, repeated polynomial coefficients preserved.
  c=(F(r+T*n+1),F(2));cc=conj(c)
  direct=add(mul(c,power(A,r+T*n)),mul(cc,power(Ab,r+T*n)))
  normalized=add(mul(mul(c,power(A,r)),power(B,n)),mul(mul(cc,power(Ab,r)),power(Bb,n)))
  assert direct[1]==normalized[1]==0 and direct==scale(normalized,2**(S*n));normchecks+=1

# Finite exact coordinate exponential decomposition used in extension language.
# All inputs in Z_p[sqrt(D)], scale τ=p² to ensure high convergence (at p2 exactly4).
def Exp(y,p,L):
 N=2*L+4
 z=(F(0),F(0));power_y=(F(1),F(0))
 for n in range(N):
  z=add(z,scale(power_y,F(1,factorial(n))))
  power_y=mul(power_y,y)
 return z

ec=0
for p in (2,3,5):
 tau=p**2
 for L in (3,4,5):
  N=p**L
  for a in range(5):
   for b in range(5):
    y=(F(tau*a),F(tau*b))
    left=Exp(y,p,L)
    right=mul(Exp((F(tau*a),F(0)),p,L),Exp((F(0),F(tau*b)),p,L))
    assert tuple(mod(x,N)for x in left)==tuple(mod(x,N)for x in right);ec+=1

# Actual shell normalization with polynomial-exponential normalized functions;
# compare finite analytic chart variables for positive common slope and arbitrary gaps.
import random
rng=random.Random(708)
shell=0
for p,S,unit in ((2,2,5),(3,1,10),(5,3,26)):
 def Fnorm(i,n):return (n*n+1 if i else n+2)*F(unit)**n
 for _ in range(300):
  i,j=rng.randrange(2),rng.randrange(2)
  n=rng.randrange(0,14);h=rng.randrange(-n,14)
  a,b=Fnorm(i,n+h),Fnorm(j,n)
  t=S*h+val(a,p)-val(b,p);h0,rho=divmod(t,S);d=h-h0
  direct=F(p)**(S*h-t)*a/b
  reduced=F(p)**(S*d-rho)*Fnorm(i,n+h0+d)/Fnorm(j,n)
  assert direct==reduced and val(direct,p)==0;shell+=1
print("PASS normalization",normchecks,"finite-extension exponential coordinate products",ec,"shell identities",shell)
