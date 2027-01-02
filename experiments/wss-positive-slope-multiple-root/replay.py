from fractions import Fraction as F
from math import gcd,lcm

def val(x,p):
 x=F(x);assert x
 a,b=x.numerator,x.denominator;e=0
 while a%p==0:a//=p;e+=1
 while b%p==0:b//=p;e-=1
 return e

def mod(x,N):
 x=F(x);return x.numerator*pow(x.denominator,-1,N)%N

def ppower(p,k):return F(p)**k

def classes(p,M):
 depth=val(M,p)+2;modulus=p**depth
 U=[u for u in range(modulus)if u%p]
 H={pow(u,M,modulus)for u in U}
 canon=lambda u:min(u*h%modulus for h in H)
 def cl(x):
  t=val(x,p);return (t%M,canon(mod(F(x)/ppower(p,t),modulus)))
 G={(t,canon(u))for t in range(M)for u in U}
 def mul(a,b):return ((a[0]+b[0])%M,canon(a[1]*b[1]))
 def power(a,n):return (a[0]*n%M,canon(pow(a[1],n,modulus)))
 return G,cl,mul,power,modulus
checks=0
for p in (2,3,5,7):
 for M in (1,2,3,4,6):
  G,cl,mul,power,modulus=classes(p,M)
  for x in (1,-1,p,2*p+1,-p*p,1+p**(val(M,p)+2)):
   for y in (1,-1,p,2*p+1):
    assert cl(F(x)*y)==mul(cl(x),cl(y));checks+=1
   assert cl(F(x)**M)==cl(1);checks+=1
  if M==6:
   G2={power(g,2)for g in G};G3={power(g,3)for g in G}
   assert {mul(x,y)for x in G2 for y in G3}==G

# Exact local power-image residue permutations for P=n²(n-1)^3,
# denominator root 0 (m2) or root1 (m3), generic shifts h.
P=lambda n:n*n*(n-1)**3
local=0
for p in (2,3,5):
 for root,m,c in [(0,2,-1),(1,3,1)]:
  for h in (2,3,5,7,12):
   K=val(h,p)+val(h+1,p)+val(h-1,p)+val(m,p)+4
   ch=F(c,P(root+h))
   for ell in (2,3,4):
    N=p**ell;S=set();T=set()
    for t in range(N):
     w=p**K*t
     q=F(P(root+w),P(root+h+w))/(ch*p**(K*m))
     S.add(mod(q,N));T.add(pow(t,m,N))
     local+=1
    assert S==T
# Near-root phase class sets with M=6. CRT lifts realize every w^m class.
phase=0
for p in (2,3,5):
 M=6;G,cl,mul,power,N=classes(p,M);vp=val(M,p)
 for root,m,c in [(0,2,-1),(1,3,1)]:
  for e in range(M):
   if (e-root)%p**vp:continue
   expected={mul(mul(cl(ppower(p,e)),cl(c)),power(g,m))for g in G}
   got=set()
   for v,ur in G:
    k=vp+5+((v-(vp+5))%M)
    # w=p^k u with u in representative residue mod N, tune n phase.
    for lift in range(M):
     uu=ur+N*lift;w=p**k*uu;n=root+w
     if n%M!=e:continue
     actual=mul(cl(ppower(p,n%M)),cl(P(n)))
     got.add(actual);phase+=1
     assert actual in expected
   assert got==expected
# New double-root-only dense example, x_n=3^n n²(n²+1).
# Polynomial ratios miss odd valuations, but geometric factor enables all squareclasses.
p=3;M=2;G,cl,mul,power,N=classes(p,M)
P=lambda n:n*n*(n*n+1)
T={mul(cl(ppower(3,n%2)),cl(P(n)))for n in range(1,19)}
N0={mul(cl(ppower(3,n%2)),cl(P(n)))for n in range(3,19,3)}
assert T==G and N0
assert all(val(P(n),3)%2==0 for n in range(1,100))
# For target x=3^t*u, choose gap h with parity t and residue controlling square unit.
saturated=0
for t in range(-5,6):
 for uu in (1,2,4,5,7,8):
  target=ppower(3,t)*uu
  h=next(h for h in range(24,30)if h%2==t%2 and (h%3==0)==(uu%3==1))
  k=(h-t+val(P(h),3))//2
  assert k>=8 and 2*k==h-t+val(P(h),3)
  assert cl(ppower(3,h)*P(h)/target)==cl(1)
  # n=3^k z gives quotient 3^h P(n+h)/P(n). Its normalized unit
  # target covered by exact modular search over unit z, not numerical errors.
  m=3**5
  found=False
  for z in range(1,m):
   if z%3==0:continue
   n=3**k*z
   value=ppower(3,h)*F(P(n+h),P(n))
   if val(value,3)==t and mod(value/ppower(3,t),m)==mod(target/ppower(3,t),m):
    found=True;break
  assert found;saturated+=1
print("PASS power classes",checks,"local power images",local,"phase classes",phase,"double-root dense-target exact classes",saturated)
