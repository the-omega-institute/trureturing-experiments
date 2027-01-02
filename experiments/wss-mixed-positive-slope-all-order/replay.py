from fractions import Fraction as F
from math import gcd,lcm
from random import Random

def val(x,p):
 x=F(x);assert x;a,b=x.numerator,x.denominator;e=0
 while a%p==0:a//=p;e+=1
 while b%p==0:b//=p;e-=1
 return e
def mod(x,N):
 x=F(x);return x.numerator*pow(x.denominator,-1,N)%N

# All integral affine solutions with ordinary gcd compatibility have exact
# p-adic closure; finite residues solve primitive equation and lift to actual
# nonnegative integer parameters. Include prime-to-p factors and phases.
rng=Random(9587)
affine=0;foreign=0;phase=0
for p in (2,3,5):
 for _ in range(220):
  si,sj=rng.randint(1,20),rng.randint(1,20);g=gcd(si,sj)
  M=rng.randint(1,8);e1,e0=rng.randrange(M),rng.randrange(M)
  L0=si*e1-sj*e0
  b=rng.randint(-30,30)
  ell=L0+M*g*b
  a,c=si//g,sj//g
  u0=next(u for u in range(c)if (a*u-b)%c==0)
  v0=(a*u0-b)//c
  N=p**3
  pairs={(u0+c*k)%N*N+(v0+a*k)%N for k in range(N)}
  literal={u*N+v for u in range(N)for v in range(N)if (a*u-c*v-b)%N==0}
  assert pairs==literal and len(pairs)==N
  for k in (0,1,3,N-1):
   u=u0+c*(k+N*30);v=v0+a*(k+N*30)
   n=e1+M*u;m=e0+M*v
   assert n>=0 and m>=0 and si*n-sj*m==ell and n%M==e1 and m%M==e0;phase+=1
  t=rng.randint(-50,50);Q=lcm(g,M)
  assert ((t-b)%g==0)==(((t%Q)-b)%g==0)
  if g%p and g>1:
   # p-adic equation modulo p^k can be solvable with no ordinary integer solution.
   bad=1
   if bad%g:
    assert any((si*n-sj*m-bad)%p==0 for n in range(p)for m in range(p));foreign+=1
  affine+=1

# Strictly positive slopes 1,2 and only normalized double root in branch1:
# A_m=3^m m², B_n=2*3^(2n). All squareclasses covered by root saturation.
# Check exact targets after valuation normalization for positive/negative t,
# nonsquare classes use DIFFERENT slopes and n=(ell+m)/2.
p=3;N=3**5;checks=mixed=0
for t in range(-7,8):
 for unit in (1,2,4,5,7,8):
  target=F(p)**t*unit
  found=False
  if unit%3==2:
   ell=next(h for h in range(32,36)if h%2==t%2);k=(ell-t)//2
   assert k>=8
   for z in range(1,2*N):
    if z%3==0:continue
    m=p**k*z
    if (ell+m)%2:continue
    n=(ell+m)//2
    assert 2*n-m==ell and n>0 and m>0
    q=2*F(p)**ell/F(m*m)
    if mod(q/F(p)**t,N)==unit%N:
     assert val(q,p)==t;found=True;mixed+=1;break
  else:
   h=next(h for h in range(32,40)if h%2==t%2 and h%3);k=(h-t)//2
   for z in range(1,N):
    if z%3==0:continue
    m=p**k*z;n=m+h
    q=F(p)**h*F(n*n,m*m)
    if mod(q/F(p)**t,N)==unit%N:
     assert val(q,p)==t;found=True;break
  assert found;checks+=1

# Actual interleaved LRS with extra higher slope exponential on either branch.
# y_2n=3^n n²+3^(3n), y_2n+1=2*3^(2n)+3^(4n).
# Compare dominant normalized values and corrections; no empirical asymptotic theorem.
controls=0
for n in range(1,100):
 A=3**n*n*n;B=2*3**(2*n)
 Ya=A+3**(3*n);Yb=B+3**(4*n)
 assert val(F(Ya,A)-1,3)==2*n-2*val(n,3)
 assert val(F(Yb,B)-1,3)==2*n
 assert val(Ya,3)==val(A,3) and val(Yb,3)==val(B,3)
 controls+=2
print("PASS affine",affine,"phase lifts",phase,"foreign-gcd controls",foreign,"target classes",checks,"distinct-slope target",mixed,"actual dominant perturbation",controls)
