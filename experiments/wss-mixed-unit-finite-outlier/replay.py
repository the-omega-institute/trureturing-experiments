from fractions import Fraction as F
from itertools import product

def val(x,p):
 x=F(x);assert x;a,b=x.numerator,x.denominator;e=0
 while a%p==0:a//=p;e+=1
 while b%p==0:b//=p;e-=1
 return e

def mod(x,N):
 x=F(x);return x.numerator*pow(x.denominator,-1,N)%N

def ppow(p,k):return F(p)**k

def power_test(x,p,m):
 if not x:return True
 t=val(x,p)
 if t%m:return False
 N=p**(val(m,p)+2)
 powers={pow(u,m,N)for u in range(1,N)if u%p}
 return mod(F(x)/ppow(p,t),N)in powers
# Shifted power-class band identities. V near b0 is b0+c*(p^K Zp)^m.
# Compare actual quotient membership with baseline in classes w >> delta,
# or shifted center in classes w << delta. Denom and numerator orientations.
bands=0
for p in (2,3,5,7):
 for m in (2,3,4):
  A0,B0=F(2*p+1),F(p+1);c=A0/B0
  K=2;coef=F(2*p+1)
  def V(b):
   if b==B0:return True
   z=(b-B0)/coef
   return val(z,p)>=K*m and power_test(z,p,m)
  C=val(m,p)+4
  for vd in (8,12,16):
   for vw in range(4,21):
    if abs(vd-vw)<=C:continue
    for u,v in product((1,p+1,2*p+1),(1,p+1,2*p+1)):
     a=A0+ppow(p,vd)*u;x=c+ppow(p,vw)*v
     left=V(a/x)
     if vw<vd-C:assert left==V(A0/x)
     else:assert left==V(a/c)
     # denominator-outlier orientation: target base B0/A0, same V center.
     c2=B0/A0;x2=c2+ppow(p,vw)*v
     actual=V(x2*a)
     if vw<vd-C:assert actual==V(x2*A0)
     else:assert actual==V(c2*a)
     bands+=2
# Early actual outlier counterexample.
y=[2,2,2]
for n in range(3,25):y.append(9*y[n-1]-27*y[n-2]+27*y[n-3])
def P(n):return F(18-16*n+4*n*n,9)
assert all(y[n]==3**n*P(n)for n in range(len(y)))
x=[n*n+y[n]for n in range(len(y))]
assert x[:3]==[2,3,6]
def squareclass(a):
 t=val(a,3);return t%2,mod(F(a)/ppow(3,t),3)
classes={squareclass(a):a for a in (1,2,3,6)}
assert len(classes)==4
targets=0
for t in range(-20,21):
 for u in (1,2,4,5,7,8):
  q=ppow(3,t)*u;a=classes[squareclass(q)]
  if t<=val(a,3):b=F(a)/q
  else:b=q*F(a)
  assert val(b,3)>=0 and power_test(b,3,2)
  targets+=1
# Rational approximating values near any normalized square:
# actual x_n= n²+3^n P(n) congruent to n² mod arbitrary p^L for sufficiently large n.
tails=0
for L in range(1,9):
 for r in range(min(30,3**L)):
  n=r+(L+4)*3**L
  assert val(P(n),3)>=-2
  assert (n*n-r*r)%3**L==0 and n-2>=L
  # hence x_n ≡ r² mod 3^L, no enormous integer 3^n needed
  tails+=1
# Exact algebraic norm-to-integer-LRS conversion control.
D=2
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]+D*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scale(x,c):return x[0]*c,x[1]*c
def power(x,n):
 y=(1,0)
 for _ in range(n):y=mul(y,x)
 return y
A=(2,1);B=(2,-1)
norms=[]
for n in range(35):
 U=add(scale(power(A,n),n),scale(power(B,n),-1))
 norms.append(U[0]**2-2*U[1]**2)
 # Norm = (n²+1)2^n - n(A^(2n)+B^(2n)).
 assert norms[-1]==(n*n+1)*2**n-n*add(power(A,2*n),power(B,2*n))[0]
# Annihilator (X-2)^3*(X²-12X+4)^2 (product roots A²,B²).
def pmul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
pol=[1]
for a in [[-2,1]]*3+[[4,-12,1]]*2:pol=pmul(pol,a)
assert all(sum(c*norms[n+j]for j,c in enumerate(pol))==0 for n in range(len(norms)-len(pol)+1))
print("PASS local shifted bands",bands,"early squareclass targets",targets,"tail approximations",tails,"norm recurrence",len(norms)-len(pol)+1)
