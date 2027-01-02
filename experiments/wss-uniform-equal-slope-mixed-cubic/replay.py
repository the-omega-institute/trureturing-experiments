from fractions import Fraction as F
from random import Random

def val(x,p):
 x=F(x)
 assert x
 a,b=x.numerator,x.denominator;e=0
 while a%p==0:a//=p;e+=1
 while b%p==0:b//=p;e-=1
 return e

def mod(x,m):
 x=F(x);return x.numerator*pow(x.denominator,-1,m)%m

def upow(a,n):return F(a)**n
def ppow(p,n):return F(p)**n

def shell_controls(p,s,u,func,action,zpower,A,B):
 rng=Random(968+p+s);checks=0;neg=0
 for _ in range(700):
  i,j=rng.randrange(len(func)),rng.randrange(len(func))
  n=rng.randrange(0,30);h=rng.randrange(-n,20);neg+=h<0
  a=ppow(p,s)*u
  fi,fj=func[i](zpower(n+h)),func[j](zpower(n))
  assert fi and fj
  t=s*h+val(fi,p)-val(fj,p)
  h0,rho=divmod(t,s);d=h-h0
  beta=zpower(h0);z=zpower(n)
  assert A-B<=rho-s*d<=B-A
  assert action(zpower(d),action(beta,z))==zpower(n+h)
  direct=upow(a,h)*fi/fj*ppow(p,-t)
  reduced=ppow(p,s*d-rho)*upow(u,d)*func[i](action(zpower(d),action(beta,z)))/fj
  assert val(direct,p)==val(reduced,p)==0 and direct==upow(u,h0)*reduced
  checks+=1
 return checks,neg
cnt=neg=0
for p,D in [(2,2),(3,2),(5,2),(7,3)]:
 f=[lambda z,D=D:z*z-D,lambda z,p=p:D0(p,z)]
 def D0(p,z):return p*(1+p*z*z)
 c,n=shell_controls(p,2,1+p,f,lambda a,b:a+b,lambda n:F(n),0,2);cnt+=c;neg+=n
for p,g,C in [(2,3,5),(3,8,4)]:
 f=[lambda z,C=C:z-C,lambda z,p=p:1+p*z*z]
 c,n=shell_controls(p,1,1+p,f,lambda a,b:a*b,lambda n,g=g:upow(g,n),0,3);cnt+=c;neg+=n
# explicit zero-free polynomial-times-geometric non-density example:
# x_n=2^n (n²-2), vP=0 for odd and1 even; shell t=0 only h=-1,0,1.
# Normalize using modulo 2^6 sufficient to recover unit residues mod32.
S=set()
for h in (-1,0,1):
 for n in range(64):
  a,b=(n+h)**2-2,n*n-2
  va,vb=val(a,2),val(b,2)
  assert va in (0,1) and vb in (0,1)
  if h+va-vb==0:S.add(mod(F(a,b)*ppow(2,h),32))
assert 3 not in S and S=={1,7,17,23,31}
# Rank-one zero-free unit-parameter example x_n=3^n(8^n-4):
# all n even have valuation n+1, odd have valuation n, hence all odd.
for n in range(144):
 v=val(8**n-4,3);assert v==(1 if n%2==0 else 0)
 assert (n+v)%2==1
# analogous dyadic fixture: H mod8={1,3}, 5 outside.
for n in range(144):
 v=val(3**n-5,2);assert v==(2 if n%2==0 else 1)
 assert (n+v)%2==0
# Exact norm-one quadratic recentering over Q(sqrt(2)).
D=2
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]+D*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def conj(x):return x[0],-x[1]
def norm(x):return mul(x,conj(x))[0]
def inv(x):return conj(x)[0]/norm(x),conj(x)[1]/norm(x)
def power(x,n):
 if n<0:return power(inv(x),-n)
 y=(F(1),F(0))
 for _ in range(n):y=mul(y,x)
 return y
A=(F(2),F(1));Ab=conj(A);g=mul(Ab,inv(A));a=norm(A)
assert norm(g)==1 and a==2 and mul(power(A,2),g)==(a,F(0))
quad=0
for ep in (0,1):
 for n in range(-12,30):
  Q=add(mul(power(A,ep),power(g,-n)),mul(power(Ab,ep),power(g,n)))
  x=add(power(A,2*n+ep),power(Ab,2*n+ep))
  assert Q[1]==x[1]==0 and Q[0]*upow(a,n)==x[0];quad+=1
# mixed slope simple-root transfer, x_n=p^n(n-r)+p^{2n}.
# exact choice n mod p^K approaching r+h/(target/p^h-1).
mixed=0
for p in (2,3,5):
 for t in (-2,-1,0,1,2):
  for unit in (1,1+p):
   target=F(unit)*ppow(p,t);h=max(3,t+3);r=1
   z=F(h)/(target/ppow(p,h)-1)
   assert val(z,p)>=0
   K=val(z,p)+7
   M=p**K
   n=mod(F(r)+z,M)
   if n<K+10:n+=M
   # modulo enough to ensure correction p^n negligible and exact denominator valuation.
   zz=F(n-r);ww=F(n+h-r)
   # compute exact valuation of actual normalized quotient via nonzero correction, large integer safe for n~10^6:
   va,vb=val(ww,p),val(zz,p)
   assert n>max(va,vb)+7
   assert val(ppow(p,h)*ww/zz-target,p)>=t+6
   # Actual corrections change numerator and denominator units above target precision.
   assert n+h-va>=7 and n-vb>=7
   mixed+=1
# mixed-slope no-zero donor example, actual early exception does not fill valuation 1.
for n in range(2,120):
 assert val(8**n-4+3**n,3)==(1 if n%2==0 else 0)
 assert (n+val(8**n-4+3**n,3))%2==1
# mixed-slope torsion cancellation: even dominant p, odd pure high slope.
for n in range(25):
 p,q=3,2
 x=p**n*(1+(-1)**n)+(p*p*q)**n
 if n%2:assert x==(p*p*q)**n
 else:
  assert x==p**n*2+(p*p*q)**n
  if n>=2:assert val(x,p)==n
# quadratic double-root squareclasses: any ratio valuation-zero has square unit.
sq=0
for p in (2,3,5,7):
 m=p**3
 squares={a*a%m for a in range(1,m)if a%p}
 for i in range(1,24):
  for j in range(1,24):
   if i-j+2*(val(i,p)-val(j,p))==0:
    q=ppow(p,i-j)*F(i*i,j*j)
    assert val(q,p)==0 and mod(q,m)in squares;sq+=1
 assert len(squares)<m-m//p
print("PASS shell identities",cnt,"negative gaps",neg,"quadratic descent",quad,"mixed transfer",mixed,"squareclass",sq,"explicit missing units",sorted(S))
