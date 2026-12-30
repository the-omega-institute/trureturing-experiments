from math import comb
from itertools import product
from random import Random
rng=Random(1814)
count=dict(panels=0,relations=0,assoc=0,normal=0,tame=0)
def setup(p):
 q=p-1;n=q+3
 P=[comb(p,i+1)//p if i<q else 0 for i in range(n)]
 J=[1]+[0]*(n-1)
 for i in range(1,n):J[i]=-sum(P[j]*J[i-j] for j in range(1,i+1))
 F=[0 if i<q else -J[i-q] for i in range(n)]
 def red(v):
  c=(list(v)+[0]*n)[:n]
  for i in range(n):
   a,c[i]=divmod(c[i],p)
   for j in range(q,n-i):c[i+j]+=a*F[j]
  return tuple(c)
 def add(x,y):return red([a+b for a,b in zip(x,y)])
 def sm(a,x):return red([a*b for b in x])
 def mul(x,y):return red([sum(x[j]*y[i-j] for j in range(i+1)) for i in range(n)])
 def pow_(x,k):
  a=red([1])
  while k:
   if k%2:a=mul(a,x)
   x=mul(x,x);k//=2
  return a
 zero=red([0]);b=red([1]);pi=red([0,1]);z=red([0]*(n-1)+[1]);beta=add(b,pi)
 basis=[pow_(pi,i) for i in range(n)]
 r=next(i for i in range(2,p) if len({pow(i,j,p) for j in range(q)})==q)
 g=red([comb(r,i+1) if i<r else 0 for i in range(n)])
 spi=mul(pi,g)
 cols=[mul(g,pow_(spi,i)) for i in range(n)]
 def lin(v,cols):return red([sum(v[j]*cols[j][i] for j in range(n)) for i in range(n)])
 for amp in range(p):
  def br(x,y):return amp*(x[0]*y[1]-x[1]*y[0])%p
  def cp(x,y):return add(add(x,y),sm(br(x,y)*pow(2,-1,p),z))
  def bp(x,j=1):return mul(pow_(beta,j),x)
  def npref(j):
   a=zero
   for i in range(j):a=cp(a,bp(b,i))
   return a
  assert npref(p)==zero
  kappa=amp*r*(r*r-1)*pow(12,-1,p)%p
  def tau(x):return add(lin(x,cols),sm(kappa*x[0],z))
  assert tau(b)==npref(r)
  def nprod(x,y):
   return cp(x[0],bp(y[0],x[1])),(x[1]+y[1])%p
  def npow(x,k):
   a=(zero,0)
   for _ in range(k):a=nprod(a,x)
   return a
  def taun(x):return nprod((tau(x[0]),0),(zero,x[1]*r%p))
  for x in basis:
   assert tau(bp(x))==bp(tau(x),r)
   for y in basis:assert tau(cp(x,y))==cp(tau(x),tau(y))
   count['tame']+=1
  for A in range(1,p*p,p):
   def amake(f0):
    def f(x):return (f0*x[0]+amp*(x[1]+x[2]))%p
    def ac(x):return add(sm(A,x),sm(f(x),z))
    return ac,f
   fs=[]
   for f0 in range(p):
    ac,f=amake(f0)
    if all(tau(ac(x))==ac(tau(x)) for x in basis):fs.append(f0)
   assert len(fs)==1
   ac,f=amake(fs[0]);count['normal']+=1
   def an(x):return nprod((ac(x[0]),0),(npref(x[1]),x[1]))
   for x in basis:
    assert ac(bp(x))==add(bp(ac(x)),sm(br(b,bp(ac(x))),z))
    assert taun(an((x,0)))==an(taun((x,0)))
    count['relations']+=2
   assert taun(an((zero,1)))==an(taun((zero,1)))
   # Actual x power for a=2,3: solve pi B=-N_A and average.
   for s in [1,2]:
    m=p**s
    # N(A) modulo integer exponent p^2; direct scalar sum.
    norm=sum(pow(A,i,p*p) for i in range(m))%(p*p)
    rhs=sm(-norm,b)
    assert rhs[0]==0
    B=tuple(rhs[1:])+(0,)
    Bs=zero;v=B
    for _ in range(q):Bs=add(Bs,v);v=tau(v)
    B=sm(pow(q,-1,p*p),Bs)
    assert mul(pi,B)==rhs and tau(B)==B and ac(B)==B
    assert f(B)==0 and all(br(B,x)==0 for x in basis)
    assert pow(A,m,p*p)==1
    # Direct alpha iteration on y with actual C group product.
    x=(zero,1)
    for _ in range(m):x=an(x)
    assert x==(sm(norm,b),1)
    assert x==nprod(nprod((B,0),(zero,1)),(sm(-1,B),0))
    count['panels']+=1
   for _ in range(2):
    xs=[(tuple(rng.randrange(p) for _ in range(n)),rng.randrange(p)) for _ in range(3)]
    x,y,z0=xs
    assert nprod(nprod(x,y),z0)==nprod(x,nprod(y,z0))
    assert an(nprod(x,y))==nprod(an(x),an(y))
    assert taun(nprod(x,y))==nprod(taun(x),taun(y))
    count['assoc']+=1
for p in [7,11,13]:setup(p)
print('PASS',count)
