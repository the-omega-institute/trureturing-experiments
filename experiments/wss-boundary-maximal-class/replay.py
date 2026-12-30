from itertools import product
from math import comb,factorial
import random
rng=random.Random(77713)
stats=dict(models=0,relations=0,assoc=0,tame=0,derivation=0,power=0,census=0)
def model(p,a,X,h):
 m=p**(a-1);n=p-2;N=p;w=p-1
 mods=[p]*N
 if not X:mods[0]=m
 M=m if X else p
 g=next(i for i in range(2,p)if len({pow(i,j,p)for j in range(p-1)})==p-1)
 teich=next(g+k*p for k in range(m//p) if pow(g+k*p,p-1,m)==1)
 # in X all N exponent p, Y x fixed; chars modulo p suffice.
 def red(v):return tuple(x%q for x,q in zip(v,mods))
 def b(u,v):
  t=0
  for i,j in product(range(n+1),repeat=2):
   s=i+j
   if s<=n:
    z=(-1)**i*(h[s] if X else int(s==n))
    t+=z*u[i]*v[j]
  return t%p
 def nadd(u,v):
  z=[x+y for x,y in zip(u,v)];z[w]+=b(u,v)*pow(2,-1,p)
  return red(z)
 def e(i):return tuple(int(i==j)for j in range(N))
 zero=(0,)*N
 def D(u):
  return (0,)+tuple(u[:n])+(0,)
 def act(u,k):
  # exp(kD); x coordinate retained exactly and all shifted coordinates reduced mod p.
  v=list(u);z=u
  for j in range(1,n+1):
   z=D(z);t=pow(k,j,p)*pow(factorial(j),-1,p)
   for i,x in enumerate(z):v[i]+=t*x
  return red(v)
 def mul(g,h):return (nadd(g[0],act(h[0],g[1])),(g[1]+h[1])%M)
 def inv(g):return (act(red([-x for x in g[0]]),-g[1]),-g[1]%M)
 def comm(g,h):return mul(mul(mul(g,h),inv(g)),inv(h))
 def power(g,k):
  v=(zero,0)
  while k:
   if k%2:v=mul(v,g)
   g=mul(g,g);k//=2
  return v
 def tau(G):
  u,k=G
  if X:return red([(g if i<w else g*g)*v for i,v in enumerate(u)]),k
  return red([pow(g,i if i<w else n,p)*v for i,v in enumerate(u)]),k*g%p
 # Correct x coordinate (fixed) in Y; exponent char w is n=p−2.
 for i,j in product(range(N),repeat=2):
  assert (b(D(e(i)),e(j))+b(e(i),D(e(j))))%p==0
  stats['derivation']+=1
 x=(zero,1)if X else(e(0),0);y=(e(0),0)if X else(zero,1)
 id=(zero,0)
 assert power(x,m)==power(y,p)==id
 c=comm(x,y)
 for i in range(1,n):
  c=comm(x,c) if X else comm(y,c)
 # c has weight p-1, continued same-direction commutator zero, switched top nonzero.
 assert comm(x if X else y,c)==id
 t=comm(y if X else x,c)
 assert t!=id and t[0][w]!=0 and all(z==0 for z in t[0][:w])and t[1]==0
 assert power(t,p)==id
 stats['relations']+=4
 def point():return (tuple(rng.randrange(q)for q in mods),rng.randrange(M))
 for i in range(100):
  u,v,z=point(),point(),point()
  assert mul(mul(u,v),z)==mul(u,mul(v,z))
  assert mul(u,inv(u))==mul(inv(u),u)==id
  assert tau(mul(u,v))==mul(tau(u),tau(v));stats['assoc']+=1;stats['tame']+=1
  t0=u
  for j in range(p-1):t0=tau(t0)
  assert t0==u;stats['tame']+=1
 stats['models']+=1
for p in [7,11,13,17]:
 n=p-2
 for a in [2,3,4]:
  for _ in range(5):
   h=[rng.randrange(p) if i%2 else 0 for i in range(n)]+[1]
   model(p,a,True,h);model(p,a,False,[])
  # Literal p=T^h0*unit carry in pure X at d=p (same j<p proof).
  for h0 in range(2,p):
   F=[0]*p
   if h0<p-1:F[h0]=rng.randrange(1,p)
   for j in range(h0+1,p-1):F[j]=rng.randrange(p)
   coeff=[comb(p**(a-1),j) for j in range(p)];coeff[0]-=1
   for i in range(p):
    q,c=divmod(coeff[i],p);coeff[i]=c
    for j,v in enumerate(F):
     if i+j<p:coeff[i+j]+=q*v
   assert (not any(coeff))==((a-1)*h0+1>=p or h0==p-1)
   stats['power']+=1
  E=2+max(0,p-1-max(2,(p-1+a-2)//(a-1)))
  N=p**E+p**p+p**((p+1)//2)+p**(p-1)
  if p==7:assert N==p**(2 if a==2 else 5 if a==3 else 6)+p**7+p**4+p**6
  stats['census']+=1
print('PASS',stats)
