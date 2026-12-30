from module import module
from math import comb
from random import Random
rng=Random(1865)
C=dict(panels=0,pair=0,normal=0,power=0,relations=0,assoc=0,bracket_maps=0,propagated=0)
def setup(p,h,t,k,MB,vals,expected=None):
 q=p-1;n=t*q+h+2+k;L=(n+q-1)//q;rho=n-k-1
 r,BB,norm=MB
 P=[comb(p,i+1)//p if i<q else 0 for i in range(n)]; inv=[1]+[0]*(n-1)
 for i in range(1,n):inv[i]=-sum(P[j]*inv[i-j] for j in range(1,i+1))
 FF=[0 if i<q else -inv[i-q] for i in range(n)]
 def red(v):
  c=(list(v)+[0]*n)[:n]
  for i in range(n):
   a,c[i]=divmod(c[i],p)
   if a:
    for j in range(q,n-i):c[i+j]+=a*FF[j]
  return tuple(c)
 def add(x,y):return red([a+b for a,b in zip(x,y)])
 def sm(a,x):return red([a*b for b in x])
 def sub(x,y):return add(x,sm(-1,y))
 def mul(x,y):return red([sum(x[j]*y[i-j] for j in range(i+1)) for i in range(n)])
 def pow_(x,k):
  a=red([1])
  while k:
   if k%2:a=mul(a,x)
   x=mul(x,x);k//=2
  return a
 zero=red([0]);b=red([1]);pi=red([0,1]);beta=add(b,pi);basis=[pow_(pi,i) for i in range(n)];z=basis[-1]
 r=next(i for i in range(r,p*p,p) if pow(i,q,p*p)==1)
 g=red([comb(r,i+1) if i<r else 0 for i in range(n)]);spi=mul(pi,g);sp=[pow_(spi,i) for i in range(n)]
 def sig(v):return red([sum(v[j]*sp[j][i] for j in range(n)) for i in range(n)])
 def gs(v):return mul(g,sig(v))
 def bp(v,i=1):return mul(pow_(beta,i),v)
 def proj(v,l):
  a=zero
  for i in range(q):a=add(a,sm(pow(r,-l*i,p),v));v=gs(v)
  return sm(pow(q,-1,p),a)
 images=[zero]
 for a in range(3,q,2):
  l=(a-(h+2))%q
  w=sm(vals[a],proj(basis[rho+l],a)) if l<=k else zero
  images += [bp(w,i) for i in range(p)]
 assert sum(norm[j]*images[j][-1] for j in range(len(norm)))%p==0
 bm={}
 for i in range(q):
  for j in range(q):
   bm[i,j]=red([sum(BB[i,j][l]*images[l][v] for l in range(len(images))) for v in range(n)])
   assert not any(bm[i,j][:min(n,i+j+2)])
   C['bracket_maps']+=1
 def br(x,y):return red([sum(x[i]*y[j]*bm[i,j][v] for i in range(q) for j in range(q)) for v in range(n)])
 def cp(x,y):return add(add(x,y),sm(pow(2,-1,p),br(x,y)))
 for i in range(q):
  for j in range(q):
   x,y=basis[i],basis[j]
   assert br(bp(x),bp(y))==bp(br(x,y))
   assert br(gs(x),gs(y))==gs(br(x,y));C['pair']+=1
 def pref(j):
  v=zero
  for i in range(j if j==p else j%p):v=cp(v,bp(b,i))
  return v
 assert pref(p)==zero
 G=pref(r);assert not any(sub(G,g)[:rho])
 def tau(v):return mul(G,sig(v))
 def Fcols(v):
  out=[v]
  for i in range(q):out.append(add(mul(pi,out[-1]),br(b,bp(basis[i]))))
  assert out[-1]==zero
  return out[:-1]
 def amake(A,v):
  cols=Fcols(v)
  def f(x):return red([sum(x[j]*cols[j][i] for j in range(q)) for i in range(n)])
  def ac(x):return add(sm(A,x),f(x))
  return ac,f
 def conjugate(v):
  ac,f=amake(1,v);x=b
  for _ in range(q-1):x=tau(x)
  return sub(tau(ac(x)),b)
 v=zero;av=zero
 for _ in range(q):av=add(av,v);v=conjugate(v)
 v=sm(pow(q,-1,p),av)
 ac,f=amake(1,v);assert tau(ac(b))==ac(tau(b));C['normal']+=1
 j=n-(t+1)*q
 if j==1:expected=-br(b,basis[q-1])[-1]%p
 else:assert 2<=j<=h+1 and br(basis[q-1],basis[j-1])[-1]==expected;C['propagated']+=1
 for s in range(1,4):
  m=p**s;mod=p**L
  if s==1:
   u=(-1)**(t+1)*expected%p;As=[1+p**t*u+l*p**(t+1) for l in [0,1,p-1]]
  else:
   H=max(1,L-s);As=[1,1+(p**(L-H)-1)*p**H]
  for A in set(As):
   ac,f=amake(A,v)
   def ps(k):
    if not k:return 1,0
    a,N=ps(k//2);a2=a*a%mod;N=N*(1+a)%mod
    return (a2*A%mod,(N+a2)%mod) if k%2 else (a2,N)
   Am,N=ps(m);rhs=sm(-N,b);B=tuple(rhs[1:])+(0,);Bs=zero;x=B
   for _ in range(q):Bs=add(Bs,x);x=tau(x)
   B=sm(pow(q,-1,mod),Bs)
   assert mul(pi,B)==rhs and tau(B)==B and ac(B)==B and br(B,bp(B))==zero
   for x in basis:
    assert ac(bp(x))==add(bp(ac(x)),br(b,bp(ac(x))))
    assert tau(ac(x))==ac(tau(x))
    assert sm(Am,x)==add(x,br(B,x));C['relations']+=3
   C['power']+=1
   for S in ([zero,z] if j==1 else [zero]):
    def np(x,y):
     i=x[1]+y[1];return add(cp(x[0],bp(y[0],x[1])),sm(i//p,S)),i%p
    def tn(x):
     i=x[1]*r;return add(tau(x[0]),sm(i//p,S)),i%p
    def an(x):return np((ac(x[0]),0),(pref(x[1]),x[1]))
    x,y,z0=[(tuple(rng.randrange(p) for _ in range(n)),rng.randrange(p)) for _ in range(3)]
    assert np(np(x,y),z0)==np(x,np(y,z0))
    assert an(np(x,y))==np(an(x),an(y))
    assert tn(np(x,y))==np(tn(x),tn(y));C['assoc']+=1
 C['panels']+=1
 return expected
for p in [7,11]:
 MB=module(p);q=p-1
 for h in range(1,q-2,2):
  aa=h+2;block=(aa-3)//2
  f=sum(MB[1][0,h][1+block*p+i] for i in range(p))%p
  assert f
  for t in [1,2]:
   vals={a:rng.randrange(p) for a in range(3,q,2)};vals[aa]=pow(f,-1,p)
   S=setup(p,h,t,q-1-h,MB,vals)
   for k in range(q-h,q):setup(p,h,t,k,MB,vals,S)
print('PASS',C)
