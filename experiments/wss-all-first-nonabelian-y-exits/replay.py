from math import comb
from random import Random
rng=Random(1813)
counts=dict(panels=0,pairings=0,tame=0,relations=0,scalar=0,power=0,assoc=0)
def setup(p,h,t):
 q=p-1;n=t*q+h+2;L=(n+q-1)//q
 P=[comb(p,i+1)//p if i<q else 0 for i in range(n)]
 inv=[1]+[0]*(n-1)
 for i in range(1,n):inv[i]=-sum(P[j]*inv[i-j] for j in range(1,i+1))
 F=[0 if i<q else -inv[i-q] for i in range(n)]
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
 zero=red([0]);b=red([1]);pi=red([0,1]);w=red([0]*(n-1)+[1]);beta=add(b,pi)
 basis=[pow_(pi,i) for i in range(n)]
 r=next(i for i in range(2,p) if len({pow(i,j,p) for j in range(q)})==q)
 g=red([comb(r,i+1) if i<r else 0 for i in range(n)])
 spi=mul(pi,g);cols=[mul(g,pow_(spi,i)) for i in range(n)]
 def sigma(v):return red([sum(v[j]*cols[j][i] for j in range(q)) for i in range(n)])
 def bp(v,i=1):return mul(pow_(beta,i),v)
 # Actual eigenbasis of the truncated pairing quotient V.
 e0=zero;x=b
 for i in range(q):
  e0=add(e0,sm(pow(r,-i,p),x));x=sigma(x)
 e0=sm(pow(q,-1,p),e0)
 D=red([0]+[((-1)**(i+1))*pow(i,-1,p) for i in range(1,q)])
 es=[mul(e0,pow_(D,i)) for i in range(q)]
 assert all(e[i]==1 and all(e[j]==0 for j in range(i)) for i,e in enumerate(es))
 def eco(v):
  v=list(v[:q]);a=[]
  for i,e in enumerate(es):
   a.append(v[i])
   for j in range(i,q):v[j]=(v[j]-a[-1]*e[j])%p
  return a
 for i,e in enumerate(es):
  assert sigma(e)[:q]==sm(pow(r,i+1,p),e)[:q]
  counts['tame']+=1
 for amp in [1,p-1]:
  def br(x,y):
   a,c=eco(x),eco(y)
   return amp*sum((-1)**i*a[i]*c[h-i] for i in range(h+1))%p
  def cp(x,y):return add(add(x,y),sm(br(x,y)*pow(2,-1,p),w))
  for x in basis[:q]:
   for y in basis[:q]:
    assert br(bp(x),bp(y))==br(x,y)
    assert br(sigma(x),sigma(y))==pow(r,n,p)*br(x,y)%p
    counts['pairings']+=1
  def npref(j):
   a=zero
   for i in range(j):a=cp(a,bp(b,i))
   return a
  assert npref(p)==zero
  kappa=red([a-b for a,b in zip(npref(r),g)])[-1]
  assert npref(r)==add(g,sm(kappa,w))
  def tau(v):return add(red([sum(v[j]*cols[j][i] for j in range(n)) for i in range(n)]),sm(kappa*v[0],w))
  def nprod(x,y):return cp(x[0],bp(y[0],x[1])),(x[1]+y[1])%p
  def taun(x):return nprod((tau(x[0]),0),(zero,x[1]*r%p))
  fcoeff=[0]+[br(b,bp(basis[i-1])) for i in range(1,q)]
  assert not any(fcoeff[h+2:])
  for s in [1,2,3]:
   H=max(1,(n+1+q-1)//q-s)
   for A in sorted({1,1+p**H if H<L else 1,1+(p**(L-H)-1)*p**H}):
    def amake(f0):
     def f(v):return (f0*v[0]+sum(fcoeff[i]*v[i] for i in range(1,q)))%p
     def ac(v):return add(sm(A,v),sm(f(v),w))
     return ac,f
    fs=[]
    for f0 in range(p):
     ac,f=amake(f0)
     if tau(ac(b))==ac(tau(b)):fs.append(f0)
    assert len(fs)==1
    ac,f=amake(fs[0]);counts['scalar']+=1
    def an(x):return nprod((ac(x[0]),0),(npref(x[1]),x[1]))
    for v in basis:
     assert ac(bp(v))==add(bp(ac(v)),sm(br(b,bp(ac(v))),w))
     assert tau(ac(v))==ac(tau(v))
     counts['relations']+=2
    m=p**s;mod=p**L
    def ps(k):
     if not k:return 1,0
     a,N=ps(k//2);a2=a*a%mod;N=N*(1+a)%mod
     if k%2:return a2*A%mod,(N+a2)%mod
     return a2,N
    Am,N=ps(m);rhs=sm(-N,b);assert rhs[0]==0
    B=tuple(rhs[1:])+(0,);Bs=zero;v=B
    for _ in range(q):Bs=add(Bs,v);v=tau(v)
    B=sm(pow(q,-1,mod),Bs)
    assert mul(pi,B)==rhs and tau(B)==B and ac(B)==B
    assert f(B)==0 and all(br(B,x)==0 for x in basis[:q]) and Am==1
    assert nprod(nprod((B,0),(zero,1)),(sm(-1,B),0))==(sm(N,b),1)
    counts['power']+=1
    # small original power iteration
    if s==1:
     x=(zero,1)
     for _ in range(m):x=an(x)
     assert x==(sm(N,b),1)
    for _ in range(2):
     x,y,z=[(tuple(rng.randrange(p) for _ in range(n)),rng.randrange(p)) for _ in range(3)]
     assert nprod(nprod(x,y),z)==nprod(x,nprod(y,z))
     assert an(nprod(x,y))==nprod(an(x),an(y))
     assert taun(nprod(x,y))==nprod(taun(x),taun(y))
     counts['assoc']+=1
  counts['panels']+=1
for p in [7,11,13]:
 for h in range(1,p-3,2):
  for t in [1,2]:setup(p,h,t)
print('PASS',counts)
