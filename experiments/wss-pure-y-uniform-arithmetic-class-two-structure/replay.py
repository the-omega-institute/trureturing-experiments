from math import comb
from random import Random
rng=Random(1822)
C=dict(panels=0,pair=0,normal=0,power=0,boundary=0,relations=0,assoc=0,alternation=0,seed=0,scalar_identity=0,twist=0,after_chi=0)
def setup(p,h,t,k):
 q=p-1;n=t*q+h+2+k;L=(n+q-1)//q;kap=q-2-h
 Ks=[1]
 for ell in range(1,k+1):
  j=h+ell
  if ell==kap+2:K=0
  elif ell%2:K=-sum((-1)**(j-a)*comb(j,a)*Ks[ell-a] for a in range(1,ell+1))*pow(2,-1,p)%p
  elif ell==kap+1:K=-sum(Ks)%p
  else:K=rng.randrange(p)
  Ks.append(K)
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
 zero=red([0]);b=red([1]);pi=red([0,1]);beta=add(b,pi);basis=[pow_(pi,i) for i in range(n)]
 w=basis[n-k-1];z=basis[-1]
 r0=next(i for i in range(2,p) if len({pow(i,j,p) for j in range(q)})==q)
 r=next(i for i in range(r0,p*p,p) if pow(i,q,p*p)==1)
 g=red([comb(r,i+1) if i<r else 0 for i in range(n)]);spi=mul(pi,g);sp=[pow_(spi,i) for i in range(n)]
 def sig(v):return red([sum(v[j]*sp[j][i] for j in range(n)) for i in range(n)])
 def gs(v):return mul(g,sig(v))
 def bp(v,i=1):return mul(pow_(beta,i),v)
 def project(v,l):
  a=zero
  for i in range(q):
   a=add(a,sm(pow(r,-l*i,p),v));v=gs(v)
  return sm(pow(q,-1,p),a)
 e0=project(b,1);w0=project(w,h+2)
 D=red([0]+[((-1)**(i+1))*pow(i,-1,p) for i in range(1,q)])
 es=[mul(e0,pow_(D,i)) for i in range(q)];ws=[mul(w0,pow_(D,i)) for i in range(k+1)]
 assert ws[-1]==z
 def eco(v):
  v=list(v[:q]);a=[]
  for i,e in enumerate(es):
   a.append(v[i])
   for j in range(i,q):v[j]=(v[j]-a[-1]*e[j])%p
  return a
 BB={}
 for i in range(q):
  for j in range(q):
   ell=i+j-h
   BB[i,j]=(ell,sum((-1)**(i-a)*comb(i,a)*Ks[ell-a] for a in range(min(i,ell)+1))%p) if 0<=ell<=k else (0,0)
 for i in range(q):
  for j in range(q):assert BB[i,j][1]==-BB[j,i][1]%p;C['alternation']+=1
 def br(x,y):
  a,c=eco(x),eco(y);vs=[0]*(k+1)
  for i in range(q):
   for j in range(q):
    ell,v=BB[i,j];vs[ell]+=v*a[i]*c[j]
  return red([sum(vs[j]*ws[j][i] for j in range(k+1)) for i in range(n)])
 seed=[br(b,bp(b,j)) for j in range(p)]
 total=zero
 for j in range(p):
  total=add(total,seed[j])
  assert seed[(-j)%p]==sm(-1,bp(seed[j],(-j)%p))
  for i in range(p):
   assert br(bp(b,i),bp(b,j))==bp(seed[(j-i)%p],i);C['seed']+=1
 assert total==zero
 rho=n-k-1
 assert n<=rho+q*((rho+q-1)//q)
 for i in range(q):
  assert br(basis[rho],basis[i])==zero
  for j in range(q):
   assert not any(br(basis[i],basis[j])[:min(n,i+j+2)])
 def cp(x,y):return add(add(x,y),sm(pow(2,-1,p),br(x,y)))
 for i in range(q):
  x=basis[i];y=basis[(h-i)%q]
  assert br(bp(x),bp(y))==bp(br(x,y))
  assert br(gs(x),gs(y))==gs(br(x,y));C['pair']+=1
 def pref(j):
  a=zero
  for i in range(j if j==p else j%p):a=cp(a,bp(b,i))
  return a
 assert pref(p)==zero
 G=pref(r);defect=sub(G,g);assert not any(defect[:n-k-1])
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
 # affine solve for F(b) via diagonalization of tau conjugation average.
 def conjugate(v):
  ac,f=amake(1,v)
  # tau^-1(b) by repeated q-1 powers
  x=b
  for _ in range(q-1):x=tau(x)
  return sub(tau(ac(x)),b)
 v=zero;av=zero
 for _ in range(q):
  av=add(av,v);v=conjugate(v)
 v=sm(pow(q,-1,p),av)
 ac,f=amake(1,v)
 assert tau(ac(b))==ac(tau(b));C['normal']+=1
 if k<=kap and h+k+1<q:assert f(basis[h+k+1])==sm(sum(Ks),z)
 for s in range(1,4):
  m=p**s;mod=p**L
  if k>=kap+1:
   L0=L-1
   if s==1:
    u=(-1)**(t+1)*sum(Ks[:kap+1])%p;As=[1+p**t*u+j*p**L0 for j in [0,1,p-1]]
   else:
    H=max(1,L-s);As=[1,1+(p**(L-H)-1)*p**H]
  elif k==kap and s==1:
   u=(-1)**(t+1)*sum(Ks)%p;As=[1+p**t*u]
  else:
   H=max(1,(n+q)//q-s);As=[1,1+(p**(L-H)-1)*p**H]
  for A in set(As):
   ac,f=amake(A,v)
   def ps_square(a,k,mod):
     aa=a*a%mod;power=1;N=0
     for _ in range(k):N=(N+power)%mod;power=power*aa%mod
     return N
   def ps(k):
    if not k:return 1,0
    a,N=ps(k//2);a2=a*a%mod;N=N*(1+a)%mod
    return (a2*A%mod,(N+a2)%mod) if k%2 else (a2,N)
   Am,N=ps(m);rhs=sm(-N,b);B=tuple(rhs[1:])+(0,);Bs=zero;x=B
   for _ in range(q):Bs=add(Bs,x);x=tau(x)
   B=sm(pow(q,-1,mod),Bs)
   assert mul(pi,B)==rhs and tau(B)==B and ac(B)==B and br(B,bp(B))==zero
   # Exact general class-two scalar formulas for alpha^m(b) and alpha-prefix.
   M=(N*N-ps_square(A,m,mod))*pow(2*A,-1,mod)%mod
   expected_b=add(sm(Am,b),sm(pow(A,m-1,mod)*N,v))
   assert expected_b==add(b,br(B,b))
   assert add(sm(N,b),sm(M,v))==sub(sm(-1,mul(pi,B)),sm(pow(2,-1,p),br(B,bp(B))))
   C['scalar_identity']+=1
   if k==kap+2:C['after_chi']+=1
   for x in basis:
    assert ac(bp(x))==add(bp(ac(x)),br(b,bp(ac(x))))
    assert tau(ac(x))==ac(tau(x))
    assert sm(Am,x)==add(x,br(B,x));C['relations']+=3
   C['power']+=1
   if k==kap+1:
    # B reduction: exactly one of prior p top choices extends.
    assert sum(mul(pi,add(B,sm(j,basis[-2])))==rhs for j in range(p))==1
    # Newly gained scalar digit does not change N(A) in current ring.
    A0=A
    A=(A+p**(L-1))%mod
    assert ps(m)[1]==N
    A=A0
    C['boundary']+=1
   for S in ([zero,z] if k==kap+1 else [zero]):
    def np(x,y):
     j=x[1]+y[1];return add(cp(x[0],bp(y[0],x[1])),sm(j//p,S)),j%p
    def tn(x):
     j=x[1]*r;return add(tau(x[0]),sm(j//p,S)),j%p
    def an(x):return np((ac(x[0]),0),(pref(x[1]),x[1]))
    if s==1:
     x=(zero,1)
     for _ in range(p):x=an(x)
     assert x==(sm(N,b),1)
    x,y,z0=[(tuple(rng.randrange(p) for _ in range(n)),rng.randrange(p)) for _ in range(3)]
    assert np(np(x,y),z0)==np(x,np(y,z0))
    assert an(np(x,y))==np(an(x),an(y))
    assert tn(np(x,y))==np(tn(x),tn(y))
    if k==kap+1:
     oldw=basis[-2]
     assert ac(oldw)==oldw and bp(oldw)==add(oldw,z)
     assert all(br(oldw,e)==zero for e in basis[:q])
     eta=2
     y2=(cp(y[0],sm(eta,oldw)),y[1])
     xy=np(x,y);xy2=np(x,y2)
     want=cp(xy[0],add(sm(eta,oldw),sm(x[1]*eta,z)))
     assert xy2==(want,xy[1])
     C['twist']+=1
    C['assoc']+=1
 C['panels']+=1
for p in [7,11]:
 for h in range(1,p-3,2):
  for t in [1,2]:
   for k in range(p-h):setup(p,h,t,k)
print('PASS',C)
