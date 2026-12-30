from math import comb
from random import Random
rng=Random(1813)
C=dict(panels=0,pair=0,normal=0,power=0,special=0,relations=0,assoc=0)
def setup(p,h,t):
 q=p-1;n=t*q+h+3;L=(n+q-1)//q
 P=[comb(p,i+1)//p if i<q else 0 for i in range(n)]; inv=[1]+[0]*(n-1)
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
 def sub(x,y):return add(x,sm(-1,y))
 def mul(x,y):return red([sum(x[j]*y[i-j] for j in range(i+1)) for i in range(n)])
 def pow_(x,k):
  a=red([1])
  while k:
   if k%2:a=mul(a,x)
   x=mul(x,x);k//=2
  return a
 zero=red([0]);b=red([1]);pi=red([0,1]);beta=add(b,pi);basis=[pow_(pi,i) for i in range(n)]
 w,z=basis[-2:]
 r=next(i for i in range(2,p) if len({pow(i,j,p) for j in range(q)})==q)
 g=red([comb(r,i+1) if i<r else 0 for i in range(n)]);spi=mul(pi,g);sp=[pow_(spi,i) for i in range(n)]
 def sig(v):return red([sum(v[j]*sp[j][i] for j in range(n)) for i in range(n)])
 def gs(v):return mul(g,sig(v))
 def bp(v,i=1):return mul(pow_(beta,i),v)
 def project(v,k):
  a=zero
  for i in range(q):
   a=add(a,sm(pow(r,-k*i,p),v));v=gs(v)
  return sm(pow(q,-1,p),a)
 e0=project(b,1);we=project(w,n-1);assert mul(pi,we)==z
 D=red([0]+[((-1)**(i+1))*pow(i,-1,p) for i in range(1,q)])
 es=[mul(e0,pow_(D,i)) for i in range(q)]
 def eco(v):
  v=list(v[:q]);a=[]
  for i,e in enumerate(es):
   a.append(v[i])
   for j in range(i,q):v[j]=(v[j]-a[-1]*e[j])%p
  return a
 for J in [1,p-1]:
  K=(h+1)*J*pow(2,-1,p)%p
  def br(x,y):
   a,c=eco(x),eco(y)
   W=J*sum((-1)**i*a[i]*c[h-i] for i in range(h+1))%p
   Z=sum((-1)**i*(K-i*J)*a[i]*c[h+1-i] for i in range(h+2))%p
   return add(sm(W,we),sm(Z,z))
  def cp(x,y):return add(add(x,y),sm(pow(2,-1,p),br(x,y)))
  for x in basis[:q]:
   for y in basis[:q]:
    assert br(bp(x),bp(y))==bp(br(x,y))
    assert br(gs(x),gs(y))==gs(br(x,y));C['pair']+=1
  def pref(j):
   a=zero
   for i in range(j):a=cp(a,bp(b,i))
   return a
  assert pref(p)==zero
  G=pref(r);defect=sub(G,g)
  assert not any(defect[:-2])
  def tau(v):return mul(G,sig(v))
  def np(x,y):return cp(x[0],bp(y[0],x[1])),(x[1]+y[1])%p
  def tn(x):return tau(x[0]),x[1]*r%p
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
  # solve unique f(b) by a 2x2 affine relation in W.
  def err(v):
   ac,f=amake(1,v)
   return sub(tau(ac(b)),ac(tau(b)))
  E=err(zero);Ew=sub(err(we),E);Ez=sub(err(z),E)
  sol=[(i,j) for i in range(p) for j in range(p) if add(E,add(sm(i,Ew),sm(j,Ez)))==zero]
  assert len(sol)==1
  v=add(sm(sol[0][0],we),sm(sol[0][1],z));C['normal']+=1
  assert Fcols(v)[h+2]==sm((h+3)*J*pow(2,-1,p),z)
  for s in range(1,4):
   H=max(1,L-s);mod=p**L;m=p**s
   # test all top digits among prior A's, with remaining digits 0 or maximal.
   As=set(1+i*p**H for i in range(min(p,p**(L-H))))
   if L-H>1:As|={1+(p**(L-H)-1)*p**H}
   for A in sorted(As):
    ac,f=amake(A,v)
    def an(x):return np((ac(x[0]),0),(pref(x[1]),x[1]))
    for x in basis:
     assert ac(bp(x))==add(bp(ac(x)),br(b,bp(ac(x))))
     assert tau(ac(x))==ac(tau(x));C['relations']+=2
    def ps(k):
     if not k:return 1,0
     a,N=ps(k//2);a2=a*a%mod;N=N*(1+a)%mod
     return (a2*A%mod,(N+a2)%mod) if k%2 else (a2,N)
    Am,N=ps(m);assert Am==1
    rhs=sm(-N,b);B=tuple(rhs[1:])+(0,);Bs=zero;u=B
    for _ in range(q):Bs=add(Bs,u);u=tau(u)
    B=sm(pow(q,-1,mod),Bs)
    assert mul(pi,B)==rhs and tau(B)==B and all(br(B,x)==zero for x in basis[:q])
    good=ac(B)==B
    if h==q-3 and s==1:
     expect=((A-1)//p**t)%p==((-1)**(t+1)*q*J*pow(2,-1,p))%p
     C['special']+=1
    else:expect=(A-1)%p**max(1,(n+q)//q-s)==0
    assert good==expect,(p,h,t,s,A,J,good,expect)
    C['power']+=1
    if s==1:
     x=(zero,1)
     for _ in range(p):x=an(x)
     assert x==(sm(N,b),1)
    for _ in range(1):
     x,y,z0=[(tuple(rng.randrange(p) for _ in range(n)),rng.randrange(p)) for _ in range(3)]
     assert np(np(x,y),z0)==np(x,np(y,z0))
     assert an(np(x,y))==np(an(x),an(y))
     assert tn(np(x,y))==np(tn(x),tn(y))
     C['assoc']+=1
  C['panels']+=1
for p in [7,11]:
 for h in range(1,p-3,2):
  for t in [1,2]:setup(p,h,t)
print('PASS',C)
