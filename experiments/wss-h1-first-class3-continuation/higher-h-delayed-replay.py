from module import module
from math import comb
from random import Random
from functools import lru_cache
rng=Random(1866)
count=dict(panels=0,bracket=0,jacobi=0,alpha=0,assoc=0,power=0,top=0,literal=0)
def setup(p,n,BB,r0,prior=None,k5=0,trial=False,t=2,schoice=None,extras=None,trialdef=False,Aval=None,fail=None,h=3,kchi=0):
 q=p-1;rho=t*q+h+1;L=(n+q-1)//q;mod=p**L;M=p**(t+1)
 P=[comb(p,i+1)//p if i<q else 0 for i in range(n)];inv=[1]+[0]*(n-1)
 for i in range(1,n):inv[i]=-sum(P[j]*inv[i-j] for j in range(1,i+1))
 F=[0 if i<q else -inv[i-q] for i in range(n)]
 def red(v):
  c=(list(v)+[0]*n)[:n]
  for i in range(n):
   a,c[i]=divmod(c[i],p)
   if a:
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
 zero=red([0]);b=red([1]);pi=red([0,1]);beta=add(b,pi);basis=[pow_(pi,i) for i in range(n)];z=basis[-1];w=basis[rho]
 r=r0%p;g=red([comb(r,i+1) if i<r else 0 for i in range(n)]);spi=mul(pi,g);sp=[pow_(spi,i) for i in range(n)]
 @lru_cache(None)
 def sig(v):return red([sum(v[j]*sp[j][i] for j in range(n)) for i in range(n)])
 def gs(v):return mul(g,sig(v))
 @lru_cache(None)
 def bp(v,i=1):return mul(pow_(beta,i),v)
 def proj(v,l):
  a=zero
  for _ in range(q):pass
  rU=next(i for i in range(r,mod,p) if pow(i,q,mod)==1)
  for i in range(q):a=add(a,sm(pow(rU,-l*i,mod),v));v=gs(v)
  return sm(pow(q,-1,mod),a)
 offset=(h-1)//2*p;f0=sum(BB[0,h][1+offset+i] for i in range(p))%p
 lam=pow(f0,-1,p)
 images=[zero]
 for a in range(3,q,2):
  val=sm(lam,proj(w,h+2)) if a==h+2 else sm(kchi,proj(basis[rho+q-h-3],q-1)) if a==q-1 else zero
  if a==q-1 and extras:
   for idx,dig in extras.items():
    if idx<n:val=add(val,sm(dig,proj(basis[idx],q-1)))
  images += [bp(val,i) for i in range(p)]
 BM={}
 for i in range(q):
  for j in range(q):
   BM[i,j]=red([sum(BB[i,j][l]*images[l][v] for l in range(len(images))) for v in range(n)])
 phi=[comb(p,i+1) for i in range(q+1)]
 @lru_cache(None)
 def co(v):
  x=list(v)
  for i in range(n-1,q-1,-1):
   a=x[i]%M
   for j in range(q):x[i-q+j]=(x[i-q+j]-a*phi[j])%M
  return [a%M for a in x[:q]]
 @lru_cache(None)
 def raw(x,y):
  a,c=co(x),co(y)
  return red([sum(a[i]*c[j]*BM[i,j][v] for i in range(q) for j in range(q)) for v in range(n)])
 br=raw
 if prior:
  for x in basis[:q]:
   for y in basis[:q]:assert br(x,y)[:-1]==prior['br'](x[:-1],y[:-1])
 @lru_cache(None)
 def cp(x,y):
  v=br(x,y)
  return add(add(add(x,y),sm(pow(2,-1,mod),v)),sm(pow(12,-1,mod),sub(br(x,v),br(y,v))))
 for i in range(q):
  for j in range(q):
   x,y=basis[i],basis[j]
   assert br(bp(x),bp(y))==bp(br(x,y)) and br(x,y)==sm(-1,br(y,x))
   count['bracket']+=1
 if trial:return br(b,basis[q-1])[(t+1)*q]
 assert all(br(x,w)==zero for x in basis[:q])
 for i in range(q):
  for j in range(q):
   for k in range(q):
    x,y,z0=basis[i],basis[j],basis[k]
    assert add(add(br(x,br(y,z0)),br(y,br(z0,x))),br(z0,br(x,y)))==zero
    count['jacobi']+=1
 @lru_cache(None)
 def pref(j):
  v=zero
  for i in range(j):v=cp(v,bp(b,i))
  return v
 assert pref(p)==zero
 G=pref(r)
 @lru_cache(None)
 def tau(v):return mul(G,sig(v))
 for x in basis[:q]:
  for y in basis[:q]:assert br(tau(x),tau(y))==tau(br(x,y))
 for x in basis:
  y=x
  for _ in range(q):y=tau(y)
  assert y==x
 y=b
 for i in range(n):
  assert y[i]==1 and not any(y[:i]);count['literal']+=1
  if i==n-1:assert y==z
  y=cp(bp(y),sm(-1,y))
 assert y==zero
 @lru_cache(None)
 def U(v):return cp(cp(b,bp(v)),sm(-1,b))
 @lru_cache(None)
 def make(a):
  cols=[a]
  for i in range(1,n):cols.append(sub(U(cols[-1]),cols[-1]))
  assert sub(U(cols[-1]),cols[-1])==zero
  v=zero;x=a
  for i in range(p):v=add(v,x);x=U(x)
  assert v==zero
  def ac(x):return red([sum(x[j]*cols[j][i] for j in range(n)) for i in range(n)])
  return ac
 def conjugate(a):
  ac=make(a);x=b
  for _ in range(q-1):x=tau(x)
  return tau(ac(x))
 if prior:a=red(list(prior['ab']))
 else:a=sm(1+(-1)**t*p**t if Aval is None else Aval,b)
 v=a;av=zero
 for _ in range(q):av=add(av,v);v=conjugate(v)
 a=sm(pow(q,-1,mod),av);ac=make(a)
 for x in basis:
  assert ac(bp(x))==U(ac(x)) and tau(ac(x))==ac(tau(x))
  if prior:assert ac(x)[:-1]==prior['ac'](x[:-1])
  count['alpha']+=1
 if fail=='lie':
  D=sub(br(ac(b),ac(basis[h])),ac(br(b,basis[h])))
  assert D!=zero and not any(D[:-1]);print('terminal Lie defect',p,t,n,D[-1],flush=True);return
 for x in basis[:q]:
  for y in basis[:q]:assert br(ac(x),ac(y))==ac(br(x,y))
 if trialdef:
  v=red([-p]);assert v[0]==0
  B1=tuple(v[1:]+(0,));assert mul(pi,B1)==v
  d=sub(ac(B1),B1);assert not any(d[:-1]);return d[-1]
 def np(x,y):return cp(x[0],bp(y[0],x[1])),(x[1]+y[1])%p
 def an(x):return np((ac(x[0]),0),(pref(x[1]),x[1]))
 def tn(x):return tau(x[0]),x[1]*r%p
 for _ in range(12):
  x,y,z0=[(tuple(rng.randrange(p) for _ in range(n)),rng.randrange(p)) for _ in range(3)]
  assert np(np(x,y),z0)==np(x,np(y,z0))
  assert an(np(x,y))==np(an(x),an(y))
  assert tn(np(x,y))==np(tn(x),tn(y)) and tn(an(x))==an(tn(x));count['assoc']+=1
 # binary composition of automorphisms N from linear map on C and y-prefix.
 def ev(cols,x):return red([sum(x[j]*cols[j][i] for j in range(n)) for i in range(n)])
 def compose(X,Y):
  L,v=X;M,u=Y
  return [ev(L,x) for x in M],cp(ev(L,u),v)
 def apow(m):
  x=([ac(v) for v in basis],b);v=(basis,zero)
  while m:
   if m%2:v=compose(x,v)
   x=compose(x,x);m//=2
  return v
 s=t+2 if schoice is None else schoice
 L,v=apow(p**s)
 def iy(B):return cp(B,bp(sm(-1,B)))
 B=zero
 for i in range(n-1):
  r0=(iy(B)[i+1]-v[i+1])%p
  B=add(B,sm(r0,basis[i]))
 assert iy(B)==v and all(cp(cp(B,x),sm(-1,B))==y for x,y in zip(basis,L))
 W=zero;v0=B
 for _ in range(q):W=add(W,v0);v0=tau(v0)
 B=sm(pow(q,-1,mod),W)
 assert iy(B)==v and tau(B)==B
 if fail=='fix':
  d=sub(ac(B),B);assert d!=zero and not any(d[:-1]);print('terminal carry defect',p,t,n,d[-1],flush=True);return
 assert ac(B)==B
 Bs=[add(B,sm(c,z)) for c in range(p)] if n%q==0 else [B]
 assert all(tau(x)==x and ac(x)==x and iy(x)==v for x in Bs)
 if prior:assert all(x[:-1] in prior['Bs'] for x in Bs)
 print('class2',p,t,n,'Bval',next((i for i,x in enumerate(B) if x),n),'Bopts',len(Bs),flush=True)
 count['power']+=1
 if prior:count['top']+=1
 count['panels']+=1
 return dict(br=br,G=G,ab=a,ac=ac,s=s,Bs=Bs)
for p,t,h,s0,mode in [(7,2,3,1,'lie'),(11,2,3,1,None)]:
 q=p-1;r,BB,norm=module(p,p**(t+1));n0=(t+1)*q+h+1;extra={}
 E=pow(2,-1,p) if mode else 1;Aval=1+(-1)**t*E*p**t
 kw=dict(h=h,t=t,schoice=s0,Aval=Aval,extras=extra)
 if h<q-3:
  c0=setup(p,n0,BB,r,trial=True,kchi=0,**kw);c1=setup(p,n0,BB,r,trial=True,kchi=1,**kw)
  kc=(E-c0)*pow((c1-c0)%p,-1,p)%p
 else:kc=0
 kw['kchi']=kc
 cur=setup(p,n0,BB,r,**kw);tests={l*q-1 for l in range(t+2,2*t-s0+2)}
 for n in range(n0+1,2*t*q+h+3):
  if n in tests:
   vals=[];js=[]
   for d in (0,1):
    extra[n-1]=d;tmp=setup(p,n,BB,r,cur,**kw)
    js.append(tmp['br']((1,)+(0,)*(n-1),(0,)*(q-3)+(1,)+(0,)*(n-q+2))[-1])
    vals.append(setup(p,n+1,BB,r,tmp,trialdef=True,**kw))
   assert (vals[1]-vals[0]-(q//2)*(js[1]-js[0]))%p==0 and (js[1]-js[0])%p
   extra[n-1]=-vals[0]*pow((vals[1]-vals[0])%p,-1,p)%p
   print('higher h reduced test',p,t,h,s0,n+1,vals,js,extra,flush=True)
  cur=setup(p,n,BB,r,cur,fail=mode if n==2*t*q+h+2 else None,**kw)
 print('actual higher delayed',p,t,h,s0,mode,flush=True)
print('PASS',count)
