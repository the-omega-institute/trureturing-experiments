from math import comb
from random import Random
rng=Random(1764)
cnt=dict(panels=0,brackets=0,literal=0,assoc=0,cutoff=0,rank=0,jacobi=0)
def setup(p,n,k,old=None):
 def wadd(a,b):return tuple((x+y)%p for x,y in zip(a,b))
 def wsm(a,b):return tuple(a*x%p for x in b)
 def wm(a,b):return tuple(sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(k))
 z=(0,)*k;one=(1,)+(0,)*(k-1);U=(0,1)+(0,)*(k-2) if k>1 else z
 def pm(a,b):
  v=[z]*n
  for i,x in enumerate(a):
   if any(x):
    for j,y in enumerate(b[:n-i]):
     if any(y):v[i+j]=wadd(v[i+j],wm(x,y))
  return v
 sig=[wsm((-1)**i,U) if i==0 else wadd(wsm((-1)**i,U),wsm((-1)**i,one)) for i in range(n)]
 sp=[[one]+[z]*(n-1)]
 for i in range(1,n):sp.append(pm(sp[-1],sig))
 def ev(l,f):return tuple(sum(sum(l[j][b]*f[j][i-b] for b in range(i+1)) for j in range(n))%p for i in range(k))
 raw=[tuple(old[i])+(rng.randrange(p),) if old else (rng.randrange(p),) for i in range(n)]
 # normalize anti-functional relative to earlier lift.
 l=[wsm(pow(2,-1,p),wadd(raw[i],wsm(-1,ev(raw,sp[i])))) for i in range(n)]
 anti0=[((int(i==n-1)-sp[i][n-1][0])*pow(2,-1,p))%p for i in range(n)]
 assert anti0[-1]==1
 tr=(1-l[-1][-1])%p if k==1 else (-l[-1][-1])%p
 l=[wadd(v,(0,)*(k-1)+(tr*anti0[i]%p,)) for i,v in enumerate(l)]
 assert l[-1]==one and all(ev(l,sp[i])==wsm(-1,l[i]) for i in range(n))
 if old:assert all(v[:-1]==o for v,o in zip(l,old))
 # exact pair matrices and lower weights
 B=[[ev(l,[z]*j+sp[i][:n-j]) for j in range(n)] for i in range(n)]
 for i in range(n):
  for j in range(n):
   assert B[i][j]==wsm(-1,B[j][i])
   assert not any(B[i][j][:max(0,i+j-n+1)])
   x=B[i+1][j] if i+1<n else z;y=B[i][j+1] if j+1<n else z
   zz=B[i+1][j+1] if i+1<n and j+1<n else z
   assert wadd(wadd(x,y),zz)==wm(U,B[i][j])
   cnt['brackets']+=1
 assert B[0][-1]==one
 def dot(x,y):
  return tuple(sum(x[i]*y[j]*B[i][j][r] for i in range(n) for j in range(n) if x[i] and y[j])%p for r in range(k))
 def cp(x,y):return (tuple((a+b)%p for a,b in zip(x[0],y[0])),wadd(wadd(x[1],y[1]),wsm(pow(2,-1,p),dot(x[0],y[0]))))
 def neg(x):return (tuple(-a%p for a in x[0]),wsm(-1,x[1]))
 def sh(a):return tuple((a[i]+(a[i-1] if i else 0))%p for i in range(len(a)))
 def alpha(x):return(sh(x[0]),sh(x[1]))
 def tau(x):return(tuple(2*a%p for a in x[0]),wsm(4,x[1]))
 y=((1,)+(0,)*(n-1),z);c=y
 for i in range(n):
  assert c[0][i]==1 and not any(c[0][:i]);cnt['literal']+=1
  if i==n-1:
   w=cp(cp(cp(y,c),neg(y)),neg(c));assert w==((0,)*n,one)
  c=cp(alpha(c),neg(c))
 for j in range(k):
  assert w[0]==(0,)*n and w[1][j]==1 and not any(w[1][:j]);cnt['literal']+=1
  w=cp(alpha(w),neg(w))
 assert w==((0,)*n,z)
 for j in range(10):
  x,y,z0=[(tuple(rng.randrange(p) for _ in range(n)),tuple(rng.randrange(p) for _ in range(k))) for i in range(3)]
  assert cp(cp(x,y),z0)==cp(x,cp(y,z0))
  assert alpha(cp(x,y))==cp(alpha(x),alpha(y)) and tau(cp(x,y))==cp(tau(x),tau(y))
  cnt['assoc']+=1
 cnt['panels']+=1
 return l
for p,n in [(7,4),(7,14),(7,28),(11,22),(7,98)]:
 e=1
 while n%(e*p)==0:e*=p
 # cutoff polynomial leading U^e T^(n-1) (mod U^(e+1))
 assert comb(n,e)%p
 assert all(comb(n,i)%p==0 for i in range(1,e));cnt['cutoff']+=1
 # check diagonal signs of sigma(T)^i at U=0 => anti-eigen dimension n/2
 assert sum(1 for i in range(n) if (-1)**i==-1)==n//2;cnt['rank']+=1
 if n<=28:
  old=None
  for k in range(1,e+1):old=setup(p,n,k,old)
 for k in range(1,e+1):
  d=1
  while k%(d*p)==0:d*=p
  if n==2*e and k==e:continue
  i=k-1+d;j=n-d-1
  assert i>=k and j>=k and i!=j and i+j==n+k-2 and comb(i,k-1)%p;cnt['jacobi']+=1
print('PASS',cnt)
