from math import factorial
from random import Random
from collections import Counter
def vp(x,p):
 if x==0:return 10**9
 x=abs(x);v=0
 while x%p==0:x//=p;v+=1
 return v
def cut(p,r,N):
 # Gauss valuation >=2 floor(k/p) is enough, no pointwise-only truncation.
 return p*((N+1)//2)
def poly(p,r,a,N,kind):
 m=p**N;h=p**r;D=(N-1)//r
 L=[1]+[0]*D;S=L[:]
 for k in range(1,cut(p,r,N)):
  if kind=='odd':ell=k-1;c=a*(a+1)-ell*(ell+1);b=h*(2*a+1)
  else:ell=k;c=a*a-ell*ell;b=2*a*h
  L=[(c*L[i]+(b*L[i-1] if i>=1 else 0)+(h*h*L[i-2] if i>=2 else 0))%m for i in range(D+1)]
  S=[(x+y)%m for x,y in zip(S,L)]
 if kind=='evenE':S=[(a*S[i]+(h*S[i-1] if i else 0))%m for i in range(D+1)]
 return S
def ev(co,t,m):
 a=0
 for c in reversed(co):a=(a*t+c)%m
 return a
def direct(n,kind,m):
 # independent factorial quotient formula at positive actual index.
 if kind=='odd':
  return sum(factorial(n+j)//factorial(n-j)%m for j in range(n+1))%m
 a=sum(factorial(n+j)//factorial(n-j-1)//n%m for j in range(n))%m
 return a*n%m if kind=='evenE' else a
def content(p,r,a,kind):
 N=1
 while True:
  S=poly(p,r,a,N,kind)
  v=min(vp(x,p) for x in S)
  if v<N:
   G=[x//p**v%p for x in S]
   while len(G)>1 and G[-1]==0:G.pop()
   assert len(G)-1<=v//r
   return v,G
  N*=2
def multiplicity(co,t,p):
 # synthetic divide by (X-t), ascending coefficient list.
 d=0
 while len(co)>1 and ev(co,t,p)==0:
  q=[0]*(len(co)-1);q[-1]=co[-1]
  for j in range(len(q)-2,-1,-1):q[j]=(co[j+1]+t*q[j+1])%p
  assert (co[0]+t*q[0])%p==0
  co=q;d+=1
 return d
R=Random(20270102);checks=0
for _ in range(2000):
 p=R.choice([2,3,5,7,11,13,17,19,23,29]);r=R.randrange(1,4);a=R.randrange(p**r);N=R.randrange(1,9);t=R.randrange(4);n=a+p**r*t
 if n==0 or n>300:continue
 for kind in ['evenA','evenE','odd']:
  assert ev(poly(p,r,a,N,kind),t,p**N)==direct(n,kind,p**N)
  checks+=1
print('coefficient interpolation checks',checks)
N=0;branches=0;rootedges=0
for p in [2,3,5,7,11,13,17,19,23,29]:
 for kind in ['evenE','odd']:
  queue=[]
  for a in range(p):
   v,G=content(p,1,a,kind);queue.append((1,a,v,G))
  initial=sum(len(G)-1 for r,a,v,G in queue)
  for depth in range(1,6):
   assert sum(len(G)-1 for r,a,v,G in queue)<=initial
   assert all(r==depth for r,a,v,G in queue)
   nxt=[]
   for r,a,v,G in queue:
    N+=1
    for digit in range(p):
     z=a+p**r*digit
     if ev(G,digit,p)!=0:
      # sample actual n at depth child; check against full independent factorial quotients if small.
      n=z if z else p**(r+1)
      if n<=300:assert vp(direct(n,kind,p**(v+1)),p)==v;branches+=1
     else:
      nv,H=content(p,r+1,z,kind);m=multiplicity(G,digit,p)
      assert nv>v and nv-v<=m and len(H)-1<=m
      nxt.append((r+1,z,nv,H));rootedges+=1
   queue=nxt
print('Gauss tree nodes',N,'child rank controls',rootedges,'terminal sampled',branches)
print('p971 a194 evenA',content(971,1,194,'evenA'));print('p971 a777 evenA',content(971,1,777,'evenA'))
assert content(971,1,194,'evenA')[0]==1 and len(content(971,1,194,'evenA')[1])==1
assert content(971,1,777,'evenA')==content(971,1,194,'evenA')
print('p97 central evenA',content(97,1,0,'evenA'))
assert content(97,1,0,'evenA')[0]==1 and len(content(97,1,0,'evenA')[1])==1
print('p97 central evenE',content(97,1,0,'evenE'))
assert content(97,1,0,'evenE')[0]==2 and len(content(97,1,0,'evenE')[1])==2
print('PASS')
