from itertools import product
from math import comb
count=dict(rows=0,high=0,class3=0,interfaces=0)
for p in [7,11,13]:
 q=p-1;r=(q-4)//2
 rows=[];hist=[0]*p
 for free in product(range(p),repeat=r):
  K=[1,1]
  for k,x in enumerate(free,1):
   K.append(x);l=2*k+1
   K.append((-pow(2,-1,p)*sum((-1)**(1+l-a)*comb(1+l,a)*K[l-a] for a in range(1,l+1)))%p)
  chi=-sum(K)%p;rows.append((free,chi));hist[chi]+=1
 assert hist==[p**(r-1)]*p;count['rows']+=len(rows)
 for t in [1,2,3]:
  rho=t*q+2;ns=(t+1)*q+2;nf=2*t*q+3;cap=(2*t+1)*q
  def P(n):
   z=0
   for m in range(ns+1,n+1):
    j=m%q
    z+=0 if j==2 else 1 if j==1 or j%2==0 and j!=0 else 2
   return z
  for s in range(1,t+4):
   H=max(1,t+2-s);U=t*(q-1)+q+2
   params=[]
   for a in range(p**t):
    v=a*p;h=t+1 if a==0 else 1
    while v and v%p==0:v//=p;h+=1
    if a: h-=1
    if h<t:
     if s>=2 and h>=H:params.append((h,None,p**r))
    else:
     E=(-1)**t*(a//p**(t-1))%p if h==t else 0
     if s==1:params.append((h,E,hist[E]))
     else:params.append((h,E,p**r))
   for n in range(ns,nf+1):
    L=(n-rho+q-1)//q;d=max(0,n//q-t-s);P0=P(n)
    got=0
    for h,E,ct in params:
     if n==nf and E!=1:continue
     if n<nf and h<L:continue
     if h<t:
      if n>=q*(h+s):continue
      got+=ct*p**P0
     else:
      ct2=hist[E] if n>=q*(t+s) or s==1 else ct
      got+=ct2*p**(P0-d)
    if n==nf:
     want=p**(P0+r if s>=t+1 else P0+r-1-(t-s))
    elif s==1:want=p**(P0+r-d)
    else:
     Lmin=max(L,H,n//q-s+1);S=p**(t+1-Lmin)-p if Lmin<t else 0
     want=p**(P0+r)*S + p**(P0+r+1 if n<(t+s)*q else P0+r-d)
    assert got==want,(p,t,s,n,got,want)
    count['high']+=1
    if n==ns:
     Eold=t*(q-1)+3+min(s,t)+(q-3)+(q-3)//2+(s>=t+1)+1
     assert p**U*got==p**Eold;count['interfaces']+=1
   base=t*(5*q//2-2)+4 if s>=t+1 else t*(5*q//2-3)+s+3
   pre=U+P(nf)-(t-s if s<=t else 0)+1
   valid=[f for f,c in rows if s>=t+1 or c==1]
   assert len(valid)*p**pre==p**base;count['interfaces']+=1
   for k in range(1,r+1):
    odds=[f for f in valid if all(x==1 for x in f[:k-1]) and f[k-1] in (0,1)]
    evens=[f for f in valid if all(x==1 for x in f[:k])]
    got=len(odds)*p**(pre+3*k-1)
    want=0 if s<=t and k==r else 2*p**(base+2*k-1)
    assert got==want
    if k<r:assert len(evens)*p**(pre+3*k)==p**(base+2*k)
    elif s>=t+2:assert len(evens)*p**(pre+3*k+1)==p**(base+2*k+1)
    count['class3']+=1
print('PASS',count)
