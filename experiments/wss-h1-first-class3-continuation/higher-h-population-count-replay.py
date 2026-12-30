from itertools import product
from math import comb
count=dict(rows=0,high=0,interface=0,terminal=0)
for p in [7,11,13]:
 q=p-1;r=(q-4)//2
 for h in range(3,q-2,2):
  kap=q-2-h;pre=(kap-1)//2;post=(h-1)//2;assert pre+post==r
  hist=[0]*p
  for free in product(range(p),repeat=pre):
   K=[1,(h+1)*pow(2,-1,p)%p]
   for k,x in enumerate(free,1):
    K.append(x);l=2*k+1
    K.append((-pow(2,-1,p)*sum((-1)**(h+l-a)*comb(h+l,a)*K[l-a] for a in range(1,l+1)))%p)
   chi=-sum(K)%p;hist[chi]+=p**post;count['rows']+=p**post
  assert hist==([p**(r-1)]*p if h<q-3 else [p**r if E==pow(2,-1,p) else 0 for E in range(p)])
  for t in [1,2,3]:
   rho=t*q+h+1;ns=(t+1)*q+h+1;nf=2*t*q+h+2
   def P(n):
    z=0
    for m in range(ns+1,n+1):
     j=m%q;z+=0 if j==2 else 1 if j==1 or j%2==0 and j!=0 else 2
    return z
   for s in range(1,t+4):
    H=max(1,t+2-s);U=t*(q-1)+h+q+1;params=[]
    for a in range(p**t):
     v=a*p;v0=t+1 if a==0 else 1
     while v and v%p==0:v//=p;v0+=1
     if a:v0-=1
     if v0<t:
      if s>=2 and v0>=H:params.append((v0,None,p**r))
     else:
      E=(-1)**t*(a//p**(t-1))%p if v0==t else 0
      params.append((v0,E,hist[E] if s==1 else p**r))
    for n in range(ns,nf+1):
     L=(n-rho+q-1)//q;d=max(0,n//q-t-s);P0=P(n);got=0
     for v0,E,ct in params:
      if n==nf and E!=1:continue
      if n<nf and v0<L:continue
      if v0<t:
       if n>=q*(v0+s):continue
       got+=ct*p**P0
      else:
       ct2=hist[E] if n>=q*(t+s) or s==1 else ct
       got+=ct2*p**(P0-d)
     if n==nf:
      want=p**(P0+r) if s>=t+1 else p**(P0+r-1-(t-s)) if h<q-3 else 0
      if want:
       exponent=t*(5*q//2-2)+h+2 if s>=t+1 else t*(5*q//2-3)+s+h+1
       assert p**U*want==p**exponent;count['terminal']+=1
     elif s==1:want=p**(P0+r-d)
     else:
      Lmin=max(L,H,n//q-s+1);S=p**(t+1-Lmin)-p if Lmin<t else 0
      want=p**(P0+r)*S+p**(P0+r+1 if n<(t+s)*q else P0+r-d)
     assert got==want,(p,t,h,s,n,got,want);count['high']+=1
     if n==ns:
      old=t*(q-1)+h+2+min(s,t)+kap+kap//2+(s>=t+1)+1+3*(h-1)//2
      assert p**U*got==p**old,(p,h,t,s);count['interface']+=1
     if n==nf-1 and h==q-3 and s<=t:
      assert p**U*got==p**(t*(5*q//2-3)+s+h);count['terminal']+=1
print('PASS',count)
