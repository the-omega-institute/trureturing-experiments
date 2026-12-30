from itertools import product
from math import comb
import random
rng=random.Random(70331)
C=dict(Ytables=0,Xtables=0,relations=0,assoc=0,tame=0,power=0,census=0)
def expow(mul,id,g,k):
 r=id
 while k:
  if k&1:r=mul(r,g)
  g=mul(g,g);k//=2
 return r
def modelY(a,A,H,F):
 m=3**(a-1);W=int(a==2);T=1 if a==2 else 2 if a==3 else 0
 assert (W*A)%3==0 and (W*H+T*A)%3==0
 # c,v,z,w,t,s; triangular power reduction in abelian C
 rel=[(0,0,-1,1,-1,1),(0,0,0,-1,1,-1),(0,0,0,0,-1,1),(0,0,0,0,0,-1),(0,)*6,(0,)*6]
 Z=(0,)*6;id=(0,)*8
 def e(i):return tuple(int(i==j)for j in range(6))
 def red(v):
  v=list(v)
  for i in range(6):
   q,v[i]=divmod(v[i],3)
   for j in range(i+1,6):v[j]+=q*rel[i][j]
  return tuple(v)
 def add(u,v):return red([x+y for x,y in zip(u,v)])
 def scale(k,u):return red([k*x for x in u])
 def lin(im,u):return red([sum(x*im[i][j]for i,x in enumerate(u))for j in range(6)])
 I=[e(i)for i in range(6)]
 beta=[add(e(i),e(i+1))for i in range(5)]+[e(5)]
 alpha=[red([1,0,A,-A,H,A+H]),red([0,1,0,A,-A,H]),red([0,0,1,0,A,-A]),red([0,0,0,1,0,A]),e(4),e(5)]
 ta=[red([-1,1,-1,1,-1,1]),red([0,1,1,0,0,0]),scale(-1,e(2)),red([0,0,0,1,-1,1]),red([0,0,0,0,-1,-1]),e(5)]
 bp=[I]
 for _ in range(3):bp.append([lin(beta,u)for u in bp[-1]])
 ap=[I];pref=[Z]
 for _ in range(m):
  pref.append(add(ap[-1][0],pref[-1]));ap.append([lin(alpha,u)for u in ap[-1]])
 assert bp[3]==I and ap[m]==I
 B=red([0,W,-W,T,W+T,F])
 assert lin(alpha,B)==B and lin(ta,B)==B
 for im in (alpha,beta,ta):
  for i,r in enumerate(rel):
   assert scale(3,im[i])==lin(im,r)
 for i in range(6):
  assert lin(alpha,beta[i])==lin(beta,alpha[i])
  assert lin(ta,alpha[i])==lin(alpha,ta[i])
  assert lin(ta,beta[i])==lin(bp[2],ta[i])
  assert lin(ta,ta[i])==e(i)
 def nm(g,h):return add(g[:6],lin(bp[g[6]],h[:6]))+((g[6]+h[6])%3,)
 def act(g,i):
  z=lin(ap[i],g[:6])
  for k in range(g[6]):z=add(z,lin(bp[k],pref[i]))
  return z+(g[6],)
 def mul(g,h):
  j=g[7]+h[7];z=nm(g[:7],act(h[:7],g[7]));z=nm(z,scale(j//m,B)+(0,))
  return z+(j%m,)
 def inv(g):return expow(mul,id,g,m*3**7-1)
 def comm(g,h):return mul(mul(mul(g,h),inv(g)),inv(h))
 x=Z+(0,1);y=Z+(1,0);E=[e(i)+(0,0)for i in range(6)]
 assert expow(mul,id,x,m)==B+(0,0) and expow(mul,id,y,3)==id
 assert comm(x,y)==E[0]
 for i in range(5):assert comm(y,E[i])==E[i+1];C['relations']+=1
 assert comm(x,E[4])==id
 # actual tame map from exact conjugacy on C and y inverse, x fixed
 def tau(g):return lin(ta,g[:6])+((-g[6])%3,g[7])
 for _ in range(20):
  pt=lambda:tuple(rng.randrange(3)for _ in range(7))+(rng.randrange(m),)
  g,h,k=pt(),pt(),pt()
  assert mul(mul(g,h),k)==mul(g,mul(h,k));C['assoc']+=1
  assert tau(mul(g,h))==mul(tau(g),tau(h))and tau(tau(g))==g;C['tame']+=2
 C['Ytables']+=1
def modelX(a,H1,H2,F):
 m=3**(a-1);N=7;w=6
 h=[0,H1,H2,(H2+1)%3,2,1]
 B=[[0]*6 for _ in range(6)]
 B[0]=h.copy()
 for i in range(5):
  for j in range(4,-1,-1):B[i+1][j]=(-B[i][j+1]-B[i+1][j+1])%3
 assert all((B[i][j]+B[j][i])%3==0 for i,j in product(range(6),repeat=2))
 Z=(0,)*N;id=Z+(0,)
 def red(v):return tuple(x%3 for x in v)
 def alpha(v):return red([v[0]]+[v[i]+v[i-1]for i in range(1,6)]+[v[w]])
 def act(v,k):
  for _ in range(k%9):v=alpha(v)
  return v
 def b(u,v):return sum(B[i][j]*u[i]*v[j]for i,j in product(range(6),repeat=2))%3
 def nm(u,v):
  z=[x+y for x,y in zip(u,v)];z[w]+=2*b(u,v);return red(z)
 def mul(g,h):
  k=g[-1]+h[-1];z=list(nm(g[:-1],act(h[:-1],g[-1])));z[w]+=F*(k//m);return red(z)+(k%m,)
 def inv(g):return expow(mul,id,g,m*3**7-1)
 def comm(g,h):return mul(mul(mul(g,h),inv(g)),inv(h))
 x=Z+(1,);y=(1,0,0,0,0,0,0,0)
 t=comm(x,y)
 for i in range(4):t=comm(x,t)
 assert comm(x,t)==id
 s=comm(y,t);assert s[w]==1 and sum(s)==1
 assert expow(mul,id,x,m)[w]==F
 assert expow(mul,id,y,3)==id
 C['relations']+=4
 def tau(g):return red([-x for x in g[:6]]+[g[w]])+(g[-1],)
 for _ in range(20):
  pt=lambda:tuple(rng.randrange(3)for _ in range(7))+(rng.randrange(m),)
  g,h,k=pt(),pt(),pt()
  assert mul(mul(g,h),k)==mul(g,mul(h,k));C['assoc']+=1
  assert tau(mul(g,h))==mul(tau(g),tau(h))and tau(tau(g))==g;C['tame']+=2
 C['Xtables']+=1
for a in [2,3,4,5]:
 for A,H,F in product(range(3),repeat=3):
  W=int(a==2);T=1 if a==2 else 2 if a==3 else 0
  if W*A%3==0 and (W*H+T*A)%3==0:modelY(a,A,H,F)
 for h1,h2,F in product(range(3),repeat=3):
  if a>=3:modelX(a,h1,h2,F)
 m=3**(a-1);ok=[]
 for tup in product(range(3),repeat=4):
  f=[0,0,*tup,0];v=[comb(m,i)if i<=m else 0 for i in range(7)];v[0]-=1
  for i in range(7):
   q,v[i]=divmod(v[i],3)
   for j,x in enumerate(f):
    if i+j<7:v[i+j]+=q*x
  if not any(v):ok.append(tup)
  C['power']+=1
 assert len(ok)==(1 if a==2 else 18 if a==3 else 81)
 Y=243 if a==2 else 729 if a==3 else 2187
 X=9*len(ok)+(0 if a==2 else 243)
 assert X+Y==(252 if a==2 else 1134 if a==3 else 3159)
 C['census']+=1
print('PASS',C)
