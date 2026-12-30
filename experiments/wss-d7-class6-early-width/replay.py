from itertools import product
import random
rng=random.Random(60391)
counts=dict(path_panels=0,tables=0,jacobi=0,torsion=0,tame=0,twist=0,census=0)
def teich(p):
 g=next(i for i in range(2,p) if len({pow(i,j,p)for j in range(p-1)})==p-1)
 return next(g+k*p for k in range(p)if pow(g+k*p,p-1,p*p)==1)
def model(p,a,X,V,S,T,U):
 # x,y,c,u,v,z,w,t
 N=8;x,y,c,u,v,z,w,t=range(N);m=p**(a-1)
 tab={}
 def addb(i,j,k):
  tab[i,j]=(k,1);tab[j,i]=(k,-1)
 addb(x,y,c);addb(x,c,u);addb(y,c,v)
 rel=[[0]*N for _ in range(N)]
 if X:
  addb(x,u,z);addb(x,z,w);addb(x,w,t)
  rel[y][u]=V;rel[y][z]=S;rel[y][w]=T;rel[y][t]=U
  rel[c][z]=V;rel[c][w]=S;rel[c][t]=T
  rel[u][w]=V;rel[u][t]=S;rel[z][t]=V
  ch=[0,1,1,1,2,1,1,1]
 else:
  addb(y,v,z);addb(y,z,w);addb(y,w,t)
  rel[y][u]=V;ch=[0,1,1,1,2,3,4,5]
 mod=[m]+[p]*(N-1)
 def red(A):
  A=A.copy()
  for i,q in enumerate(mod):
   k,A[i]=divmod(A[i],q)
   for j in range(i+1,N):A[j]+=k*rel[i][j]
  return A
 def b(i,B):
  A=[0]*N
  for j,v in enumerate(B):
   if v and (i,j)in tab:
    k,s=tab[i,j];A[k]+=v*s
  return A
 def e(i):return [int(j==i)for j in range(N)]
 for i,j,k in product(range(N),repeat=3):
  A=[0]*N
  for q,r,s in [(i,j,k),(j,k,i),(k,i,j)]:
   B=b(q,b(r,e(s)))
   A=[a+b for a,b in zip(A,B)]
  assert not any(red(A));counts['jacobi']+=1
 for i,j in product(range(N),repeat=2):
  A=rel[j].copy();A[j]-=mod[j]
  assert not any(red(b(i,A)));counts['torsion']+=1
 # Teich modulo p^3, as pure X y can have order up to p^3.
 r0=teich(p);r=next(r0+k*p*p for k in range(p)if pow(r0+k*p*p,p-1,p**3)==1)
 for (i,j),(k,s) in tab.items():
  A=[0]*N;A[k]=s*(r**(ch[i]+ch[j])-r**ch[k])
  assert not any(red(A));counts['tame']+=1
 for j in range(N):
  A=[v*r**ch[k] for k,v in enumerate(rel[j])];A[j]-=mod[j]*r**ch[j]
  assert not any(red(A));counts['tame']+=1
 counts['tables']+=1
for p in [7,11,13,17,19,23]:
 for i,P,R in product([1,2,3],[0,1],[0,1]):
  A,B,D=[int(i==j)for j in [1,2,3]];Q=1-P;S=1-R
  cond=[B*P*R-2*A*Q*R+A*P*S,2*D*P*S-B*Q*S-D*Q*R,D*P*R-3*B*Q*R+3*B*P*S-A*Q*S]
  assert all(z%p==0 for z in cond)==((i,P,R)in [(1,1,1),(3,0,0)])
  counts['path_panels']+=1
 for a in [2,3,4,5]:
  for _ in range(8):
   V=0 if a<=3 else rng.randrange(p)
   S=0 if a==2 else rng.randrange(p);T=0 if a==2 else rng.randrange(p);U=rng.randrange(p)
   model(p,a,True,V,S,T,U)
   model(p,a,False,rng.randrange(p),0,0,0)
  # exact arithmetic counts
  X=p**(3 if a==2 else 5 if a==3 else 6);Y=p**6
  lateX=p**(4 if a==2 else 5)+p**5;lateY=2*p**6
  total=X+Y+lateX+lateY
  assert total==(p**3+p**4+p**5+3*p**6 if a==2 else 3*p**5+3*p**6 if a==3 else 2*p**5+4*p**6)
  counts['census']+=1
 # Affine next T variation law, alternating cup cohomologous to x cup η:
 # δ(xη)(g,h)=−x(g)η(h)−η(g)x(h).  Half-antisym differs by half δ.
 for xg,xh,eg,eh in product(range(p),repeat=4):
  # multiply by2; avoid modular fractions
  alt=xg*eh-eg*xh
  delta=xg*eg+xh*eh-(xg+xh)*(eg+eh)
  assert (alt-2*xg*eh-delta)%p==0
  counts['twist']+=1
print('PASS',counts)
