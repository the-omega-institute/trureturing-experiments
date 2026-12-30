from itertools import product
import random
rng=random.Random(17113)
stats=dict(tables=0,jacobi=0,torsion=0,tame=0,recurrences=0,census=0)
def root(p):
 g=next(x for x in range(2,p) if len({pow(x,i,p) for i in range(p-1)})==p-1)
 return next(g+k*p for k in range(p) if pow(g+k*p,p-1,p*p)==1)
def model(p,c,path,branch,h,delta,V,S,a):
 n=c-4;N=c+2;X,Y=0,1;A=lambda i:i+2;WX,WY,T=N-3,N-2,N-1
 assert A(n)==WX-1
 m=p**(a-1)
 tab={}
 def b(i,j,k,v):
  if v:
   z=tab.setdefault((i,j),[0]*N);z[k]+=v
   z=tab.setdefault((j,i),[0]*N);z[k]-=v
 def bracket(i,j):return tab.get((i,j),[0]*N)
 b(X,Y,A(0),1)
 rel=[[0]*N for _ in range(N)]
 sign=(n//2+1)
 if path=='X':
  for i in range(n):b(X,A(i),A(i+1),1)
  b(X,A(n),WX,1)
  for i in range(n+1):
   b(Y,A(i),WY,h[i]);b(Y,A(i),T,delta[i])
  if branch=='A':
   b(X,WX,T,1);rel[Y][WX]=V;rel[Y][T]=S;rel[A(0)][T]=V
   chars=[0,1]+[1]*(n+1)+[1,2,1]
   assert not any(delta)
  else:
   b(Y,WX,T,sign);b(X,WY,T,1)
   chars=[0,1]+[1]*(n+1)+[1,2,2]
   assert V==S==0
  for i in range(n+1):
   for j in range(i+1,n+1):
    s=i+j
    if s<n:
     b(A(i),A(j),WY,(-1)**(i+1)*h[s+1])
     if branch=='C':b(A(i),A(j),T,(-1)**i*((i+1)*h[s]-delta[s+1]))
    elif s==n and branch=='C':b(A(i),A(j),T,(-1)**i*(i+1-sign))
 else:
  for i in range(n):b(Y,A(i),A(i+1),1)
  b(Y,A(n),WY,1);b(X,A(n),WX,1)
  if branch=='B':
   b(Y,WX,T,1);b(X,WY,T,sign);chi=n+2
  else:
   b(Y,WY,T,1);chi=n+3
  chars=[0,1]+list(range(1,n+2))+[n+1,n+2,chi]
  for i in range(n+1):
   for j in range(i+1,n+1):
    s=i+j
    if s==n-1:b(A(i),A(j),WX,(-1)**i)
    elif s==n and branch=='B':b(A(i),A(j),T,(-1)**i*(sign-(i+1)))
 moduli=[m]+[p]*(N-1)
 def red(v):
  v=v.copy()
  for i,q in enumerate(moduli):
   z,v[i]=divmod(v[i],q)
   if z:
    for j in range(i+1,N):v[j]+=z*rel[i][j]
  return v
 def zero(v):return not any(red(v))
 def bracket_vec(i,v):
  w=[0]*N
  for j,x in enumerate(v):
   if x:
    for k,y in enumerate(bracket(i,j)):w[k]+=x*y
  return w
 # Check relations preserve bracket and tame (including m x=0 at a2).
 for i,j in product(range(N),repeat=2):
  v=rel[j].copy();v[j]-=moduli[j]
  assert zero(bracket_vec(i,v));stats['torsion']+=1
 r=root(p)
 for (i,j),v in tab.items():
  assert zero([x*(r**(chars[i]+chars[j])-r**chars[k]) for k,x in enumerate(v)]);stats['tame']+=1
 for i,j,k in product(range(N),repeat=3):
  v=[0]*N
  for a0,b0,c0 in [(i,j,k),(j,k,i),(k,i,j)]:
   for q,x in enumerate(bracket_vec(a0,bracket(b0,c0))):v[q]+=x
  assert zero(v),(p,c,path,branch,i,j,k,v)
  stats['jacobi']+=1
 stats['tables']+=1
for p in [7,11,13,17,19]:
 for c in range(6,p,2):
  n=c-4;sign=n//2+1
  for _ in range(4):
   h=[rng.randrange(p) if i%2==0 else 0 for i in range(n)]+[1]
   delta=[rng.randrange(p) if i%2==0 else ((i+1)//2)*h[i-1]%p for i in range(n)]+[0]
   model(p,c,'X','A',h,[0]*(n+1),0,rng.randrange(p),2)
   model(p,c,'X','A',h,[0]*(n+1),rng.randrange(p),rng.randrange(p),3)
   model(p,c,'X','C',h,delta,0,0,2)
   model(p,c,'Y','B',[],[],0,0,2)
   model(p,c,'Y','D',[],[],0,0,2)
  for P,Q in product(range(p),repeat=2):
   # normalized central midpoint constraints X B=(n/2+1)C and Y C=(n/2+1)B
   b=[(P-Q)%p]
   for i in range(n):b.append(((-1)**(i+1)*P-b[-1])%p)
   assert (b[n//2]==0)==(Q==sign*P%p)
   stats['recurrences']+=n+1
  for a in [2,3,4]:
   oldX=p**(n//2+3);selected=oldX//p
   assert (selected if a==2 else oldX)*p==p**(c//2+(1 if a==2 else 2))
   assert selected*p**(n//2)*p==p**(c-1)
   assert 2*p**(c-1)*p==2*p**c
   stats['census']+=1
for p in [7,11,13,17,19]:
 for c in range(5,p,2):
  n=c-3
  assert p*p*p**(n//2+1)==p**((c+3)//2)
  assert p**(c-2)*p*p==p**c
  stats['census']+=1
print('PASS',stats)
