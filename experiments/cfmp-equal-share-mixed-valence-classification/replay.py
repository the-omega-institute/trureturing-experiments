from itertools import combinations,permutations
V=tuple(range(4));E=list(combinations(V,2));P=list(permutations(V));ei={e:i for i,e in enumerate(E)}
zero=(0,0,0);one=(1,0,0);x=(0,1,0)
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def neg(a):return tuple(-i for i in a)
def mul(a,b):
 p=[0]*5
 for i in range(3):
  for j in range(3):p[i+j]+=a[i]*b[j]
 # x^3=-x^2+2x+1
 for i in (4,3):
  q=p[i];p[i-1]-=q;p[i-2]+=2*q;p[i-3]+=q
 return tuple(p[:3])
def det(A):
 z=zero
 for p in permutations(range(len(A))):
  a=one
  for i,j in enumerate(p):a=mul(a,A[i][j])
  if sum(p[i]>p[j] for i,j in combinations(range(len(A)),2))%2:a=neg(a)
  z=add(z,a)
 return z
def cof(A,i,j):
 a=det([[A[k][l] for l in V if l!=j] for k in V if k!=i])
 return neg(a) if (i+j)%2 else a
def eq(a,b):return mul(a[0],b[1])==mul(b[0],a[1])
def maskmap(m,p):return sum(((m>>i)&1)<<ei[tuple(sorted(p[j] for j in e))] for i,e in enumerate(E))
def no_isolates(m):return all(any((m>>i)&1 for i,e in enumerate(E) if j in e) for j in V)
types=sorted({min(maskmap(m,p) for p in P) for m in range(64) if no_isolates(m)})
assert types==[7,12,13,15,30,31,63]
def data(m):
 G=[[zero]*4 for _ in V]
 for i in V:G[i][i]=(2,0,0)
 for i,e in enumerate(E):
  u,v=[j for j in V if j not in e]
  G[u][v]=G[v][u]=neg(x) if m>>i&1 else neg(one)
 H=[[cof(G,i,j) for j in V] for i in V]
 return {e:(mul(H[i][j],H[i][j]),mul(H[i][i],H[j][j])) for e in E for i,j in [e]}
D={m:data(m) for m in types}
classes=[]
for m,Q in D.items():
 for e,a in Q.items():
  assert a[1]!=zero
  if not any(eq(a,b) for b in classes):classes.append(a)
assert len(classes)==18
R=[]
for m,Q in D.items():
 for j in V:
  for p in permutations([i for i in V if i!=j]):
   es=[tuple(sorted(e)) for e in combinations(p,2)]
   deg=tuple((m>>ei[e])&1 for e in es)
   L=tuple(next(k for k,b in enumerate(classes) if eq(Q[e],b)) for e in es)
   R.append((m,j,p,deg,L))
assert len(R)==168
C={}
for m,j,p,deg,L in R:C.setdefault((deg,L),[]).append((m,j,p))
assert len(C)==41
def extends(m,j,p,mm,jj,pp):
 ext=[None]*4;ext[j]=jj
 for a,b in zip(p,pp):ext[a]=b
 return maskmap(m,ext)==mm
count=0
for r in C.values():
 for m,j,p in r:
  for mm,jj,pp in r:
   assert extends(m,j,p,mm,jj,pp)
   count+=1
bad={}
for m in types:
 D0={}
 for mm,j,p,deg,L in R:
  if mm==m:D0.setdefault(deg,[]).append((j,p))
 bad[m]=sum(not extends(m,j,p,m,jj,pp) for r in D0.values() for j,p in r for jj,pp in r)
assert bad=={7:0,12:0,13:48,15:48,30:0,31:96,63:0}
print('PASS',len(types),'types,',len(R),'ordered face records,',len(classes),'length classes,',len(C),'face classes,',count,'exact equal-signature ordered pairs; extension failures from degrees alone',bad)
