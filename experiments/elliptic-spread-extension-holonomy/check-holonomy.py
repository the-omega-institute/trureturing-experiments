from itertools import product,combinations,permutations
from collections import defaultdict
def gf(x,y):
 a=0
 while y:
  if y&1:a^=x
  y>>=1;x<<=1
  if x&4:x^=7
 return a
V=[tuple(v) for v in product(range(4),repeat=4)]
z=(0,)*4
def add(v,w):return tuple(a^b for a,b in zip(v,w))
def sc(c,v):return tuple(gf(c,a) for a in v)
def B(v,w):
 a,b,c,d=v; e,f,g,h=w
 return gf(a,f)^gf(b,e)^gf(c,h)^gf(d,g)
def Q(v):
 a,b,c,d=v
 return gf(a,a)^gf(a,b)^gf(2,gf(b,b))^gf(c,d)
U={frozenset(sc(c,v) for c in range(4)) for v in V if v!=z and Q(v)==0}
U=sorted(U,key=lambda s:tuple(sorted(s)))
assert len(U)==17 and len(set.union(*(set(A) for A in U)))==52
C=[]
for A in U:
 opts={frozenset(add(u,sc(c,v)) for u in A for c in range(4)) for v in V if v not in A and all(not B(u,v) for u in A)}
 assert len(opts)==5 and all(len(T)==16 for T in opts)
 C.append(sorted(opts,key=lambda s:tuple(sorted(s))))
p={}
for i,j in combinations(range(len(U)),2):
 mat=[[len(A&D)>1 for D in C[j]] for A in C[i]]
 assert all(sum(row)==1 for row in mat) and all(sum(row[k] for row in mat)==1 for k in range(5))
 p[i,j]=tuple(row.index(True) for row in mat)
# Transport anchor's labels to each quotient. Search one circular ordering;
# geometric norm theorem guarantees one.
T=[tuple(range(5))]+[p[0,i] for i in range(1,len(U))]
for lab in permutations(range(5)):
 if lab[0]!=0:continue
 labinv=[lab.index(i) for i in range(5)]
 G={}
 for i,j in p:
  f=tuple(labinv[T[j].index(p[i,j][T[i][lab[x]]])] for x in range(5))
  b=f[0];s=(f[1]-b)%5
  if s not in (1,4) or not all(y==(s*x+b)%5 for x,y in enumerate(f)):break
  G[i,j]=(s,b)
 else:break
assert len(G)==136
def inv(e,k):
 s,b=e;return s,(-s*b)%k
def comp(e,f,k):
 s,b=e;t,c=f;return s*t%k,(s*c+b)%k
def holo_count(k,N,G,F):
 adj=defaultdict(list)
 for i,j in F:
  e=G[i,j];adj[i].append((j,e));adj[j].append((i,inv(e,k)))
 trans={};result=1
 for root in range(N):
  if root in trans:continue
  trans[root]=(1,0);stack=[root];hol=[]
  while stack:
   i=stack.pop()
   for j,e in adj[i]:
    t=comp(e,trans[i],k)
    if j not in trans:trans[j]=t;stack.append(j)
    else:hol.append(comp(inv(trans[j],k),t,k))
  if any(s==1 and b for s,b in hol):return 0
  fixed={b*pow(2,-1,k)%k for s,b in hol if s==k-1}
  if len(fixed)>1:return 0
  result*=1 if fixed else k
 return result
checks=0
# Exact all subsets of edges on each selected actual five-member geometry panel;
# check component formula against direct root choices on each 5^5 color set.
from random import Random
rng=Random(47)
for trial in range(12):
 ids=sorted(rng.sample(range(17),5));H={(i,j):G[ids[i],ids[j]] for i,j in combinations(range(5),2)}
 E=list(H);K=len(E)
 expected=[0]*(1<<K)
 for a in product(range(5),repeat=5):
  mask=0
  for j,(u,v) in enumerate(E):
   s,b=H[u,v]
   if a[v]==(s*a[u]+b)%5:mask|=1<<j
  expected[mask]+=1
 # superset zeta transform computes number satisfying every edge in F.
 for b in range(K):
  for m in range(1<<K):
   if not m>>b&1:expected[m]+=expected[m|1<<b]
 IE=0
 for m in range(1<<K):
  F=[e for i,e in enumerate(E) if m>>i&1]
  c=holo_count(5,5,H,F)
  assert c==expected[m]
  IE+=(-1)**m.bit_count()*c;checks+=1
 direct=sum(all(a[v]!=(s*a[u]+b)%5 for (u,v),(s,b) in H.items()) for a in product(range(5),repeat=5))
 assert IE==direct
print('GF4 actual elliptic 17-member spread; all 136 quotient matching maps dihedral; 12 five-member panels,',checks,'exact cycle-holonomy counts vs exhaustive colorings')
