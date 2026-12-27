from itertools import product,combinations
from collections import Counter
from random import Random
rng=Random(2802)
def words(b,e):return [x for x in range(1<<b) if x.bit_count()%2==e]
def comps(N,E):
 adj=[set() for _ in range(N)]
 for u,v in E:adj[u].add(v);adj[v].add(u)
 seen=set();out=[]
 for r in range(N):
  if r in seen:continue
  seen.add(r);q=[r];C=[]
  while q:
   v=q.pop();C.append(v)
   for u in adj[v]:
    if u not in seen:seen.add(u);q.append(u)
  out.append(C)
 return out
def affine(rows,n):
 piv={}
 for a,b in rows:
  while a:
   k=a.bit_length()-1
   if k not in piv:
    piv[k]=(a,b);break
   u,v=piv[k];a^=u;b^=v
  else:
   if b:return 0
 return 1<<(n-len(piv))
def rank(cols):
 return len_dim(cols)
def len_dim(cols):
 piv={}
 for a in cols:
  while a:
   k=a.bit_length()-1
   if k not in piv:piv[k]=a;break
   a^=piv[k]
 return len(piv)
cnt=Counter()
for b in (1,2,3):
 for N in (1,2,3):
  R=[(r,) for r in range(N)]+list(combinations(range(N),2))
  for _ in range(60):
   menu=[(rng.choice(R),rng.randrange(b)) for _ in range(rng.randrange(0,9))]
   C=[]
   for i in range(b):
    E=[(R[0],R[-1]) for R,j in menu if j==i]
    for p in comps(N,E):
     E2=[(u,v) for u,v in E if u in p]
     rows=[((1<<(u*b+i))^(1<<(v*b+i)),1) for u,v in E2]
     C.append((i,p,E2,rows))
   L=len(C)
   def data(e):
    row=[(((1<<b)-1)<<(r*b),e) for r in range(N)]
    f=[]
    for mask in range(1<<L):
     f.append(affine(row+[eq for k,(_,_,_,rs) in enumerate(C) if mask>>k&1 for eq in rs],b*N))
    out=f[:]
    for j in range(L):
     for mask in range(1<<L):
      if not(mask>>j&1):out[mask]-=out[mask|1<<j]
    actual=Counter()
    for x in product(words(b,e),repeat=N):
     U=0
     for k,(i,p,E,_) in enumerate(C):
      if all((x[u]>>i&1)!=(x[v]>>i&1) for u,v in E):U|=1<<k
     actual[U]+=1
    assert out==[actual[k] for k in range(1<<L)]
    return out
   a,c=data(0),data(1);assert a==c
   pure=0
   for m,k in enumerate(a):
    cols=[sum(1<<r for r in p) for j,(i,p,E,rs) in enumerate(C) if m>>j&1]
    if rank(cols)<rank(cols+[(1<<N)-1]):pure+=k
   h=[]
   for e in (0,1):
    h.append(Counter(tuple((x[R[0]]>>i&1) if all((x[r]>>i&1)==(x[R[0]]>>i&1) for r in R) else -1 for R,i in menu) for x in product(words(b,e),repeat=N)))
   assert sum(abs(h[0][t]-h[1][t]) for t in h[0].keys()|h[1].keys())==2*pure
   cnt['menus']+=1;cnt['affine_counts']+=2*(1<<L);cnt['raw_panels']+=2**((b-1)*N+1)
print(dict(cnt))
