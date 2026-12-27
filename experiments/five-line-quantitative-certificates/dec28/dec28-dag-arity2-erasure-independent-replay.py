from collections import Counter
from itertools import combinations,product
from random import Random
from fractions import Fraction
rng=Random(281227)
cnt=Counter()
def words(b,e):return [x for x in range(1<<b) if x.bit_count()%2==e]
def observe(x,menu):
 out=[]
 for R,S in menu:
  z=x[R[0]]&S
  out.append(z if all(x[r]&S==z for r in R) else -1)
 return tuple(out)
def labels(b,N,menu):
 hs=[Counter(observe(x,menu) for x in product(words(b,e),repeat=N)) for e in (0,1)]
 den=2**((b-1)*N)
 cnt['raw_panels']+=2*den
 keys=hs[0].keys()|hs[1].keys()
 cnt['tokens']+=len(keys)
 for t in keys:
  a,c=hs[0][t],hs[1][t]
  assert not(a*c) or a==c,(b,N,menu,t,a,c)
 tv=Fraction(sum(abs(hs[0][t]-hs[1][t]) for t in keys),2*den)
 ex=Fraction(sum(a for t,a in hs[0].items() if t not in hs[1]),den)
 assert tv==ex
 return hs,tv
def components(rows,edges):
 adj={a:set() for a in rows}
 for a,b in edges:
  adj[a].add(b);adj[b].add(a)
 seen=set();out=[]
 for a in rows:
  if a in seen:continue
  seen.add(a);todo=[a];C=[]
  while todo:
   x=todo.pop();C.append(x)
   for y in adj[x]:
    if y not in seen:seen.add(y);todo.append(y)
  out.append(tuple(C))
 return out
def proper_count(rows,edges):
 adj={a:set() for a in rows}
 for a,b in edges:
  adj[a].add(b);adj[b].add(a)
 colors={};cc=0
 for a in rows:
  if a in colors:continue
  cc+=1;colors[a]=0;todo=[a]
  while todo:
   x=todo.pop()
   for y in adj[x]:
    if y in colors:
     if colors[y]==colors[x]:return 0
    else:colors[y]=1-colors[x];todo.append(y)
 return 1<<cc
def edge(R):return (R[0],R[-1])
def b2formula(N,menu):
 Es=[{edge(R) for R,S in menu if S>>i&1} for i in range(2)]
 allE=Es[0]|Es[1]
 comps=components(range(N),allE)
 fail=Fraction(1)
 for C in comps:
  E0={ab for ab in Es[0] if ab[0] in C};E1={ab for ab in Es[1] if ab[0] in C}
  fail*=Fraction(proper_count(C,E0)+proper_count(C,E1)-proper_count(C,E0|E1),1<<len(C))
  cnt['b2_components']+=1
 cnt['b2_menus']+=1
 return 1-fail
def rank(columns):
 piv={}
 for x in columns:
  while x:
   k=x.bit_length()-1
   if k not in piv:piv[k]=x;break
   x^=piv[k]
 return len(piv)
def token_ambiguous(b,N,menu,t):
 # unpinned components of each colored graph, whose bit differences are fixed
 # by each channel's equality/failure status.
 col=[]
 for i in range(b):
  E={edge(R) for R,S in menu if S>>i&1}
  pins={r for (R,S),a in zip(menu,t) if S>>i&1 and a>=0 for r in R}
  for C in components(range(N),E):
   if all(v not in pins for v in C):col.append(sum(1<<v for v in C))
 return rank(col)==rank(col+[(1<<N)-1])
def verify(b,N,menu):
 hs,tv=labels(b,N,menu)
 for t in hs[0].keys()|hs[1].keys():
  assert token_ambiguous(b,N,menu,t)==(hs[0][t]>0 and hs[1][t]>0),(b,N,menu,t)
  cnt['span_checks']+=1
 if b==2:assert b2formula(N,menu)==tv
 cnt['all_menus']+=1
def rawsets(N):return [(r,) for r in range(N)]+list(combinations(range(N),2))
# For b=2 every pair/singleton sample admits no face, bit0, bit1, both.
# Both bits simultaneously observed as a full face is exact equivalent to
# two singleton channels with a common emptiness state.
for N in range(1,4):
 R=rawsets(N)
 for masks in product(range(4),repeat=len(R)):
  verify(2,N,[(r,s) for r,s in zip(R,masks) if s])
# Random duplicate, empty-mask, full-mask b2 panels.
for N in (2,3,4,5):
 R=rawsets(N)
 for _ in range(200):
  menu=[(rng.choice(R),rng.randrange(4)) for _ in range(rng.randrange(0,11))]
  verify(2,N,menu)
# General b singleton touched only, with arbitrary number of rows but arity<=2.
for b,N in ((1,1),(1,2),(1,3),(3,1),(3,2),(3,3),(3,4),(4,2),(4,3),(4,4)):
 R=rawsets(N)
 for _ in range(100):
  menu=[(rng.choice(R),rng.choice([0]+[1<<i for i in range(b)])) for _ in range(rng.randrange(0,12))]
  verify(b,N,menu)
# Distinct physical rows, no diagnostic row but a pure token because two failed
# color1 channels carry parity-free relation and a color0 success supplies phase:
# r0 color0 singleton, r1 color1 singleton, bridge color0 on r1,r2,
# bridge color0 on r0,r2. Token (0,1,empty,empty) identifies e=1 with no
# row touched by nonempty channels of both colors.
menu=[((0,),1),((1,),2),((0,2),1),((1,2),1)]
h,tv=labels(2,3,menu)
t=(0,2,-1,-1)
assert h[0][t]==0 and h[1][t]>0
assert b2formula(3,menu)==tv
print(dict(cnt),"bridge_TV",tv,"bridge counts",h[0][t],h[1][t])
