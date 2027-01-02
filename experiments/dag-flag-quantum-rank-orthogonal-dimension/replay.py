"""Exact literal full reduced-matrix tests of simplicial-flag quantum rank.
All density entries rational; analytic proof covers arbitrary complex Gram matrices."""
from collections import defaultdict, Counter, deque
from itertools import combinations, permutations, product
from fractions import Fraction as Q

def simplices(facets):
 d=len(facets[0])-1
 assert d>=2 and all(len(f)==d+1 for f in facets)
 return [tuple(sorted({tuple(sorted(x)) for f in facets for x in combinations(f,j+1)}))
         for j in range(d+1)]
def flags_of(facets):
 return tuple(sorted({tuple(tuple(sorted(w[:j+1])) for j in range(len(w)))
                      for f in facets for w in permutations(f)}))
def drop(h,j):return h[:j]+h[j+1:]
def shared(h,k):return any(a==b for a,b in zip(h,k))
def tables(flags,d):
 rows=[defaultdict(set) for _ in range(d+1)]
 for h in flags:
  for j in range(d+1):rows[j][drop(h,j)].add(h[j])
 return rows
def exact_isolation(facets):
 cols=simplices(facets);flags=flags_of(facets);S=set(flags);d=len(cols)-1
 rows=tables(flags,d);ambient=0;forbidden=free=0
 for h in product(*cols):
  assert (h in S)==all(drop(h,j) in rows[j] for j in range(d+1))
  ambient+=1
 for h,k in combinations(flags,2):
  same=[h[j]==k[j] for j in range(d+1)]
  if not any(same):free+=1;continue
  j=next(j for j in range(d+1) if same[j] and
         ((j>0 and not same[j-1]) or (j<d and not same[j+1])))
  common=rows[j][drop(h,j)]&rows[j][drop(k,j)]
  assert common=={h[j]}
  assert drop(h,j)!=drop(k,j)
  forbidden+=1
 return flags,ambient,forbidden,free

def proper_color(flags,colors):
 rows=defaultdict(set)
 for h,c in zip(flags,colors):
  for j,a in enumerate(h):
   assert c not in rows[j,a],(h,c,j)
   rows[j,a].add(c)
 return len(set(colors))
def greedy(flags):
 used=defaultdict(set);cs=[]
 for h in flags:
  forbidden=set().union(*(used[j,a] for j,a in enumerate(h)))
  c=next(c for c in range(len(flags)) if c not in forbidden)
  cs.append(c)
  for j,a in enumerate(h):used[j,a].add(c)
 return cs

def exact_gram_marginals(flags,cs,weights,b=None):
 # Gram of sqrt(weight)*coordinate vectors; require constant weights within each
 # color, so all actual nonzero entries are rational and PSD exactly.
 colors=defaultdict(list)
 for h,c,w in zip(flags,cs,weights):
  if w:colors[c].append((h,w))
 sigma={}
 for group in colors.values():
  w=group[0][1];assert all(v==w for h,v in group)
  for h,_ in group:
   for k,_ in group:sigma[h,k]=w
 assert sum(v for (h,k),v in sigma.items() if h==k)==1
 d=len(flags[0])-1
 actual=[defaultdict(Q) for j in range(d+1)]
 want=[defaultdict(Q) for j in range(d+1)]
 for h,w in zip(flags,weights):
  for j in range(d+1):want[j][drop(h,j),drop(h,j)]+=w
 for (h,k),v in sigma.items():
  for j in range(d+1):
   if h[j]==k[j]:actual[j][drop(h,j),drop(k,j)]+=v
 # Sparse full tensor reductions, not compact support-only matrices:
 # all omitted indices are exactly zero unless explicitly accumulated here.
 for j in range(d+1):
  assert {k:v for k,v in actual[j].items() if v}=={k:v for k,v in want[j].items() if v}
  if b is not None:assert {k:v for k,v in want[j].items() if v}==b[j]
 return len(colors),len(sigma),sum(h!=k for h,k in sigma)

def pure_complex_tests():
 cases=[
  [(0,1,2)],
  [(0,1,2),(0,1,3),(0,1,4)], # nonmanifold edge
  [(0,1,2),(0,3,4),(5,6,7)], # same vertex and disconnected
  [(0,1,2,3),(0,1,2,4)],
  [(0,1,2,3),(0,1,4,5)],
  [tuple(range(5))],
  [tuple(range(5)),(0,1,2,3,5)],
  [tuple(range(6))]]
 totals=[0]*6
 for facets in cases:
  flags,n,f,a=exact_isolation(facets)
  cs=greedy(flags);proper_color(flags,cs)
  rank,entries,coh=exact_gram_marginals(flags,cs,[Q(1,len(flags))]*len(flags))
  assert rank==len(set(cs))
  totals=[x+y for x,y in zip(totals,[len(flags),n,f,a,entries,coh])]
 print('general d2..5 pure complexes',len(cases),'flags, ambient, isolated, free, Gram entries, coherence',totals)

def oriented_flags(faces,sgn):
 return [((v,),tuple(sorted((v,f[(j+sgn)%3]))),tuple(sorted(f)))
         for f in faces for j,v in enumerate(f)]
def suspension(m):
 return [f for i in range(m) for f in [(m,i,(i+1)%m),(m+1,(i+1)%m,i)]]
def susp_cols(m):
 if m==3:return [3,0,1,0,2,1,2,0,3,1,2,3,0,1,2,2,3,0]
 return [x % m for i in range(m) for x in [i,i+3,i+2,i,i+1,i+2]]
def perm_flag(h,perm):
 return tuple(tuple(sorted(perm.get(a,a) for a in face)) for face in h)
def actual_surface_fiber(faces):
 p=oriented_flags(faces,1);n=oriented_flags(faces,-1);H=p+n;N=len(H)
 assert set(H)==set(flags_of([tuple(sorted(f)) for f in faces]))
 rows=tables(H,2);sign={h:1 for h in p}|{h:-1 for h in n}
 # Every actual pair row exactly two flag extensions, with opposite signs.
 for j in range(3):
  assert all(len(v)==2 for v in rows[j].values())
 pairs=defaultdict(list)
 for h in H:
  for j in range(3):pairs[j,drop(h,j)].append(h)
 adj=defaultdict(set)
 for r in pairs.values():
  assert len(r)==2 and sign[r[0]]==-sign[r[1]]
  adj[r[0]].add(r[1]);adj[r[1]].add(r[0])
 seen={H[0]};queue=deque(seen)
 while queue:
  h=queue.popleft()
  for k in adj[h]-seen:seen.add(k);queue.append(k)
 assert len(seen)==N
 b=[{(r,r):Q(2,N) for r in rows[j]} for j in range(3)]
 return p,n,b

def tet():
 faces=[(0,1,2),(0,3,1),(0,2,3),(1,3,2)]
 p,n,b=actual_surface_fiber(faces)
 cpos=[0,1,2,1,3,2,3,0,2,0,1,3]
 assert proper_color(p,cpos)==4
 # Negative orientation under odd vertex permutation, actual full simplices mapping.
 cmap={perm_flag(h,{0:1,1:0}):c for h,c in zip(p,cpos)}
 assert set(cmap)==set(n)
 cneg=[cmap[h] for h in n];assert proper_color(n,cneg)==4
 for H,cs in [(p,cpos),(n,cneg)]:
  rank,entries,coh=exact_gram_marginals(H,cs,[Q(1,12)]*12,b)
  assert rank==4 and coh>0
 # Full six-color actual flags, outgoing then incoming at each oriented vertex.
 cfull=[0,1,2,3,4,5,4,2,3,0,1,5,3,5,1,0,2,4,0,4,5,1,3,2]
 H=[h for pp,nn in zip(p,n) for h in (pp,nn)]
 assert proper_color(H,cfull)==6
 # At uniform positive weight, color Gram rational; nonuniform interior uses
 # exact unit vectors times square roots, not necessarily rational if mixing weights.
 rank,entries,coh=exact_gram_marginals(H,cfull,[Q(1,24)]*24,b)
 assert rank==6 and coh>0
 # Verify every vertex and face local endpoint clique size exactly 3; also
 # enumerate all cliques of 12-flag conflict graph for a stronger finite check.
 for j in (0,2):assert set(Counter(h[j] for h in p).values())=={3}
 cliques=[]
 for mask in range(1,1<<12):
  ids=[i for i in range(12) if mask>>i&1]
  if all(shared(p[i],p[k]) for i,k in combinations(ids,2)):cliques.append(ids)
 assert max(map(len,cliques))==3
 # actual transition zero masks between faces; forced row/column singleton
 # entries and their unique completion; cycle permutation contradiction.
 def mat(i,j):
  return tuple(tuple(int(shared(p[3*i+a],p[3*j+b])) for b in range(3)) for a in range(3))
 M1=((1,0,1),(0,0,1),(0,0,0)); M2=((1,0,0),(0,0,0),(1,1,0))
 assert mat(0,1)==mat(1,2)==M1 and mat(0,2)==M2
 for M in (M1,M2):
  perms=[pi for pi in permutations(range(3)) if all(not M[i][pi[i]] for i in range(3))]
  assert perms==[(1,0,2)]
  row=next(i for i in range(3) if sum(M[i])==2)
  col=next(j for j in range(3) if sum(M[i][j] for i in range(3))==2)
  assert row!=perms[0].index(col) and perms[0][row]!=col
 pi=(1,0,2);assert tuple(pi[pi[i]] for i in range(3))!=(1,0,2)
 # Robust constants squared to avoid floating comparisons.
 delta=Q(1,10**8);eps=3*delta/2
 assert Q(1,24)-46*delta>Q(1,48)
 assert eps<Q(1,8000)**2
 assert 48*(delta+Q(1,4000))<Q(1,40)
 assert Q(9,8)**2<2
 print('tetra exact ranks 4,6; endpoint graph clique number',max(map(len,cliques)),
       'cliques',len(cliques),'forced monomial masks and robust 1e-8 PASS')

def suspensions():
 tot=[0]*4
 for m in [3,4,5,6,7,8,9,12,16,24,32,64,128,256]:
  faces=suspension(m);p,n,b=actual_surface_fiber(faces);D=max(m,4);cs=susp_cols(m)
  assert proper_color(p,cs)==D
  # reflection equator i→−i (mod m), both apices fixed; actual face and flag labels
  cmap={perm_flag(h,{i:(-i)%m for i in range(m)}):c for h,c in zip(p,cs)}
  assert set(cmap)==set(n)
  neg=[cmap[h] for h in n];assert proper_color(n,neg)==D
  assert max(Counter(h[0] for h in p).values())==D
  assert max(Counter(h[0] for h in p+n).values())==2*D
  # Every actual pair matrix target: endpoints and 3 interior rational tables.
  for t in [-Q(1),Q(1),-Q(1,2),Q(0),Q(2,3)]:
   H=p+n;C=cs+[x+D for x in neg];w=[(1+t)/len(H)]*len(p)+[(1-t)/len(H)]*len(n)
   rank,entries,coh=exact_gram_marginals(H,C,w,b)
   assert rank==(D if abs(t)==1 else 2*D) and coh>0
   tot=[a+b for a,b in zip(tot,[1,len(H),entries,coh])]
 print('suspension exact panels, flags, Gram entries, coherence',tot)

pure_complex_tests();tet();suspensions()
print('PASS')

# Actual convex cubical complexes, not triangulated or arbitrary incidence masks.
def cube_faces(cubes,maxdim):
 cells=[set() for _ in range(maxdim+1)]
 for c in cubes:
  options=[[(a,b),(a,a),(b,b)] if a<b else [(a,a)] for a,b in c]
  for f in product(*options):
   j=sum(a<b for a,b in f)
   assert j<=maxdim;cells[j].add(f)
 return [tuple(sorted(C)) for C in cells]
def contains(a,b): # a geometrically inside b
 return all(c<=x<=y<=e for (x,y),(c,e) in zip(a,b))
def cube_flags(cols):
 out=[(a,) for a in cols[0]]
 for j in range(1,len(cols)):
  out=[h+(b,) for h in out for b in cols[j] if contains(h[-1],b)]
 return out
def cubical():
 cube=((0,1),)*3
 cases=[
  [((0,1),(0,1)),((1,2),(0,1))],
  [[(0,0) if j==i else (0,1) for j in range(3)] for i in range(3)]+
  [[(1,1) if j==i else (0,1) for j in range(3)] for i in range(3)],
  [cube,((1,2),(0,1),(0,1))],
  [((0,1),)*4]]
 count=[0]*5
 for case in cases:
  d=sum(a<b for a,b in case[0]);cols=cube_faces(case,d);flags=cube_flags(cols)
  S=set(flags);rows=tables(flags,d);c=0;isol=free=0
  for h in product(*cols):
   assert (h in S)==all(drop(h,j) in rows[j] for j in range(d+1));c+=1
  for h,k in combinations(flags,2):
   same=[h[j]==k[j] for j in range(d+1)]
   if not any(same):free+=1;continue
   j=next(j for j in range(d+1) if same[j] and
        ((j>0 and not same[j-1]) or (j<d and not same[j+1])))
   assert rows[j][drop(h,j)]&rows[j][drop(k,j)]=={h[j]};isol+=1
  cs=greedy(flags);proper_color(flags,cs)
  _,_,coh=exact_gram_marginals(flags,cs,[Q(1,len(flags))]*len(flags))
  count=[a+b for a,b in zip(count,[len(flags),c,isol,free,coh])]
 print('actual cubical complexes',len(cases),'flags, ambient, isolated, free, coherence',count,'PASS')
cubical()
