from itertools import permutations
from collections import Counter,defaultdict
from math import gcd
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
PERMS=[p for p in permutations(range(4)) if sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2]
P={(f,g):[p for p in PERMS if p[f]==g] for f in range(4) for g in range(4)}
def build(n,recs,d=1,shift=None):
 shift=shift or [0]*len(recs)
 N=n*d;p=list(range(6*N));vp=list(range(4*N));ep=list(range(12*N));graph=defaultdict(set)
 def find(P,x):
  while P[x]!=x:P[x]=P[P[x]];x=P[x]
  return x
 def union(P,x,y):P[find(P,x)]=find(P,y)
 for (i,f,j,g,perm),h in zip(recs,shift):
  for k in range(d):
   a=k*n+i;b=((k+h)%d)*n+j
   graph[a].add(b);graph[b].add(a)
   for z,(u,v) in enumerate(E):
    if f in (u,v):continue
    q=E.index(tuple(sorted((perm[u],perm[v]))))
    union(p,6*a+z,6*b+q)
    for a0,u0 in enumerate((u,v)):
     b0=E[q].index(perm[u0]);union(ep,12*a+2*z+a0,12*b+2*q+b0)
   for u in range(4):
    if u!=f:union(vp,4*a+u,4*b+perm[u])
 # connectivity
 seen={0};todo=[0]
 for x in todo:
  for y in graph[x]:
   if y not in seen:seen.add(y);todo.append(y)
 if len(seen)!=N:return
 if any(find(ep,12*i+2*k)==find(ep,12*i+2*k+1) for i in range(N) for k in range(6)):return
 roots={};vroot={};rows=[];vr=[]
 for i in range(N):
  rows.append([roots.setdefault(find(p,6*i+k),len(roots)) for k in range(6)])
  vr.append([vroot.setdefault(find(vp,4*i+k),len(vroot)) for k in range(4)])
 deg=Counter(sum(rows,[]));nc=Counter(sum(vr,[]));ends={}
 for i,row in enumerate(rows):
  for k,e in enumerate(row):
   u,v=E[k];vs=tuple(sorted((vr[i][u],vr[i][v])))
   if e in ends and ends[e]!=vs:raise Exception()
   ends[e]=vs
 linkverts=Counter()
 for vs in ends.values():
  for v in vs:linkverts[v]+=1
 # exact connected links by face-generated corners, orientable all odd faces; Euler.
 chis={v:linkverts[v]-nc[v]//2 for v in nc}
 if any(nc[v]%2 or chis[v]%2 for v in nc):return
 return rows,deg,chis

recs=[(2,1,0,2,(3,2,0,1)),(1,1,2,0,(1,0,2,3)),(0,0,2,2,(2,3,1,0)),(1,0,2,3,(3,2,0,1)),(0,3,1,3,(0,2,1,3)),(1,2,0,1,(0,2,1,3))]
shifts=[2,2,2,2,0,1]
assert sorted((i,f) for i,f,j,g,p in recs for i,f in [(i,f),(j,g)])==[(i,f) for i in range(3) for f in range(4)]
assert all(p in P[f,g] for i,f,j,g,p in recs)
br,bd,bc=build(3,recs)
rows,deg,chis=build(3,recs,3,shifts)

assert br==[[0,1,2,0,3,2],[1,0,2,0,0,2],[0,2,3,0,2,0]]
assert bd=={0:8,1:2,2:6,3:2} and bc=={0:2}
assert rows==[[0,1,2,0,3,4],[1,0,4,0,0,4],[0,5,3,0,5,0],[0,1,4,0,3,5],[1,0,5,0,0,5],[0,2,3,0,2,0],[0,1,5,0,3,2],[1,0,2,0,0,2],[0,4,3,0,4,0]]
assert deg=={0:24,1:6,2:6,3:6,4:6,5:6} and chis=={0:-6}
ownerbase={};deck={}
for i,row in enumerate(rows):
 for k,e in enumerate(row):
  b=br[i%3][k]
  assert ownerbase.setdefault(e,b)==b
  assert deck.setdefault(e,rows[(i+3)%9][k])==rows[(i+3)%9][k]
assert deck=={0:0,1:1,2:4,3:3,4:5,5:2}
ns=Counter(ownerbase.values()); assert ns=={0:1,1:1,2:3,3:1}
from fractions import Fraction as F
alloc=[]
for row in rows:
 for v in range(4):
  corner=sum(F(2,deg[row[k]]) for k,(a,b) in enumerate(E) if v in (a,b))
  assert corner<=F(3,4)
  alloc.append(corner)
assert max(alloc)==F(3,4)
impossible=saturated=0
for i,row in enumerate(rows):
 for k in range(3):
  cnt=Counter(ownerbase[e] for e in (row[k],row[k+3]))
  contrib=[F(3*a,ns[e]) for e,a in cnt.items()]
  assert all(c.denominator==1 for c in contrib)
  if any(c>2 for c in contrib):impossible+=1
  else:
   assert all(c==2 for c in contrib);saturated+=1
print("actual topology and allocation",len(rows),dict(deg),chis,len(alloc),max(alloc),impossible,saturated)

patterns=[]
for i,row in enumerate(rows):
 for k,e in enumerate(row):
  if e==1:
   u,v=E[k];w,z=[x for x in range(4) if x not in (u,v)]
   perm=[w,z,u,v]; role=[]
   for a,b in E:
    pair=tuple(x for x in range(4) if x not in (perm[a],perm[b]))
    role.append(ownerbase[row[E.index(pair)]])
   patterns.append(tuple(role))
assert Counter(patterns)=={(1,0,2,3,0,2):3,(1,0,2,0,0,2):3}
checks=0
for i in range(20):
 lo=F(3,2)+F(i,20);hi=lo+F(1,20)
 bounds={0:(F(1),F(21,20)),1:(lo,hi),2:(lo,hi),3:(1+1/(hi+F(1,2)),1+1/(lo+F(1,2)))}
 for pat in set(patterns):
  (r,R),(a,A),(b,B),(o,O),(c,C),(d,D)=[bounds[j] for j in pat]
  N=a*b+c*d+r*(a*c+b*d)-(R*R-1)*O
  D1=R*R+A*A+D*D+2*R*A*D-1
  D2=R*R+B*B+C*C+2*R*B*C-1
  assert N>0 and 4*N*N>F(11,10)*D1*D2
  checks+=1
print("all-C upper-face failure",checks,Counter(patterns))

# Integer shifts with exactly the same three-sheet reduction, and all odd-sheet lifts.
integer_shifts=(-1,2,2,2,0,1)
assert [h%3 for h in integer_shifts]==shifts
adj=defaultdict(list);edgeid=0
for h,(i,f,j,g,p) in enumerate(recs):
 for k,(a,b) in enumerate(E):
  if f in (a,b):continue
  l=E.index(tuple(sorted((p[a],p[b]))))
  adj[i,k].append(((j,l),h,1,edgeid))
  adj[j,l].append(((i,k),h,-1,edgeid))
  edgeid+=1
visited=set();winding={}
for x in sorted(adj):
 if x in visited:continue
 coeff=[0]*6;y=x;previous=None
 while y not in visited:
  visited.add(y)
  z,h,sign,eid=next(t for t in adj[y] if t[3]!=previous)
  coeff[h]+=sign
  previous,y=eid,z
 assert y==x
 winding[br[x[0]][x[1]]]=sum(a*b for a,b in zip(coeff,integer_shifts))
assert winding=={0:-2,1:1,2:0,3:-1}
for p in range(3,102,2):
 r,dg,ch=build(3,recs,p,integer_shifts)
 assert Counter(dg.values())==Counter([8*p,2*p,2*p]+[6]*p)
 assert ch=={0:6-4*p}
 assert all(sum(F(2,dg[row[k]]) for k,(a,b) in enumerate(E) if v in (a,b))<=F(3,4)
            for row in r for v in range(4))
print("odd-sheet family",winding,"50 odd lifts")
