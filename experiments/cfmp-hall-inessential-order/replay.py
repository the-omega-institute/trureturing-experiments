#!/usr/bin/env python3
"""Exact two-tet solid torus counterexample to inessential extension of Hall Proposition 2.16."""
import itertools as I
from collections import Counter
E=list(I.combinations(range(4),2));ei={e:i for i,e in enumerate(E)}
FS=[(0,0,0,1,(1,0,2,3)),(0,2,1,0,(1,3,0,2)),(0,3,1,1,(3,2,0,1)),(1,2,1,3,(1,2,3,0))]
def inv(p):return tuple(p.index(x)for x in range(len(p)))
class UF:
 def __init__(self,n):self.p=list(range(n));self.s=[0]*n
 def val(self,x):
  s=0
  while self.p[x]!=x:s^=self.s[x];x=self.p[x]
  return x,s
 def root(self,x):return self.val(x)[0]
 def un(self,a,b,d):
  x,s=self.val(a);y,t=self.val(b)
  if x==y:return s^t==d
  self.p[x]=y;self.s[x]=s^t^d;return True
n=2;ed=UF(6*n);vert=UF(4*n);faces={}
for k,(i,a,j,b,p) in enumerate(FS):
 assert p[a]==b and sum(p[x]>p[y]for x in range(4)for y in range(x+1,4))%2
 assert (i,a)not in faces and (j,b)not in faces
 faces[i,a]=(j,b,p,k,1);faces[j,b]=(i,a,inv(p),k,-1)
 for c in range(4):
  if c!=a:assert vert.un(4*i+c,4*j+p[c],0)
 for s,(c,d)in enumerate(E):
  if a not in (c,d):assert ed.un(6*i+s,6*j+ei[tuple(sorted((p[c],p[d])))],p[c]>p[d])
assert len(faces)==8 and len({vert.root(i)for i in range(8)})==1
edge=[ed.root(i)for i in range(12)];O=sorted(set(edge));assert len(O)==2
# Vertex link actual vertices are oriented endpoint classes of edges.
linkV=UF(24)
for i,a,j,b,p in FS:
 for c,d in E:
  if a in (c,d):continue
  s=ei[c,d];t=ei[tuple(sorted((p[c],p[d])))]
  for k,v in enumerate((c,d)):
   l=int(p[v]>min(p[c],p[d]))
   assert linkV.un(2*(6*i+s)+k,2*(6*j+t)+l,0)
V=len({linkV.root(i)for i in range(24)});assert (V,3*4*n//2,4*n)==(4,12,8)
# Link triangles connected via face transports, already asserted by one vertex class.
# Every edge link cycle verified explicitly; no edge orientation reversal.
idx={o:k for k,o in enumerate(O)}
survivors=[]
for m in range(4):
 bits=[[((m>>idx[ed.root(6*i+s)])&1)^ed.val(6*i+s)[1]for s in range(6)]for i in range(2)]
 cycles=[]
 for i in range(2):
  for a,b,c in I.combinations(range(4),3):
   u,v,w=[bits[i][ei[e]]for e in [(a,b),(b,c),(a,c)]]
   if u==v and u!=w:cycles.append((i,a,b,c))
 assert cycles, (m,bits)
# Dual group presentation: spanning tree is FS[1] linking tets 0 and 1.
tree={1};G={k:g+1 for g,k in enumerate(k for k in range(4)if k not in tree)}
rows=[]
for o in O:
 k=edge.index(o);i,s=divmod(k,6)
 a=next(x for x in range(4)if x not in E[s]);start=i,s,a
 R=[];length=0
 while True:
  j,b,p,k,sg=faces[i,a]
  if k in G:R.append(sg*G[k])
  s=ei[tuple(sorted(p[x]for x in E[s]))];i=j;a=next(x for x in range(4)if x not in E[s]and x!=b)
  length+=1;assert length<=12
  if (i,s,a)==start:break
 assert length==edge.count(o)
 rows.append(R)
print("relations",rows,"degrees",sorted(Counter(edge).values()))
assert rows==[[3,-2,1,2,3,3,-1,-2],[1]] or rows==[[1],[3,-2,1,2,3,3,-1,-2]]
r=next(r for r in rows if len(r)>1)
stack=[]
for v in r:
 if abs(v)==1:continue
 if stack and stack[-1]==-v:stack.pop()
 else:stack.append(v)
assert stack==[3,3,3,-2]
print("PASS two edge cycles, one orientable torus link, four coorientation masks all rejected, pi1 presentation Z")
orders=list(I.permutations(range(4)))
def middle(order,omit):return [x for x in order if x!=omit][1]
ordinary=[(u,v) for u in orders for v in orders if all(p[middle((u,v)[i],a)]==middle((u,v)[j],b) for i,a,j,b,p in FS)]
assert len(ordinary)==4 and ((2,1,0,3),(0,2,1,3)) in ordinary
print("PASS ordinary branching, exactly four order-pair solutions",ordinary)
