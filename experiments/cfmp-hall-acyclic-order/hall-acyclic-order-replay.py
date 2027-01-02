#!/usr/bin/env python3
"""Exact independent certificate for a layered irreducible torus-boundary bundle
with beta1=2, taut ideal triangulation and no coorientable branching."""
import itertools
from collections import Counter,defaultdict
from fractions import Fraction as Q
E=list(itertools.combinations(range(4),2));ei={x:i for i,x in enumerate(E)}
P={(a,b):[p for p in itertools.permutations(range(4)) if p[a]==b and sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2] for a in range(4) for b in range(4)}
class UF:
 def __init__(self,n):self.p=list(range(n));self.s=[0]*n
 def root(self,x):return self.val(x)[0]
 def val(self,x):
  s=0
  while self.p[x]!=x:s^=self.s[x];x=self.p[x]
  return x,s
 def un(self,a,b,s):
  x,u=self.val(a);y,v=self.val(b)
  if x==y:return s==u^v
  self.p[x]=y;self.s[x]=u^v^s;return True
from collections import defaultdict
def inv(p):return tuple(p.index(i)for i in range(len(p)))
def surfpair(S,i,a,j,b,p):
 assert p[a]==b
 S[i,a]=(j,b,p);S[j,b]=(i,a,inv(p))
def initial(g):
 N=4*g;V={i:(0,i+1,i+2)for i in range(N-2)};edges=defaultdict(list)
 for i,w in V.items():
  for a in range(3):
   x,y=[w[k]for k in range(3)if k!=a];s=tuple(sorted((x,y)));edges[s].append((i,a))
 S={}
 for (x,y),l in edges.items():
  if len(l)==2:
   (i,a),(j,b)=l;p=tuple(V[j].index(V[i][k])if k!=a else b for k in range(3));surfpair(S,i,a,j,b,p)
 # boundary polygon side index t joins t→(t+1)%N. pair t=4r with4r+2 and t=4r+1 with4r+3 reversed
 for r in range(g):
  for t in [4*r,4*r+1]:
   u=t+2; x,y=t,(t+1)%N; z,w=u,(u+1)%N
   (i,a),=edges[tuple(sorted((x,y)))];(j,b),=edges[tuple(sorted((z,w)))]
   p=tuple(b if k==a else V[j].index(w if V[i][k]==x else z)for k in range(3));surfpair(S,i,a,j,b,p)
 return S
def isos(S,T,n):
 for j0 in range(n):
  for p0 in [(0,1,2),(1,2,0),(2,0,1)]:
   P0={0:(j0,p0)};rev={j0:0};todo=[0];ok=True
   for i in todo:
    j,h=P0[i]
    for a in range(3):
     u,b,p=S[i,a];v,c,q=T[j,h[a]]
     h2=tuple(q[h[p.index(x)]]for x in range(3))
     if h2[b]!=c:ok=False;break
     if u in P0:
      if P0[u]!=(v,h2):ok=False;break
     elif v in rev:ok=False;break
     else:P0[u]=(v,h2);rev[v]=u;todo.append(u)
    if not ok:break
   if ok and len(P0)==n:yield P0

def layer_flip(S,top,bottom,F,t,i,a):
 j,b,p=S[i,a]
 if i==j:return False
 # old i map surface vertex index directly to tetra label; old j shared maps, missing b maps3
 X={x:x for x in range(3)};Y={p[x]:x for x in range(3)if x!=a};Y[b]=3
 old={i:X,j:Y}
 # new top missing each old shared endpoint. orient according to outwards boundary
 U,V=[x for x in range(3)if x!=a]
 new={}
 for ii,u in [(i,U),(j,V)]:
  w=[k for k in range(4)if k!=u]
  if u%2:w[0],w[1]=w[1],w[0]
  new[ii]=(u,tuple(w))
 # connect tetra bottom to top trace or initial record
 for ii,missing,h in [(i,3,X),(j,a,Y)]:
  if top[ii] is None:bottom[ii]=(t,missing,tuple(h[x]for x in range(3)))
  else:
   P0,f,v=top[ii]
   q=[None]*4
   for x in range(3):q[v[x]]=h[x]
   q[f]=missing;q=tuple(q)
   assert q in P[f,missing],('parity-bottom',q)
   F.append((P0,f,t,missing,q))
 # remap remaining edge sides
 def conv(ii,aa):
  if ii not in old:return ii,aa,{x:x for x in range(3)}
  es={old[ii][x]for x in range(3)if x!=aa}
  for kk,(miss,w) in new.items():
   if es<=set(w):
    bb=next(k for k in range(3)if w[k]not in es);h={x:w.index(old[ii][x])for x in range(3)if x!=aa};h[aa]=bb
    return kk,bb,h
  raise Exception('edge')
 S2={}
 for (ii,aa),(kk,bb,p0)in S.items():
  if (ii,aa)>(kk,bb):continue
  if (ii,aa) in [(i,a),(j,b)]:continue
  I,A,H=conv(ii,aa);J,B,K=conv(kk,bb);q=[None]*3
  for x in range(3):q[H[x]]=K[p0[x]]
  surfpair(S2,I,A,J,B,tuple(q))
 # new shared edge a,3
 u,w=new[i];v,z=new[j];A=next(k for k in range(3)if w[k]not in (a,3));B=next(k for k in range(3)if z[k]not in (a,3))
 surfpair(S2,i,A,j,B,tuple(B if k==A else z.index(w[k])for k in range(3)))
 for ii,(missing,w)in new.items():top[ii]=(t,missing,w)
 S.clear();S.update(S2)
 return True

def close(top,bottom,iso,F):
 F=list(F)
 for ii,(jj,h)in iso.items():
  P0,f,v=top[ii];Q0,g,w=bottom[jj]
  q=[None]*4
  for x in range(3):q[v[x]]=w[h[x]]
  q[f]=g;q=tuple(q)
  assert q in P[f,g],('parity-close',q)
  F.append((P0,f,Q0,g,q))
 return F

FS=[(0, 0, 1, 3, (3, 0, 1, 2)), (0, 2, 1, 0, (2, 1, 0, 3)), (1, 1, 2, 1, (3, 1, 2, 0)), (2, 2, 4, 1, (0, 2, 1, 3)), (3, 0, 5, 3, (3, 0, 1, 2)), (4, 0, 5, 1, (1, 0, 2, 3)), (4, 2, 6, 3, (0, 1, 3, 2)), (3, 1, 6, 2, (0, 2, 1, 3)), (5, 2, 7, 3, (0, 1, 3, 2)), (6, 1, 7, 2, (1, 2, 3, 0)), (1, 2, 8, 3, (0, 1, 3, 2)), (2, 0, 8, 2, (2, 1, 0, 3)), (7, 0, 9, 3, (3, 0, 1, 2)), (5, 0, 9, 2, (2, 0, 3, 1)), (9, 1, 10, 3, (1, 3, 0, 2)), (6, 0, 10, 0, (0, 1, 3, 2)), (7, 1, 11, 3, (1, 3, 0, 2)), (10, 2, 11, 2, (3, 1, 2, 0)), (10, 1, 12, 3, (1, 3, 0, 2)), (9, 0, 12, 2, (2, 3, 1, 0)), (11, 0, 13, 3, (3, 0, 1, 2)), (12, 1, 13, 2, (0, 2, 1, 3)), (13, 0, 14, 3, (3, 0, 1, 2)), (12, 0, 14, 1, (1, 3, 0, 2)), (14, 0, 4, 3, (3, 2, 0, 1)), (11, 1, 3, 3, (0, 3, 2, 1)), (14, 2, 3, 2, (0, 3, 2, 1)), (13, 1, 2, 3, (2, 3, 1, 0)), (8, 0, 0, 1, (1, 0, 2, 3)), (8, 1, 0, 3, (2, 3, 1, 0))]
HISTORY=[(5, 1), (5, 0), (3, 1), (1, 2), (2, 1), (1, 1), (5, 2), (2, 2), (4, 2), (2, 2), (1, 0), (0, 2), (1, 2), (0, 2), (0, 1)]
ISO={0: (2, (2, 0, 1)), 5: (1, (2, 0, 1)), 1: (0, (0, 1, 2)), 2: (3, (1, 2, 0)), 4: (4, (1, 2, 0)), 3: (5, (1, 2, 0))}
TAUT=[1, 2, 1, 0, 1, 1, 0, 0, 0, 0, 2, 0, 0, 0, 1]

# Verify actual layered construction from oriented octagon fan:
S0=initial(2);S=S0.copy();top=[None]*6;bottom=[None]*6;F=[]
for t,(i,a) in enumerate(HISTORY):
 assert layer_flip(S,top,bottom,F,t,i,a)
 assert len(S)==18
 for (i,a),(j,b,p) in S.items():
  assert S[j,b]==(i,a,inv(p))
  assert sum(p[x]>p[y] for x in range(3) for y in range(x+1,3))%2==1
assert all(x is not None for x in top+bottom)
assert ISO in list(isos(S,S0,6))
assert close(top,bottom,ISO,F)==FS

n=15
# Actual edge and vertex quotient, orientation, no edge reversals
ed=UF(6*n);ve=UF(4*n);faces={}
for k,(i,a,j,b,p) in enumerate(FS):
 assert (i,a)not in faces and (j,b)not in faces and p in P[a,b]
 faces[i,a]=(j,b,p,k,1);faces[j,b]=(i,a,inv(p),k,-1)
 for c in range(4):
  if c!=a:assert ve.un(4*i+c,4*j+p[c],0)
 for s,(c,d)in enumerate(E):
  if a not in (c,d):assert ed.un(6*i+s,6*j+ei[tuple(sorted((p[c],p[d])))],p[c]>p[d])
assert len(faces)==4*n and len({ve.root(i)for i in range(4*n)})==1
edge=[ed.root(i)for i in range(6*n)];owners=sorted(set(edge));assert len(owners)==n
idx={e:i for i,e in enumerate(owners)}
# literal taut and link Euler
pi=Counter(edge[6*i+s]for i,j in enumerate(TAUT)for s in [j,5-j])
assert set(pi)==set(owners) and set(pi.values())=={2}
assert 2*len(owners)-3*n*2+4*n==0
# Exhaust exact coorientable branchings: each local directed tournament must
# be acyclic (equivalently, the four triples contain no directed 3-cycle).
checked=0;survivors=0
for m in range(1<<n):
 checked+=1
 good=True
 for i in range(n):
  bits=[((m>>idx[ed.root(6*i+s)])&1)^ed.val(6*i+s)[1]for s in range(6)]
  for a,b,c in itertools.combinations(range(4),3):
   u,v,w=[bits[ei[e]]for e in [(a,b),(b,c),(a,c)]]
   if u==v and u!=w:good=False;break
  if not good:break
 if good:survivors+=1
assert survivors==0
# Dual two-complex group presentation: kill dual spanning tree.
tree=set();seen={0}
while len(seen)<n:
 for k,(i,a,j,b,p) in enumerate(FS):
  if (i in seen)!=(j in seen):tree.add(k);seen|={i,j}
G={k:i for i,k in enumerate(k for k in range(len(FS))if k not in tree)}
assert len(G)==n+1
rows=[]
for o in owners:
 k=edge.index(o);i,s=divmod(k,6);u=next(x for x in range(4)if x not in E[s]);start=i,s,u
 R=[0]*(n+1);L=0
 while True:
  j,b,p,k,sg=faces[i,u]
  if k in G:R[G[k]]+=sg
  s=ei[tuple(sorted(p[x]for x in E[s]))];i=j;u=next(x for x in range(4)if x not in E[s]and x!=b);L+=1
  assert L<=6*n
  if (i,s,u)==start:break
 assert L==edge.count(o)
 rows.append(R)
def rank(A):
 A=[list(map(Q,r))for r in A];k=0
 for j in range(len(A[0])):
  p=next((i for i in range(k,len(A))if A[i][j]),None)
  if p is None:continue
  A[k],A[p]=A[p],A[k];z=A[k][j];A[k]=[v/z for v in A[k]]
  for i in range(k+1,len(A)):
   a=A[i][j];A[i]=[v-a*w for v,w in zip(A[i],A[k])]
  k+=1
 return k
assert rank(rows)==14
print("PASS 15 exact layered flips; 30 paired faces; one torus link; 15 edge owners and taut pi=2; beta1=2; coorientation assignments",checked,"survivors",survivors)
print("degrees",sorted(Counter(edge).values()))
