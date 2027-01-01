from fractions import Fraction as F
from collections import defaultdict, Counter
from itertools import permutations,product
from functools import lru_cache

# Exact orthogonal signed permutation convention: matrix columns are signed images.
def comp(p,q):return tuple((1 if t>0 else -1)*p[abs(t)-1] for t in q)
def inv(p):
 q=[0]*len(p)
 for i,t in enumerate(p):q[abs(t)-1]=(1 if t>0 else -1)*(i+1)
 return tuple(q)
def neg(p):return tuple(-x for x in p)
def evaluate(w,rep,I):
 z=I
 for t in w:z=comp(z,rep[t] if t>0 else inv(rep[-t]))
 return z
def invert_word(w):return tuple(-t for t in w[::-1])
def normalize(n,rels,rep,mark):
 I=tuple(range(1,len(rep[mark])+1))
 rels=[tuple(w) for w in rels if w]
 for i in range(1,n+1):
  if not any(abs(t)==i for w in rels for t in w):rels.append((i,-i))
 copies=defaultdict(list);out=[];new_rep={};c=0
 for w in rels:
  ww=[]
  for t in w:
   c+=1;copies[abs(t)].append(c);new_rep[c]=rep[abs(t)];ww.append(c if t>0 else -c)
  out.append(tuple(ww))
 for ids in copies.values():
  out.extend((a,-b) for a,b in zip(ids,ids[1:]))
 tri=[]
 for w in out:
  while len(w)>3:
   c+=1;new_rep[c]=evaluate(w[:2],new_rep,I);tri.append((-c,w[0],w[1]));w=(c,)+w[2:]
  tri.append(w)
 assert all(1<=len(w)<=3 for w in tri)
 counts=Counter(abs(t) for w in tri for t in w)
 assert set(counts)==set(range(1,c+1)) and max(counts.values())<=3
 assert all(evaluate(w,new_rep,I)==I for w in tri)
 assert new_rep[copies[mark][0]]==rep[mark]
 return c,tri,new_rep,copies[mark][0],counts

def base(j):return (('b',0,0),('b',j,1),('b',j,2))
def make(k,words,rep,I):
 # Ordinary base edge chart, generator traversal H=rep(generator)^-1.
 H={}
 def put(a,b,u):
  assert a!=b
  if (a,b) in H:assert H[a,b]==u
  H[a,b]=u;H[b,a]=inv(u)
 for j in range(1,k+1):
  a,b,c=base(j);put(a,b,I);put(b,c,inv(rep[j]));put(c,a,I)
 Fg=[];sgn=[];idx=[];Tlist=[]
 for i,w in enumerate(words):
  path=[]
  for t in w:
   b,v,z=base(abs(t));path.extend([b,v,z] if t>0 else [b,z,v])
  L=len(path);assert L>=3
  T=[];pref=I;ap=('z',i,0)
  for l,b in enumerate(path):
   a=('a',i,l);aa=('a',i,(l+1)%L);bb=path[(l+1)%L]
   assert b!=bb;h=H[b,bb]
   put(a,b,I);put(aa,bb,I);put(a,aa,h);put(a,bb,h)
   put(ap,a,pref);pref=comp(h,pref);put(ap,aa,pref)
   T.extend([((a,aa,bb),-1),((a,bb,b),-1),((ap,a,aa),1)])
  assert pref==I
  for tri,sz in T:
   Tlist.append(tri)
   a,b,c=tri;assert comp(H[b,c],H[a,b])==H[a,c]
   for pi in permutations(range(3)):
    a,b,c=(tri[j] for j in pi)
    Fg.append((frozenset([a]),frozenset([a,b]),frozenset([a,b,c])))
    sgn.append(sz*(-1)**sum(pi[x]>pi[y] for x in range(3) for y in range(x+1,3)));idx.append(i)
  assert Counter(sgn[j] for j,o in enumerate(idx) if o==i)=={1:27*len(w),-1:27*len(w)}
 assert len(Fg)==len(set(Fg))
 R=defaultdict(list)
 for i,f in enumerate(Fg):
  for j in range(3):R[j,f[:j]+f[j+1:]].append(i)
 delta={}
 for j in range(1,k+1):
  B=base(j)
  for a,b in zip(B,B[1:]+B[:1]):
   ed=frozenset([a,b])
   for v,s in [(a,1),(b,-1)]:delta[2,(frozenset([v]),ed)]=(j,s)
 assert len(delta)==6*k and set(delta)<=set(R)
 D=defaultdict(list)
 cols=[tuple(w.count(j)-w.count(-j) for j in range(1,k+1)) for w in words]
 for key,ii in R.items():
  if key in delta:
   j,s=delta[key]
   assert tuple(sum(sgn[t] for t in ii if idx[t]==i) for i in range(len(words)))==tuple(s*a[j-1] for a in cols)
  else:
   assert len(ii)==2
   u,v=ii;assert idx[u]==idx[v] and sgn[u]==-sgn[v];D[u].append(v);D[v].append(u)
 for i in range(len(words)):
  root=idx.index(i);seen={root};stack=[root]
  while stack:
   for z in D[stack.pop()]:
    if z not in seen:seen.add(z);stack.append(z)
  assert seen=={j for j,o in enumerate(idx) if o==i}
 # Genuine full original simplicial alphabet.
 V={next(iter(f[0])) for f in Fg};E={f[1] for f in Fg};Ts={f[2] for f in Fg}
 assert len(Tlist)==len(Ts) and {(frozenset([a,b])) for a,b in H}==E
 assert max(len(ii) for ii in R.values())<=6
 return Fg,sgn,idx,R,delta,cols,H,V,E,Ts

# exact local projection identities on actual triangle transport blocks.
def add(A,B,s=F(1)):
 C=A.copy()
 for ij,(h,v) in B.items():
  if ij in C:
   g,a=C[ij]
   assert g==h;a+=s*v
   if a:C[ij]=(h,a)
   else:del C[ij]
  elif v:C[ij]=(h,s*v)
 return C
def mult(A,B):
 C={}
 for (i,k),(h,a) in A.items():
  for (l,j),(g,b) in B.items():
   if k==l:C=add(C,{(i,j):(comp(h,g),a*b)})
 return C
@lru_cache(None)
def edge_proj(h,I):
 for t in (1,-1):
  Qp={(0,0):(I,F(1,5)),(1,1):(I,F(4,5)),(1,0):(h,F(2*t,5)),(0,1):(inv(h),F(2*t,5))}
  assert mult(Qp,Qp)==Qp
 return True
def triangle_proj(a,b,c,I):
 # a=0→1,b=1→2,c=0→2; idempotence iff b a=c.
 T={(i,i):(I,F(1,3)) for i in range(3)}
 for i,j,h in [(0,1,a),(1,2,b),(0,2,c)]:
  T[j,i]=(h,F(1,3));T[i,j]=(inv(h),F(1,3))
 if comp(b,a)!=c:return False
 return mult(T,T)==T

def verify(n,rel,rep,mark,yes):
 I=tuple(range(1,len(rep[mark])+1))
 k0,rel,rep,mark,counts=normalize(n,rel,rep,mark)
 r=len(rel);k=k0+r;words=[];m=(0,)*k0+(1,)*r
 for i,w in enumerate(rel):
  g=k0+i+1;rep[g]=I
  words.extend([w+(g,g),invert_word(w)+(g,g),(g,)])
 Fg,c,idx,R,delta,cols,H,V,E,Ts=make(k,words,rep,I)
 assert len(Fg)==54*sum(map(len,words))
 assert len(V)-len(E)+len(Ts)==1-k+3*r
 def grade(u):return tuple(sum(a[j]*t for a,t in zip(cols,u)) for j in range(k))
 u0=[v for i in range(r) for v in (0,0,1)]
 u1=[v for i in range(r) for v in (F(1,8),F(1,8),F(1,2))]
 assert grade(u0)==grade(u1)==m
 assert [u for u in product(range(3),repeat=3) if 2*u[0]+2*u[1]+u[2]==1]==[(0,0,1)]
 z=[0 if s==1 else 2 for s in c]
 tar={key:sum(z[i] for i in ii)+(m[delta[key][0]-1]*delta[key][1] if key in delta else 0) for key,ii in R.items()}
 for key,b in tar.items():
  if key not in delta:assert b==2
  else:
   j,o=delta[key]
   assert b==(2*counts[j] if j<=k0 else (1 if o==1 else 9))
 assert set(tar.values())<={1,2,4,6,9}
 def full(u):
  W={f:b+s*u[i] for f,b,s,i in zip(Fg,z,c,idx)}
  out=defaultdict(F)
  for f,v in W.items():
   for j in range(3):out[j,f[:j]+f[j+1:]]+=v
  assert dict(out)==tar
  return W
 assert min(full(u0).values())==0 and max(full(u0).values())==2
 assert 0<min(full(u1).values()) and max(full(u1).values())<2
 # Actual barycentric edges from the actual three pair-margin row set.
 hb={}
 def anchor(F):return min(F)
 for _,(F0,G0) in R:
  assert F0<G0;a,b=anchor(F0),anchor(G0);h=I if a==b else H[a,b]
  hb[F0,G0]=h;hb[G0,F0]=inv(h)
 for F0,G0,T in Fg:assert comp(hb[G0,T],hb[F0,G0])==hb[F0,T]
 for ed in E:
  a,b=tuple(ed);A=frozenset([a]);B=frozenset([b])
  assert comp(hb[ed,B],hb[A,ed])==H[a,b]
 # Marker original and six-edge barycentric loop: exact same holonomy.
 a,b,d=base(mark);h=comp(H[d,a],comp(H[b,d],H[a,b]))
 prefix=I
 for v,w in [(a,b),(b,d),(d,a)]:
  X=frozenset([v]);Y=frozenset([w]);ed=frozenset([v,w])
  prefix=comp(hb[ed,Y],comp(hb[X,ed],prefix))
 assert prefix==h==inv(rep[mark]) and (h==neg(I))==yes
 for a,b in H:edge_proj(H[a,b],I)
 for T in Ts:
  a,b,d=sorted(T);assert triangle_proj(H[a,b],H[b,d],H[a,d],I)
 # Marked 3-edge anti-triangle: opposite sign on diagonal closing path.
 a,b,d=base(mark)
 assert triangle_proj(H[a,b],H[b,d],neg(H[a,d]),I)==yes
 # Independent actual matrix test even on the negative marked case.
 import sympy as sy
 Dm=len(I);M=sy.eye(3*Dm)/3
 for i,j,h0 in [(0,1,H[a,b]),(1,2,H[b,d]),(0,2,neg(H[a,d]))]:
  P=sy.zeros(Dm)
  for col,t in enumerate(h0):P[abs(t)-1,col]=1 if t>0 else -1
  M[j*Dm:(j+1)*Dm,i*Dm:(i+1)*Dm]=P/3
  M[i*Dm:(i+1)*Dm,j*Dm:(j+1)*Dm]=P.T/3
 assert (M*M==M)==yes
 fullrows=len(V)*len(E)+len(V)*len(Ts)+len(E)*len(Ts)
 return [k0,r,k,len(V),len(E),len(Ts),len(Fg),len(R),len(hb)//2,fullrows-len(R),max(tar.values())]
cases=[
 ('central C2',1,[(1,1)],{1:(-1,)},1,True),
 ('J killed',1,[(1,1),(1,)],{1:(1,)},1,False),
 ('free unused generator',2,[(1,1)],{1:(-1,),2:(1,)},1,True),
 ('central C2 times S3',3,[(1,1),(2,2),(3,3,3),(2,3,2,3),(1,2,-1,-2),(1,3,-1,-3)],{1:(-1,-2,-3),2:(2,1,3),3:(2,3,1)},1,True)
]
out=[]
for label,*args in cases:
 a=verify(*args);out.append(a);print(label,a,flush=True)
print('TOTAL normalized generators/relators/base circles/original vertices,edges,triangles/flags/permitted rows/barycentric edges/omitted pair rows/max alphabet sum',list(map(sum,zip(*out))))
print('PASS literal gate, unique integer fibre, actual barycentric flat holonomy and marked projection test')
