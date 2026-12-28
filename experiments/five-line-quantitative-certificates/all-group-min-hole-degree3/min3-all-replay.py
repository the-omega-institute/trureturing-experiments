from itertools import product,permutations,combinations,combinations_with_replacement
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from math import lcm
import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
import random
PERMS=list(permutations(range(3)))
def tabulate(E,mul):
 ix={a:i for i,a in enumerate(E)}
 return [[ix[mul(a,b)]for b in E]for a in E]


def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]


def dihedral(n):
 E=list(product(range(2),range(n)))
 return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1])%n))


def quaternion(n):
 E=list(product(range(2),range(2*n)))
 return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1]+n*x[0]*y[0])%(2*n)))


def permgroup(n,even=False):
 E=list(permutations(range(n)))
 if even:E=[p for p in E if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2==0]
 return E,tabulate(E,lambda a,b:tuple(a[b[i]]for i in range(n)))


def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))


def semi(p,k,lam):
 E=list(product(range(p),range(k)))
 return tabulate(E,lambda a,b:((a[0]+pow(lam,a[1],p)*b[0])%p,(a[1]+b[1])%k))


def heisenberg():
 E=list(product(range(3),repeat=3))
 return tabulate(E,lambda a,b:((a[0]+b[0])%3,(a[1]+b[1])%3,(a[2]+b[2]+a[0]*b[1])%3))


def jordan81():
 E=list(product(range(3),repeat=4))
 def m(x,y):
  a,b,c,t=x;d,e,f,u=y
  return ((a+d+t*e+t*(t-1)//2*f)%3,(b+e+t*f)%3,(c+f)%3,(t+u)%3)
 return tabulate(E,m)


def invs(M):return [row.index(0)for row in M]


def conjugate(M,inv,x,a):return M[M[x][a]][inv[x]]


def cyclic_sub(M,h):
 H={0};z=h
 while z!=0:H.add(z);z=M[z][h]
 return H


def push(M,w):
 a=Counter();b=Counter();c=Counter();d=Counter()
 for (x,y),v in w.items():
  a[x]+=v;b[y]+=v;c[M[x][y]]+=v;d[M[y][x]]+=v
 return a,b,c,d


def hnf_tester(M):
 """Actual zero-input signed pair rectangle lattice, deletion of total and
 one reverse row per conjugacy class. Retain exact unimodular row projection."""
 n=len(M);inv=invs(M);rep={}
 for g in range(n):
  if g not in rep:
   for x in range(n):rep[conjugate(M,inv,x,g)]=g
 extr=[g for g in range(n)if rep[g]!=g]
 def rr(a,b,j,rev):return int((M[b][a]if rev else M[a][b])==j)-int(a==j)-int(b==j)+int(j==0)
 X=np.array([[rr(a,b,j,False)for j in range(1,n)]+[rr(a,b,j,True)for j in extr]for a,b in product(range(1,n),repeat=2)],dtype=np.int64).T
 T=np.eye(X.shape[0],dtype=np.int64)
 while X.size:
  assert int(np.max(np.abs(X),initial=0))<10**7 and int(np.max(np.abs(T),initial=0))<10**7
  loc=np.argwhere(np.abs(X)==1)
  if not len(loc):break
  counts=np.count_nonzero(X,axis=0);i,j=map(int,loc[np.argmin(counts[loc[:,1]])])
  piv=X[i,:].copy()*X[i,j];pivt=T[i,:].copy()*X[i,j];coef=X[:,j].copy()
  for r in np.flatnonzero(coef):
   if r!=i:X[r,:]-=coef[r]*piv;T[r,:]-=coef[r]*pivt
  X=np.delete(np.delete(X,i,axis=0),j,axis=1);T=np.delete(T,i,axis=0)
 tests=[]
 if X.size:
  H=hermite_normal_form(Matrix(X.tolist()));assert H.rows==H.cols
  P=H.inv()*Matrix(T.tolist())
  for row in P.tolist():
   den=lcm(*(int(a.q)for a in row))
   if den>1:tests.append((den,[int(a*den)%den for a in row]))
 def signed(z):
  a,b,c,d=z;m=sum(a.values())
  assert sum(b.values())==sum(c.values())==sum(d.values())==m
  # Literal paired rectangle residual after signed anchor table.
  cs=c.copy();ds=d.copy();cs.subtract(a);cs.subtract(b);cs[0]+=m;ds.subtract(a);ds.subtract(b);ds[0]+=m
  assert all(sum(cs[i]for i in range(n)if rep[i]==g)==sum(ds[i]for i in range(n)if rep[i]==g)for g in set(rep.values()))
  v=[cs[j]for j in range(1,n)]+[ds[j]for j in extr]
  return all(sum(a*b for a,b in zip(row,v))%den==0 for den,row in tests)
 return signed


def normalized(vals):
 names=[];ids={}
 for v in vals:
  if v not in ids:ids[v]=len(names);names.append(v)
 return tuple(ids[v] for v in vals),tuple(names)


def endpoints(p,q):
 n=max(p)+1;m=max(q)+1
 out=[]
 for perm in PERMS:
  v=[0]*(n+m)
  for i,j in enumerate(perm):
   v[p[3*i+j]]+=1;v[n+q[3*i+j]]+=1
  out.append(tuple(v))
 return tuple(sorted(set(out)))


def independent_inverse(cols):
 # choose independent coordinate rows with a simultaneous Gauss-Jordan
 # elimination of the d column coordinates. Keep original row indices.
 d=len(cols);n=len(cols[0]);a=[[F(c[i]) for c in cols] for i in range(n)];ids=list(range(n))
 for j in range(d):
  k=next((k for k in range(j,n) if a[k][j]),None)
  if k is None:return None
  a[j],a[k]=a[k],a[j];ids[j],ids[k]=ids[k],ids[j]
  t=a[j][j];a[j]=[x/t for x in a[j]]
  for k in range(j+1,n):
   if a[k][j]:
    t=a[k][j];a[k]=[v-t*w for v,w in zip(a[k],a[j])]
 idx=ids[:d]
 mat=[[F(c[i]) for c in cols]+[F(j==k)for k in range(d)]for j,i in enumerate(idx)]
 for j in range(d):
  k=next(k for k in range(j,d)if mat[k][j]);mat[j],mat[k]=mat[k],mat[j]
  t=mat[j][j];mat[j]=[x/t for x in mat[j]]
  for k in range(d):
   if k!=j:
    t=mat[k][j];mat[k]=[v-t*w for v,w in zip(mat[k],mat[j])]
 return idx,[r[d:]for r in mat]


@lru_cache(None)
def all_hull_holes(p,q):
 E=endpoints(p,q);hits=set()
 # An integer convex combination cannot mix endpoint values across a
 # coordinate of range one. Split by such coordinates, repeatedly as
 # ranges shrink. This is an exact partition of possible integer witnesses.
 groups=[E]
 while groups:
  G=groups.pop()
  binary=[i for i in range(len(G[0]))if max(v[i]for v in G)-min(v[i]for v in G)==1]
  if binary:
   D={}
   for v in G:D.setdefault(tuple(v[i]for i in binary),[]).append(v)
   groups.extend(tuple(g) for g in D.values());continue
  if len(G)>1:hits.update(simplex_integer_points(G))
 return tuple(sorted(hits-set(E)))


def simplex_integer_points(E):
 hits=set()
 # Any lower-dimensional simplex of endpoints can be extended to a
 # full affine basis without altering its convex combination.
 base=E[0];basis=[]
 for v in E[1:]:
  c=[b-a for a,b in zip(base,v)]
  if independent_inverse(basis+[c]) is not None:basis.append(c)
 for k in [len(basis)+1] if basis else []:
  for simplex in combinations(E,k):
   base=simplex[0];cols=[[b-a for a,b in zip(base,v)]for v in simplex[1:]]
   ri=independent_inverse(cols)
   if ri is None:continue
   idx,mi=ri
   # Max/min selected coordinates over simplex are integer endpoints.
   for v in product(*(range(min(w[i]for w in simplex),max(w[i]for w in simplex)+1)for i in idx)):
    delta=[a-base[i]for a,i in zip(v,idx)]
    lam=[sum(a*b for a,b in zip(row,delta))for row in mi]
    if any(x<0 for x in lam)or sum(lam)>1:continue
    y=tuple(a+sum(c[j]*w for c,w in zip(cols,lam))for j,a in enumerate(base))
    if all(x.denominator==1 for x in y):hits.add(tuple(map(int,y)))
 return hits


def actual_holes(M,X,Y):
 p,fp=normalized([M[x][y]for x in X for y in Y])
 q,fq=normalized([M[y][x]for x in X for y in Y])
 out=[]
 for w in all_hull_holes(p,q):
  c=tuple(sorted(v for v,k in zip(fp,w[:len(fp)])for _ in range(k)))
  d=tuple(sorted(v for v,k in zip(fq,w[len(fp):])for _ in range(k)))
  out.append((c,d))
 return set(out)


def group_closure(M,S):
 H={0};stack=[0]
 while stack:
  x=stack.pop()
  for y in S:
   z=M[x][y]
   if z not in H:H.add(z);stack.append(z)
 return H

def expected(M,signed):
 n=len(M);inv=invs(M)
 I=[]
 for h in range(1,n):
  if M[h][h]==0:
   T=Counter((0,h))
   if signed((T,T,T,T)):I.append(h)
 oddinv=[]
 for h in range(1,n):
  H=cyclic_sub(M,h)
  if len(H)%2 and any(conjugate(M,inv,g,h)==inv[h]for g in range(n)):
   oddinv.append(h)
 comm=lambda a,b:M[M[a][b]][inv[M[b][a]]]
 W=group_closure(M,{comm(a,b)for a in range(n)for b in range(n)})
 gamma=group_closure(M,{comm(a,b)for a in range(n)for b in W})
 return I,oddinv,gamma

def run(name,M,full):
 n=len(M);signed=hnf_tester(M);I,oddinv,gamma=expected(M,signed)
 pred=2 if I else (3 if oddinv or len(gamma)%3==0 else 4)
 # Every left input multiset can be normalized to contain e by
 # x -> x a^-1, y -> a y; actual forward unchanged, reverse conjugated.
 triples=list(combinations_with_replacement(range(n),3));roots=[X for X in triples if X[0]==0]
 if full:pairs=((X,Y)for X in roots for Y in triples)
 else:
  rng=random.Random(n+len(name));pairs=((rng.choice(roots),rng.choice(triples))for _ in range(20000))
 checked=ambient=true=0;types=Counter();denom_controls=0
 for X,Y in pairs:
  out=actual_holes(M,X,Y)
  for C,D in out:
   ambient+=1
   if signed(tuple(map(Counter,(X,Y,C,D)))):
    true+=1;types[(len(set(X)),len(set(Y)))]+=1
    assert pred<=3,(name,X,Y,C,D,I,oddinv,len(gamma))
  checked+=1
 # Explicit positive controls for sampled groups: eligible degree2 plus one
 # identity cell, or cyclic h in gamma3. The HNF decides actual membership.
 if not full and pred<=3:
  if I:
   h=I[0];X=Y=(0,0,h);C=D=(0,0,h)
   # Degree2 hole plus unrelated identity can sometimes fill at degree3;
   # only count it if actual hull check says it is still a hole.
   if (C,D) in actual_holes(M,X,Y):
    assert signed(tuple(map(Counter,(X,Y,C,D))))
  if not I and len(gamma)%3==0:
   h=next(h for h in gamma if h and len(cyclic_sub(M,h))==3)
   X=(0,0,h);Y=tuple(sorted(cyclic_sub(M,h)));C=D=Y
   assert (C,D) in actual_holes(M,X,Y)
   assert signed(tuple(map(Counter,(X,Y,C,D))))
   denom_controls+=1
  if not I and oddinv:
   r=oddinv[0];inv=invs(M);s=next(g for g in range(n)if conjugate(M,inv,g,r)==inv[r])
   X=tuple(sorted((0,r,s)));Y=tuple(sorted((0,inv[r],s)))
   C=tuple(sorted((0,s,M[r][s])));D=tuple(sorted((0,s,M[inv[r]][s])))
   assert (C,D) in actual_holes(M,X,Y)
   assert signed(tuple(map(Counter,(X,Y,C,D))))
   denom_controls+=1
 # If pred=min3 and full sweep, an actual true degree3 hole must occur.
 if full and pred==3:assert true>0,name
 print(name,'n',n,'I0',len(I),'odd_inverters',len(oddinv),'gamma3',len(gamma),' predicted_min',pred if pred<4 else '>=4',
       'full_norm' if full else 'sample',checked,'ambient',ambient,'true',true,'types',dict(types),'extra_witnesses',denom_controls,flush=True)
 return checked,ambient,true,denom_controls

def support_controls():
 """Literal support templates for the proof's delicate even-group cases."""
 for name,M,a,c,z,truth in [
  ('V4-central-commuting',direct(cyclic(2),cyclic(2)),1,2,0,False),
  ('Q8-central-commuting',quaternion(2),2,1,0,True),
  ('Q8-central-crossed',quaternion(2),2,1,4,False)]:
  X=(0,a,c);Y=(z,M[c][z],M[a][z])
  P=(0,1,2);Q=(1,2,0)
  W={(X[i],Y[j]):F(1,2)for i in range(3)for j in (P[i],Q[i])}
  T=push(M,W)
  assert all(v.denominator==1 for row in T for v in row.values())
  target=tuple(Counter({v:int(k)for v,k in row.items()})for row in T)
  C,D=[tuple(sorted(v for v,k in row.items()for _ in range(k)))for row in target[2:]]
  assert (C,D) in actual_holes(M,X,Y)
  assert hnf_tester(M)(target)==truth
  assert (M[c][z]==M[z][c])==(z==0)
  print(name,'six-edge',C,D,'signed',truth,flush=True)
 M=cyclic(4);X=(0,1,2);Y=(0,3,2)
 W=((1,0,3),(2,2,0),(1,2,1))
 T=push(M,{(X[i],Y[j]):F(W[i][j],4)for i in range(3)for j in range(3)if W[i][j]})
 assert all(v.denominator==1 for row in T for v in row.values())
 target=tuple(Counter({v:int(k)for v,k in row.items()})for row in T)
 C,D=[tuple(sorted(v for v,k in row.items()for _ in range(k)))for row in target[2:]]
 assert (C,D) in actual_holes(M,X,Y) and not hnf_tester(M)(target)
 print('C4-order-four','seven-edge',C,D,'signed',False,flush=True)

if __name__=='__main__':
 support_controls()
 cases=[('C2',cyclic(2)),('C3',cyclic(3)),('C4',cyclic(4)),('V4',direct(cyclic(2),cyclic(2))),('C5',cyclic(5)),('C6',cyclic(6)),('C7',cyclic(7)),('C8',cyclic(8)),('C2xC4',direct(cyclic(2),cyclic(4))),('C9',cyclic(9)),('C3xC3',direct(cyclic(3),cyclic(3))),('C10',cyclic(10)),('C12',cyclic(12)),('C2xC2xC3',direct(direct(cyclic(2),cyclic(2)),cyclic(3))),('S3',dihedral(3)),('D8',dihedral(4)),('D10',dihedral(5)),('D12',dihedral(6)),('D14',dihedral(7)),('D16',dihedral(8)),('D18',dihedral(9)),('Q8',quaternion(2)),('Dic3',quaternion(3)),('Q16',quaternion(4)),('A4',permgroup(4,True)[1]),('C7:C3',semi(7,3,2)),('C7:C3 x C2',direct(semi(7,3,2),cyclic(2))),('Heisenberg27',heisenberg()),('Jordan81',jordan81())]
 totals=[0]*4
 for name,M in cases:
  r=run(name,M,len(M)<=21);totals=[a+b for a,b in zip(totals,r)]
 print('ALL EXACT PASS',totals,'hull cache',all_hull_holes.cache_info(),flush=True)
