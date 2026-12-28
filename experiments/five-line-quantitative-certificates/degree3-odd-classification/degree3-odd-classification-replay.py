from itertools import product,permutations,combinations
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
def tabulate(E,mul):
 ix={x:i for i,x in enumerate(E)}
 return [[ix[mul(x,y)]for y in E]for x in E]
def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]
def dihedral(n):
 E=list(product(range(2),range(n)))
 return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1])%n))
def quaternion(n): # generalized quaternion order 4n; a^2n=1,b^2=a^n,b a b^-1=a^-1.
 E=list(product(range(2),range(2*n)))
 return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1]+n*x[0]*y[0])%(2*n)))
def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))
def unitri(n,p):
 ps=list(combinations(range(n),2));ix={v:i for i,v in enumerate(ps)}
 E=list(product(range(p),repeat=len(ps)))
 return tabulate(E,lambda a,b:tuple((a[ix[i,j]]+b[ix[i,j]]+sum(a[ix[i,k]]*b[ix[k,j]]for k in range(i+1,j)))%p for i,j in ps))
def group_closure(gens,M):
 H={0};stack=[0];gens=list(gens)
 while stack:
  a=stack.pop()
  for b in gens:
   c=M[a][b]
   if c not in H:H.add(c);stack.append(c)
 return H
def element_order(M,x):
 y=x;k=1
 while y!=0:y=M[y][x];k+=1
 return k

def conjugacy_reps(M,inv):
 n=len(M);rep={}
 for g in range(n):
  if g in rep:continue
  for x in range(n):rep[M[M[x][g]][inv[x]]]=g
 return rep,[i for i in range(n)if rep[i]!=i]
# Independent mass-three convex-hull enumeration. Enumerate every affinely
# independent subset of six literal matching endpoints, pick independent
# integer coordinates, enumerate their bounding box and solve rationally.
# Caratheodory ensures all integer points are visited. No structural theorem
# assumptions enter this convex-hull routine.
from itertools import combinations_with_replacement
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import random
def jordan81():
 E=list(product(range(3),repeat=4))
 def mul(x,y):
  a,b,c,t=x;d,e,f,u=y
  return ((a+d+t*e+(t*(t-1)//2)*f)%3,(b+e+t*f)%3,(c+f)%3,(t+u)%3)
 return tabulate(E,mul)
def semi(p,k,lam):
 E=list(product(range(p),range(k)))
 return tabulate(E,lambda x,y:((x[0]+pow(lam,x[1],p)*y[0])%p,(x[1]+y[1])%k))
def inv_gamma(M):
 inv=[row.index(0) for row in M];n=len(M)
 comm=lambda a,b:M[M[a][b]][inv[M[b][a]]]
 W=group_closure({comm(a,b)for a in range(n)for b in range(n)},M)
 gamma=group_closure({comm(a,b)for a in range(n)for b in W},M)
 return inv,W,gamma
def normalized(vals):
 names=[];ids={}
 for v in vals:
  if v not in ids:ids[v]=len(names);names.append(v)
 return tuple(ids[v] for v in vals),tuple(names)
PERMS=list(permutations(range(3)))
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
def predict(M,X,Y,inv,gamma=None):
 # Independently implement classification by group table. gamma=None ambient.
 if len(set(X))==2 and len(set(Y))==3:
  x=next(a for a in X if X.count(a)==2);x1=next(a for a in X if a!=x)
  h=M[inv[x]][x1];H={0,h,M[h][h]}
  if len(H)!=3 or M[M[h][h]][h]!=0 or gamma is not None and h not in gamma:return set()
  y=Y[0]
  if {M[t][y]for t in H}!=set(Y)or M[h][M[y][x]]!=M[M[y][x]][h]:return set()
  return {(tuple(sorted(M[x][v]for v in Y)),tuple(sorted(M[v][x]for v in Y)))}
 if len(set(Y))==2 and len(set(X))==3:
  return {(b,a)for a,b in predict(M,Y,X,inv,gamma)}
 if len(set(X))!=3 or len(set(Y))!=3:return set()
 x=X[0];H={M[t][inv[x]]for t in X}
 if len(H)!=3 or any(M[a][b]not in H for a in H for b in H)or gamma is not None and not H<=gamma:return set()
 g=M[x][Y[0]]
 if {M[M[inv[x]][a]][g]for a in H}!=set(Y)or any(M[a][g]!=M[g][a]for a in H):return set()
 Gs={M[a][g]for a in H}
 return {(tuple(sorted((a,a,b))),tuple(sorted((M[M[inv[x]][a]][x],M[M[inv[x]][a]][x],M[M[inv[x]][b]][x]))))for a in Gs for b in Gs if a!=b}
def ambient_predicted_all(M,inv,gamma=None):
 n=len(M);out=set()
 for h in range(1,n):
  if M[M[h][h]][h]!=0 or gamma is not None and h not in gamma:continue
  H={0,h,M[h][h]}
  for x in range(n):
   for z in range(n):
    if M[h][z]!=M[z][h]:continue
    y=M[z][inv[x]]
    X=tuple(sorted((x,x,M[x][h])));Y=tuple(sorted(M[t][y]for t in H))
    for c,d in predict(M,X,Y,inv,gamma):out.add((X,Y,c,d));out.add((Y,X,d,c))
    # B, independent group support reconstruction; full predicted outputs.
    X=tuple(sorted(M[t][x]for t in H));g=z
    Y=tuple(sorted(M[M[inv[x]][t]][g]for t in H))
    for c,d in predict(M,X,Y,inv,gamma):out.add((X,Y,c,d))
 return out
def literal_membership(M,holes):
 # Zero-input actual paired rectangle lattice, primitive compatible target
 # coordinates (delete total forward row and one reverse row per class).
 # Strip exact unimodular unit pivots while retaining row projection, then
 # HNF-inverse yields integral row tests for every sparse residual vector.
 import numpy as np
 from math import lcm
 n=len(M);inv=[row.index(0)for row in M];rep,extr=conjugacy_reps(M,inv)
 labels=list(range(1,n))+extr;d=len(labels)
 def rr(a,b,j,rev):return int((M[b][a]if rev else M[a][b])==j)-int(a==j)-int(b==j)+int(j==0)
 X=np.array([[rr(a,b,j,False)for j in range(1,n)]+[rr(a,b,j,True)for j in extr]for a,b in product(range(1,n),repeat=2)],dtype=np.int64).T
 T=np.eye(d,dtype=np.int64)
 while X.size:
  assert int(np.max(np.abs(X),initial=0))<10**7 and int(np.max(np.abs(T),initial=0))<10**7
  loc=np.argwhere(np.abs(X)==1)
  if not len(loc):break
  counts=np.count_nonzero(X,axis=0);i,j=map(int,loc[np.argmin(counts[loc[:,1]])])
  piv=X[i,:].copy()*X[i,j];pivt=T[i,:].copy()*X[i,j];coef=X[:,j].copy()
  for r in np.flatnonzero(coef):
   if r!=i:
    X[r,:]-=coef[r]*piv;T[r,:]-=coef[r]*pivt
  X=np.delete(np.delete(X,i,axis=0),j,axis=1);T=np.delete(T,i,axis=0)
 if not X.size:return list(holes)
 H=hermite_normal_form(Matrix(X.tolist()));assert H.rows==H.cols
 P=H.inv()*Matrix(T.tolist())
 tests=[]
 for row in P.tolist():
  den=lcm(*(int(a.q)for a in row))
  if den>1:tests.append((den,[int(a*den)%den for a in row]))
 def residual(X,Y,c,d):
  ct=Counter(c);dt=Counter(d)
  ct.subtract(X);ct.subtract(Y);ct[0]+=3
  dt.subtract(X);dt.subtract(Y);dt[0]+=3
  assert sum(ct.values())==sum(dt.values())==0
  return [ct[j]for j in range(1,n)]+[dt[j]for j in extr]
 return [z for z in holes if all(sum(a*b for a,b in zip(row,residual(*z)))%den==0 for den,row in tests)]
def subgroup_classes(M,inv,gamma=None):
 Hs={frozenset((0,h,M[h][h]))for h in range(1,len(M))if M[M[h][h]][h]==0 and (gamma is None or h in gamma)}
 seen=set();k=0
 for H in Hs:
  if H in seen:continue
  k+=1
  seen.update(frozenset(M[M[x][h]][inv[x]]for h in H)for x in range(len(M)))
 return k
def check_group(name,M,full=True):
 n=len(M);inv,W,gamma=inv_gamma(M);c0=subgroup_classes(M,inv);c=subgroup_classes(M,inv,gamma)
 # Full enumeration up to actual simultaneous transformation
 # x->x a^-1, y->a y, forwards unchanged and reverses conjugated by a.
 # Every left input set can be transformed to contain identity.
 triples=list(combinations_with_replacement(range(n),3))
 rng=random.Random(n+len(name))
 if full:
  pairs=((X,Y)for X in triples if X[0]==0 for Y in triples)
 else:
  pairs=((rng.choice(triples),rng.choice(triples))for _ in range(20000))
 checked=0;hits=0;cache0=all_hull_holes.cache_info().misses
 for X,Y in pairs:
  out=actual_holes(M,X,Y);pred=predict(M,X,Y,inv)
  assert out==pred,(name,X,Y,out,pred)
  checked+=1;hits+=len(out)
 ambient=ambient_predicted_all(M,inv);true=ambient_predicted_all(M,inv,gamma)
 assert len(ambient)==2*n*n*c0 and len(true)==2*n*n*c,(name,len(ambient),len(true),c0,c)
 # Independently check literal convex-hull enumeration on EVERY generated
 # input pair, including all 81-order example holes, not just sample.
 for X,Y in {(z[0],z[1])for z in ambient}:
  assert actual_holes(M,X,Y)==predict(M,X,Y,inv)
 # Exact signed membership for EVERY generated ambient target.
 got=set(literal_membership(M,ambient))
 assert got==true,(name,len(got),len(true))
 signed_checks=len(ambient)
 print(name,'n',n,'W',len(W),'gamma3',len(gamma),'C3classes',c0,c,'normalized_or_random_input_pairs',checked,'normalized_holes',hits,'all_ambient',len(ambient),'all_true',len(true),'actual_HNF_checks',signed_checks,'new_hull_patterns',all_hull_holes.cache_info().misses-cache0,flush=True)
if __name__=='__main__':
 for name,M in [('C3',cyclic(3)),('C5',cyclic(5)),('C7',cyclic(7)),('C9',cyclic(9)),('C3xC3',direct(cyclic(3),cyclic(3))),('C7:C3',semi(7,3,2)),('Heisenberg27',unitri(3,3)),('Jordan81',jordan81())]:
  check_group(name,M,len(M)<=21)
 for name,M,r,s in [('D6',dihedral(3),1,3),('D10',dihedral(5),1,5),('D14',dihedral(7),1,7),('D18',dihedral(9),1,9),('Dic3',quaternion(3),2,6),('Dic5',quaternion(5),2,10),('C7:C6',semi(7,6,3),6,3)]:
  inv,W,gamma=inv_gamma(M);assert element_order(M,r)%2==1 and element_order(M,r)>1 and M[M[s][r]][inv[s]]==inv[r]
  X=tuple(sorted((0,r,s)));Y=tuple(sorted((0,inv[r],s)))
  c=tuple(sorted((0,s,M[r][s])));d=tuple(sorted((0,s,M[inv[r]][s])))
  assert (c,d)in actual_holes(M,X,Y)
  assert set(literal_membership(M,[(X,Y,c,d)]))=={(X,Y,c,d)}
  assert all(element_order(M,h)%2==1 for h in W)
  print(name,'inverter order',element_order(M,s),'literal degree3 true',True,flush=True)
 print('ALL EXACT PASS',all_hull_holes.cache_info(),flush=True)

