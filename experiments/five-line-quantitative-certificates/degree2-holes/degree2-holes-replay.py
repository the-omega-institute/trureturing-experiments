from itertools import product,permutations,combinations
from math import gcd,prod
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form
from sympy.polys.domains import ZZ
def snf(A):
 D=smith_normal_form(A,domain=ZZ)
 return [abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i]]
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
def permgroup(n,even=False):
 E=list(permutations(range(n)))
 if even:E=[p for p in E if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2==0]
 return tabulate(E,lambda a,b:tuple(a[b[i]]for i in range(n)))
def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))
def semidirect64():
 Q=list(product(range(2),repeat=3))
 def qm(q,r):
  t,a,b=q;s,c,d=r
  return ((t+s+b*c+a*c+b*d)%2,a^c,b^d)
 def chi(q):return (3**q[1]*5**q[2])%8
 E=list(product(range(8),Q))
 return tabulate(E,lambda x,y:((x[0]+chi(x[1])*y[0])%8,qm(x[1],y[1])))
def unitri(n,p):
 ps=list(combinations(range(n),2));ix={v:i for i,v in enumerate(ps)}
 E=list(product(range(p),repeat=len(ps)))
 return tabulate(E,lambda a,b:tuple((a[ix[i,j]]+b[ix[i,j]]+sum(a[ix[i,k]]*b[ix[k,j]]for k in range(i+1,j)))%p for i,j in ps))
def ad(a,b,ns):return tuple((x+y)%n for x,y,n in zip(a,b,ns))
def ng(a,ns):return tuple(-x%n for x,n in zip(a,ns))
def closure(gens,plus,zero):
 H={zero};stack=[zero]
 for g in gens:
  if g in H:continue
  old=list(H);v=g
  while v not in H:
   H.update(plus(x,v)for x in old);v=plus(v,g)
  # Above assumes abelian; general table closure separately.
 return H
def group_closure(gens,M):
 H={0};stack=[0];gens=list(gens)
 while stack:
  a=stack.pop()
  for b in gens:
   c=M[a][b]
   if c not in H:H.add(c);stack.append(c)
 return H
def quotient(E,K,plus):
 reps=[];q={}
 for a in E:
  if a in q:continue
  reps.append(a)
  for k in K:q[plus(a,k)]=a
 return reps,q
def group_quotient(M,W):
 n=len(M);R,q=quotient(list(range(n)),W,lambda x,y:M[x][y]);ix={g:i for i,g in enumerate(R)}
 return [[ix[q[M[a][b]]]for b in R]for a in R],[ix[q[x]]for x in range(n)],R
def element_order(M,x):
 y=x;k=1
 while y!=0:y=M[y][x];k+=1
 return k
def coordinate_basis(M):
 n=len(M);orders=[element_order(M,x)for x in range(n)]
 def rec(H,bs,ns):
  if len(H)==n:return H,bs,ns
  for g in sorted(range(n),key=lambda x:(-orders[x],x)):
   if g in H:continue
   v=g;cyc=[0]
   while v!=0:cyc.append(v);v=M[v][g]
   if any(x in H for x in cyc[1:]):continue
   H2={M[x][y]:(coord+(j,))for x,coord in H.items()for j,y in enumerate(cyc)}
   assert len(H2)==len(H)*len(cyc)
   r=rec(H2,bs+[g],ns+[len(cyc)])
   if r is not None:return r
  return None
 ans=rec({0:()},[],[]);assert ans is not None
 return ans
def exact_sparse_snf(A):
 import numpy as np
 X=np.array(A.tolist(),dtype=np.int64);units=0
 while X.size:
  assert int(np.max(np.abs(X),initial=0))<10**7
  loc=np.argwhere(np.abs(X)==1)
  if not len(loc):break
  counts=np.count_nonzero(X,axis=0);i,j=map(int,loc[np.argmin(counts[loc[:,1]])])
  pivot=X[i,:].copy()*X[i,j];coeff=X[:,j].copy()
  for r in np.flatnonzero(coeff):
   if r!=i:X[r,:]-=coeff[r]*pivot
  X=np.delete(np.delete(X,i,axis=0),j,axis=1);units+=1
 if X.size:return [1]*units+snf(hermite_normal_form(Matrix(X.tolist())))
 return [1]*units
def invariant_orders(H,e,plus):
 def scale(x,k):
  y=e
  while k:
   if k&1:y=plus(y,x)
   x=plus(x,x);k//=2
  return y
 vals=[]
 for p in [2,3,5,7,11,13,17,19,23]:
  r=[];a=1;k=1
  while len(H)%p**k==0:
   b=sum(scale(x,p**k)==e for x in H);d=0;old=b
   while b>a:
    assert b%p==0;b//=p;d+=1
   assert b==a;r.append(d);a=old
   if a==len(H):break
   k+=1
  vals.append(sorted(p**sum(j<q for q in r)for j in range(r[0]))if r else [])
 size=max(map(len,vals),default=0);invs=[1]*size
 for f in vals:
  for i,d in enumerate(f):invs[size-len(f)+i]*=d
 assert prod(invs)==len(H)
 return invs

def theoretical_eligibility(M):
 n=len(M);inv=[next(j for j in range(n)if row[j]==0)for row in M]
 comm=lambda x,y:M[M[x][y]][inv[M[y][x]]]
 W=group_closure(set(comm(a,b)for a,b in product(range(n),repeat=2)),M)
 gamma=group_closure(set(comm(a,b)for a,b in product(range(n),W)),M)
 GM,bars,lifts=group_quotient(M,W);coord,basis,ns=coordinate_basis(GM);bars=[coord[v]for v in bars];lifts=[lifts[b]for b in basis]
 edges=list(combinations(range(len(ns)),2));ds=[gcd(ns[i],ns[j])for i,j in edges]
 E=list(product(*(range(d)for d in ds)));zero=E[0]
 wedge=lambda v,w:tuple((v[i]*w[j]-v[j]*w[i])%d for (i,j),d in zip(edges,ds))
 commwedge={wedge(bars[a],bars[b])for a,b in product(range(n),repeat=2)if M[a][b]==M[b][a]}
 C=closure(commwedge,lambda a,b:ad(a,b,ds),zero)
 S,Sq=quotient(E,C,lambda a,b:ad(a,b,ds))
 Wreps,Wq=quotient(sorted(W),gamma,lambda a,b:M[a][b])
 def B(s):
  w=0
  for (i,j),t in zip(edges,s):
   c=comm(lifts[i],lifts[j])
   for _ in range(t):w=M[w][c]
  return Wq[w]
 B2={B(s)for s in S if Sq[ad(s,s,ds)]==zero}
 eligible={h for h in W if h!=0 and M[h][h]==0 and Wq[h]in B2}
 return inv,W,gamma,eligible
def literal_candidates(M):
 # Enumerate all unordered row and column pairs; midpoint integrality of the two
 # matching endpoint words, independent of any involution parametrization.
 n=len(M);out=[];pairs=list(combinations(range(n),2))
 for a,b in pairs:
  for c,d in pairs:
   forward=(M[a][c],M[b][d],M[a][d],M[b][c])
   # Latin property means diagonal/off labels disjoint; check each endpoint
   # count difference even rather than using group involution formula.
   if forward[0]!=forward[1] or forward[2]!=forward[3]:continue
   reverse=(M[c][a],M[d][b],M[d][a],M[c][b])
   if reverse[0]!=reverse[1] or reverse[2]!=reverse[3]:continue
   # Unique interior integer marginal on the segment of literal matching outputs.
   assert forward[0]!=forward[2]and reverse[0]!=reverse[2]
   out.append((a,b,c,d,forward[0],forward[2],reverse[0],reverse[2]))
 return out
def conjugacy_reps(M,inv):
 n=len(M);rep={}
 for g in range(n):
  if g in rep:continue
  for x in range(n):rep[M[M[x][g]][inv[x]]]=g
 return rep,[i for i in range(n)if rep[i]!=i]
def membership_matrix(M,extr,cands):
 # Actual zero-input integer paired rectangle lattice (baseline diagonal removed).
 n=len(M)
 def rr(a,b,j,rev):return int((M[b][a]if rev else M[a][b])==j)-int(a==j)-int(b==j)+int(j==0)
 A=Matrix([[rr(a,b,j,False)for j in range(1,n)]+[rr(a,b,j,True)for j in extr]for a,b in product(range(1,n),repeat=2)]).T
 B=Matrix([[int(q==j)-int(p==j)for j in range(1,n)]+[int(s==j)-int(r==j)for j in extr]for a,b,c,d,p,q,r,s in cands]).T
 return A,B
def membership(A,B):
 import numpy as np
 X=np.array(A.tolist(),dtype=np.int64);Y=np.array(B.tolist(),dtype=np.int64)
 while X.size:
  assert int(np.max(np.abs(X),initial=0))<10**7 and int(np.max(np.abs(Y),initial=0))<10**7
  loc=np.argwhere(np.abs(X)==1)
  if not len(loc):break
  counts=np.count_nonzero(X,axis=0);i,j=map(int,loc[np.argmin(counts[loc[:,1]])])
  piv=X[i,:].copy()*X[i,j];pivy=Y[i,:].copy()*X[i,j];coef=X[:,j].copy()
  for r in np.flatnonzero(coef):
   if r!=i:
    X[r,:]-=coef[r]*piv;Y[r,:]-=coef[r]*pivy
  X=np.delete(np.delete(X,i,axis=0),j,axis=1);Y=np.delete(Y,i,axis=0)
 if not X.size:return [True]*B.cols
 H=hermite_normal_form(Matrix(X.tolist()));assert H.rows==H.cols
 sol=H.inv()*Matrix(Y.tolist())
 return [all(sol[i,j].q==1 for i in range(sol.rows))for j in range(sol.cols)]
cases=[('C2',cyclic(2)),('C3',cyclic(3)),('C4',cyclic(4)),('C2xC2',direct(cyclic(2),cyclic(2))),('S3',permgroup(3)),('D10',dihedral(5)),('D14',dihedral(7)),('D8',dihedral(4)),('Q8',quaternion(2)),('D16',dihedral(8)),('Q16',quaternion(4)),('A4',permgroup(4,True)),('S4',permgroup(4)),('A5',permgroup(5,True)),('UT4F2',unitri(4,2)),('C8rtQ8',semidirect64()),('S3xD8',direct(permgroup(3),dihedral(4)))]
totalRect=totalCands=totalHoles=matrixCols=0
for name,M in cases:
 n=len(M)
 inv,W,gamma,eligible=theoretical_eligibility(M)
 rep,extr=conjugacy_reps(M,inv)
 cands=literal_candidates(M);totalRect+=(n*(n-1)//2)**2;totalCands+=len(cands)
 expected=[]
 for a,b,c,d,p,q,r,s in cands:
  h=M[inv[a]][b]
  assert h!=0 and M[h][h]==0 and M[h][c]==d
  assert M[h][M[c][a]]==M[M[c][a]][h]
  expected.append(h in eligible)
 if cands:
  A,B=membership_matrix(M,extr,cands)
  actual=membership(A,B);assert actual==expected,(name,sum(actual),sum(expected))
  matrixCols+=A.cols
 else:actual=[]
 holes=sum(actual);totalHoles+=holes
 classCount=len({rep[h]for h in eligible})
 assert holes==n*n*classCount//4 if classCount else holes==0
 assert holes==n*sum(sum(M[h][g]==M[g][h]for g in range(n))for h in eligible)//4
 print(name,'size',n,'ambient midpoint candidates',len(cands),'eligible involutions',len(eligible),'eligible classes',classCount,'true holes',holes,flush=True)
print(dict(groupPanels=len(cases),unorderedInputRectangles=totalRect,ambientMidpointCandidates=totalCands,trueDegree2Holes=totalHoles,signedRectangleColumns=matrixCols))

# Degree-3 genuine unrestricted holes, independent actual matching enumeration and
# signed lattice membership of target minus a baseline integer matching.
def word_pair_vectors(M,xx,yy):
 n=len(M);cs=[0]*n;ds=[0]*n
 for x,y in zip(xx,yy):cs[M[x][y]]+=1;ds[M[y][x]]+=1
 return tuple(cs+ds)
deg3cases=[
 ('S3',dihedral(3),(0,0,1),(0,1,2),[(0,1,2),(1,2,0),(2,0,1)],tuple([1,1,1,0,0,0]*2)),
 ('D10',dihedral(5),(0,1,5),(0,4,5),[(5,4,0),(0,5,4)],(1,0,0,0,0,1,1,0,0,0,1,0,0,0,0,1,0,0,0,1))]
for name,M,xx,yy,chosen,target in deg3cases:
 n=len(M)
 matchings=sorted(set(permutations(yy)))
 vertices=[word_pair_vectors(M,xx,y)for y in matchings]
 assert target not in vertices
 verts=[word_pair_vectors(M,xx,y)for y in chosen]
 assert all(sum(v[i]for v in verts)==len(verts)*target[i]for i in range(2*n))
 inv,W,gamma,eligible=theoretical_eligibility(M);assert not eligible
 rep,extr=conjugacy_reps(M,inv)
 # exact equality of conjugacy totals and parity follows by matrix image, then check signed lattice.
 for r in set(rep.values()):
  assert sum(target[j]for j in range(n)if rep[j]==r)==sum(target[n+j]for j in range(n)if rep[j]==r)
 baseline=vertices[0]
 res=tuple(a-b for a,b in zip(target,baseline))
 A,_=membership_matrix(M,extr,[(0,0,0,0,0,0,0,0)])
 B=Matrix([res[j]for j in range(1,n)]+[res[n+j]for j in extr])
 assert membership(A,B)==[True]
 print('degree3',name,'all matchings',len(matchings),'distinct endpoints',len(set(vertices)),'rational denominator',len(verts),'literal signed membership',True,flush=True)
