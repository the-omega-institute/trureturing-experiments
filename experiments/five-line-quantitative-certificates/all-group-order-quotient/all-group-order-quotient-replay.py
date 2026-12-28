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
def solve(M,donative=True):
 n=len(M);inv=[next(j for j in range(n)if row[j]==0)for row in M]
 comm=lambda x,y:M[M[x][y]][inv[M[y][x]]]
 W=group_closure(set(comm(a,b)for a,b in product(range(n),repeat=2)),M)
 Q3=group_closure(set(comm(a,b)for a,b in product(range(n),W)),M)
 GM,bars,lifts=group_quotient(M,W);coord,basis,ns=coordinate_basis(GM);bars=[coord[v]for v in bars]
 # basis lifts in G.
 lifts=[lifts[b]for b in basis]
 edges=list(combinations(range(len(ns)),2));ds=[gcd(ns[i],ns[j])for i,j in edges]
 L=list(product(*(range(d)for d in ds)));zero=L[0]
 wedge=lambda v,w:tuple((v[i]*w[j]-v[j]*w[i])%d for (i,j),d in zip(edges,ds))
 CW={wedge(bars[a],bars[b])for a,b in product(range(n),repeat=2)if M[a][b]==M[b][a]}
 C=closure(CW,lambda a,b:ad(a,b,ds),zero)
 S,Sq=quotient(L,C,lambda a,b:ad(a,b,ds));plusS=lambda a,b:Sq[ad(a,b,ds)]
 CW3={wedge(bars[a],bars[b])for a,b in product(range(n),repeat=2)if comm(a,b)in Q3}
 C3=closure(CW3,lambda a,b:ad(a,b,ds),zero)
 # B':S→W/Q3 independently from basis pair commutators.
 Wreps,Wq=quotient(sorted(W),Q3,lambda x,y:M[x][y])
 def B0(s):
  w=0
  for (i,j),t in zip(edges,s):
   c=comm(lifts[i],lifts[j])
   for _ in range(t):w=M[w][c]
  return Wq[w]
 assert all(B0(c)==0 for c in C)
 B={s:B0(s)for s in S};K=[s for s in S if B[s]==0]
 assert set(B.values())==set(Wreps)
 K2=[s for s in K if plusS(s,s)==zero]
 # E=G×S twisted by minus wedge. Independent literal derived subgroup of E from all commutators.
 E=list(product(range(n),S));e=E[0]
 def emul(x,y):
  g,s=x;h,t=y
  return M[g][h],plusS(plusS(s,t),Sq[ng(wedge(bars[g],bars[h]),ds)])
 # Direct group closure of paired commutator generators over W×S.
 def pairplus(a,b):return M[a[0]][b[0]],plusS(a[1],b[1])
 def pgclose(gens):
  H={e};stack=[e];gens=list(gens)
  while stack:
   x=stack.pop()
   for g in gens:
    y=pairplus(x,g)
    if y not in H:H.add(y);stack.append(y)
  return H
 directJ=pgclose({(comm(a,b),Sq[wedge(bars[a],bars[b])])for a,b in product(range(n),repeat=2)})
 assert directJ=={(w,s)for w in W for s in S if Wq[w]==B[s]}
 D=pgclose({(comm(a,b),Sq[ng(ad(wedge(bars[a],bars[b]),wedge(bars[a],bars[b]),ds),ds)])for a,b in product(range(n),repeat=2)})
 assert D=={(w,Sq[ng(ad(s,s,ds),ds)])for w,s in directJ}
 H,Hq=quotient(E,D,emul);assert len(H)==n//len(Q3)*len(K2)
 plus=lambda x,y:Hq[emul(x,y)]
 for x,y in product(H,repeat=2):assert plus(x,y)==plus(y,x)
 # exact Kfun independent of choice of conjugator, normalized at reps.
 cq={};reps=[];Kfun={}
 for g in range(n):
  if g in cq:continue
  reps.append(g)
  for x in range(n):
   h=M[M[inv[x]][g]][x]
   k=Hq[(0,Sq[ng(wedge(bars[x],bars[g]),ds)])]
   if h in Kfun:assert Kfun[h]==k
   cq[h]=g;Kfun[h]=k
 U=[Hq[(g,zero)]for g in range(n)]
 for a,b in product(range(n),repeat=2):
  xy,yx=M[a][b],M[b][a]
  assert plus(U[xy],Kfun[yx])==plus(plus(U[a],U[b]),Kfun[xy])
 # Verify onto normalized obstruction generators by literal differences.
 targets=set(U)
 for g in range(n):targets.add(Kfun[g])
 Hgen={e};stack=[e]
 while stack:
  h=stack.pop()
  for g in targets:
   z=plus(h,g)
   if z not in Hgen:Hgen.add(z);stack.append(z)
 assert len(Hgen)==len(H)
 invs=invariant_orders(H,e,plus)
 r=2*n-len(reps)-1
 cols=0
 if donative:
  extr=[i for i in range(n)if i not in reps]
  def rr(a,b,j,rev):return int((M[b][a]if rev else M[a][b])==j)-int(a==j)-int(b==j)+int(j==0)
  A=Matrix([[rr(a,b,j,False)for j in range(1,n)]+[rr(a,b,j,True)for j in extr]for a,b in product(range(1,n),repeat=2)]).T
  Dsnf=exact_sparse_snf(A);assert len(Dsnf)==r and [q for q in Dsnf if q>1]==invs
  cols=A.cols
 return dict(G=n,W=len(W),gamma3=len(Q3),V=ns,S=len(S),K=len(K),K2=len(K2),S_of_class2quotient=len(L)//len(C3),H=invs,conj=len(reps),literal_pairs=n*n,smithCols=cols)
cases=[('C4',cyclic(4)),('S3',permgroup(3)),('S4',permgroup(4)),('A4',permgroup(4,True)),('A5',permgroup(5,True)),('D8',dihedral(4)),('D16',dihedral(8)),('Q16',quaternion(4)),('D18',dihedral(9)),('UT4F2',unitri(4,2)),('C8rtQ8',semidirect64()),('C8rtQ8xC2',direct(semidirect64(),cyclic(2))),('S3xD8',direct(permgroup(3),dihedral(4))),('S4xC3',direct(permgroup(4),cyclic(3)))]
totalPairs=totalCols=smithPanels=0
for name,M in cases:
 n=len(M);D=solve(M,n<=64)
 print(name,D,flush=True)
 totalPairs+=D['literal_pairs'];totalCols+=D['smithCols'];smithPanels+=bool(D['smithCols'])
 if name=='C8rtQ8':
  assert D['gamma3']==2 and D['S']==8 and D['S_of_class2quotient']==4 and D['K']==D['K2']==2 and D['H']==[2]*6
print(dict(groupPanels=len(cases),literalPairs=totalPairs,smithPanels=smithPanels,smithCols=totalCols))
# Actual class-two quotient of the bordism group: different commuting wedge quotient.
M=semidirect64();n=len(M);inv=[next(j for j in range(n)if row[j]==0)for row in M];comm=lambda a,b:M[M[a][b]][inv[M[b][a]]];W=group_closure(set(comm(a,b)for a,b in product(range(n),repeat=2)),M);Q3=group_closure(set(comm(a,b)for a,b in product(range(n),W)),M)
Qtable,_,_=group_quotient(M,Q3);D=solve(Qtable);assert D['G']==32 and D['H']==[2]*5
print('class2quotient C8rtQ8',D)
