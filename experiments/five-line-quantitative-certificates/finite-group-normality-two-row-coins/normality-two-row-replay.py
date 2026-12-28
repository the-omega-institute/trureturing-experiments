"""Exact finite checks for full both-order group observer normality obstruction.
The general theorem is proved separately. This replay uses literal products,
integer HNF of the paired rectangle lattice and Fraction witnesses."""
from itertools import product,permutations
from collections import Counter,defaultdict
from fractions import Fraction
from math import lcm
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
import numpy as np
import random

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
def target(M,x,h,b,f):
 """Literal observation of two rows with second marginal b and row allocation f."""
 w=Counter();xh=M[x][h]
 for y,m in b.items():w[x,y]+=m-f.get(y,0);w[xh,y]+=f.get(y,0)
 return push(M,w)
def counts_tuple(c,n):return tuple(c[i]for i in range(n))
def literal_shift_graph(M,x,h,b,c,d):
 """Graph from matching actual word-coordinate labels, not abstract shift formulas.
 Each adjacency edge i->j prescribes f(j)-f(i) as a given integer."""
 n=len(M);xh=M[x][h];adj=[[]for _ in range(n)]
 base=target(M,x,h,b,{})
 for z in range(n):
  for rev,t,bb in ((False,c,base[2]),(True,d,base[3])):
   i=next(y for y in range(n)if (M[y][x]if rev else M[x][y])==z)
   j=next(y for y in range(n)if (M[y][xh]if rev else M[xh][y])==z)
   w=t[z]-bb[z]
   adj[i].append((j,w));adj[j].append((i,-w))
 q={};orbits=[]
 for u in range(n):
  if u in q:continue
  q[u]=0;stack=[u];O={u}
  while stack:
   i=stack.pop()
   for j,w in adj[i]:
    v=q[i]+w
    if j in q:
     if q[j]!=v:return None
    else:q[j]=v;stack.append(j);O.add(j)
  low=min(q[y]for y in O)
  for y in O:q[y]-=low
  cap=min(b[y]-q[y]for y in O)
  orbits.append((O,cap))
 return q,orbits
def coinset(orbits):
 have={0}
 for O,c in orbits:
  assert c>=0
  have={a+len(O)*i for a in have for i in range(c+1)}
 return have
def real_allocation(q,orbits,R):
 """Exact rational greedy interval solution."""
 f={y:Fraction(v)for y,v in q.items()}
 for O,c in orbits:
  t=min(Fraction(c),Fraction(R,len(O)));R-=len(O)*t
  for y in O:f[y]+=t
 assert R==0
 return f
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
def nonnormal_run(name,M,weighted=False):
 n=len(M);inv=invs(M);signed=hnf_tester(M);ds={};orbit_witnesses=0;hnf_checks=0
 for h in range(1,n):
  H=cyclic_sub(M,h);N=len(H)
  # Determine actual order of U(h) solely by HNF on anchored H baseline targets.
  b=Counter(H);base=target(M,0,h,b,{})
  yes=[]
  for r in range(N+1):
   z=(Counter({0:N-r,h:r}),base[1],base[2],base[3])
   if signed(z):yes.append(r)
   hnf_checks+=1
  d=min(i for i in yes if i>0);assert N%d==0 and yes==list(range(0,N+1,d));ds[h]=d
  seen=set()
  for u in range(n):
   O={M[M[a][u]][b]for a in H for b in H}
   if len(O)==N or frozenset(O)in seen:continue
   seen.add(frozenset(O));D=len(O);assert D>N
   b=Counter(O);f={y:Fraction(N,D)for y in O};z=target(M,0,h,b,f)
   a=Counter({0:D-N,h:N});c=Counter(O)
   assert z==(a,b,c,c)
   q,orbits=literal_shift_graph(M,0,h,b,c,c);assert not any(q.values())
   assert N not in coinset(orbits)
   assert signed(z);hnf_checks+=1;orbit_witnesses+=1
 # Full two-row controls from literal exhaustive integer allocations, grouped by output pair.
 checked_fibres=0;real_targets=0;true_holes=0;integer_laws=0
 if weighted:
  rng=random.Random(n)
  for case in range(80):
   x=rng.randrange(n);h=rng.randrange(1,n)
   S=rng.sample(range(n),rng.randint(1,min(n,5)));b=Counter({y:rng.randint(1,2)for y in S});m=sum(b.values())
   fibres=defaultdict(set)
   for t in product(*(range(b[y]+1)for y in S)):
    f=dict(zip(S,t));a,bb,c,d=target(M,x,h,b,f)
    fibres[counts_tuple(c,n),counts_tuple(d,n)].add(sum(t));integer_laws+=1
   for (cc,dd),masses in fibres.items():
    c=Counter({i:z for i,z in enumerate(cc)if z});d=Counter({i:z for i,z in enumerate(dd)if z})
    q,orbits=literal_shift_graph(M,x,h,b,c,d);R0=sum(q.values());coins=coinset(orbits)
    assert masses=={R0+r for r in coins}
    T=sum(len(O)*cap for O,cap in orbits);checked_fibres+=1
    for R in range(T+1):
     f=real_allocation(q,orbits,R);r=R0+R
     z=target(M,x,h,b,f)
     assert z==(Counter({x:m-r,M[x][h]:r}),b,c,d)
     assert signed(z)==(R%ds[h]==0)
     hnf_checks+=1;real_targets+=1
     if R%ds[h]==0 and R not in coins:true_holes+=1
 print(name,'n',n,'nonnormal_cyclic_witnesses',orbit_witnesses,'HNF',hnf_checks,'weighted_laws',integer_laws,'fibres',checked_fibres,'real_targets',real_targets,'true_weighted_holes',true_holes,flush=True)
 return [orbit_witnesses,hnf_checks,integer_laws,checked_fibres,real_targets,true_holes]

def q8_explicit():
 M=quaternion(2);r=1;h=2;s=4
 w=Counter({(0,0):1,(h,h):1})
 def addrect(a,b,k):
  for p,c in (((a,b),1),((a,0),-1),((0,b),-1),((0,0),1)):w[p]+=k*c
 addrect(3,3,1);addrect(3,1,-1);addrect(7,3,-1);addrect(1,7,1)
 tar=Counter({0:1,h:1});assert push(M,w)==(tar,)*4 and any(v<0 for v in w.values())
 # actual zero-extension into Hamiltonian direct products
 for k in (2,3,6):
  P=direct(M,cyclic(k));W=Counter({(a*k,b*k):v for (a,b),v in w.items()})
  T=Counter({0:1,h*k:1});assert push(P,W)==(T,)*4
 print('Q8 literal signed witness and 3 Hamiltonian embeddings PASS',flush=True)

def mixed_coin():
 E,M=permgroup(3);F,N=permgroup(4,True);G=direct(M,N);inv=invs(G)
 ix={a:i for i,a in enumerate(E)};iy={a:i for i,a in enumerate(F)}
 s=ix[(1,0,2)];t=iy[(1,2,0,3)];a=ix[(1,2,0)];b=iy[(1,0,3,2)]
 h=s*len(F)+t;u1=a*len(F);u2=b;H=cyclic_sub(G,h)
 assert len(H)==6
 O1={G[G[x][u1]][y]for x in H for y in H};O2={G[G[x][u2]][y]for x in H for y in H}
 assert len(O1)==12 and len(O2)==18 and not O1&O2
 B=Counter(O1|O2);f={y:Fraction(1,2)for y in O1};z=target(G,0,h,B,f)
 assert z==(Counter({0:24,h:6}),B,B,B)
 q,orbits=literal_shift_graph(G,0,h,B,B,B);assert not any(q.values())
 assert coinset(orbits)=={0,12,18,30}
 assert hnf_tester(G)(z)
 print('S3xA4 mixed 12/18 orbits, actual signed r6, coin gap PASS',flush=True)

if __name__=='__main__':
 totals=[0]*6
 for name,M,weighted in [('C2',cyclic(2),True),('C3',cyclic(3),True),('C4',cyclic(4),True),('C5',cyclic(5),True),('C7',cyclic(7),True),('C9',cyclic(9),True),('C3xC3',direct(cyclic(3),cyclic(3)),True),('D6',dihedral(3),True),('D8',dihedral(4),True),('D10',dihedral(5),True),('D12',dihedral(6),True),('D14',dihedral(7),False),('Q8',quaternion(2),True),('Q8xC2',direct(quaternion(2),cyclic(2)),False),('Q8xC3',direct(quaternion(2),cyclic(3)),False),('Dic3',quaternion(3),False),('A4',permgroup(4,True)[1],True),('S4',permgroup(4)[1],False),('A5',permgroup(5,True)[1],False),('C7:C3',semi(7,3,2),True),('Heisenberg27',heisenberg(),True),('Jordan81',jordan81(),False)]:
  out=nonnormal_run(name,M,weighted);totals=[a+b for a,b in zip(totals,out)]
 q8_explicit();mixed_coin()
 print('ALL EXACT PASS',totals)
