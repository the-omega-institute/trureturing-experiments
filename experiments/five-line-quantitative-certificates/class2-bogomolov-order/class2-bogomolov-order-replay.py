from itertools import product,combinations
from math import gcd,prod
from sympy import Matrix,eye
from sympy.matrices.normalforms import smith_normal_form,hermite_normal_form
from sympy.polys.domains import ZZ
def snf(A):
 D=smith_normal_form(A,domain=ZZ)
 return [abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i]]
def add(a,b,ns):return tuple((x+y)%n for x,y,n in zip(a,b,ns))
def neg(a,ns):return tuple(-x%n for x,n in zip(a,ns))
def subgroup(gens,ns):
 zero=(0,)*len(ns);H={zero}
 for g in gens:
  if g in H:continue
  old=set(H);x=g
  while x not in old:
   H.update(add(h,x,ns)for h in old);x=add(x,g,ns)
 return H
def quotient(elems,K,plus):
 reps=[];q={}
 for a in elems:
  if a in q:continue
  reps.append(a)
  for k in K:q[plus(a,k)]=a
 return reps,q
def invariant_factors(ns):
 primes=[2,3,5,7,11,13]
 vals=[]
 for p in primes:
  a=[]
  for n in ns:
   d=0
   while n%p==0:n//=p;d+=1
   a.append(d)
  vals.append(sorted(a))
 return [x for x in [prod(p**v[i]for p,v in zip(primes,vals))for i in range(len(ns))]if x>1]
def wedge_data(vsizes,kgen):
 V=list(product(*(range(n)for n in vsizes)));pairs=list(combinations(range(len(vsizes)),2));ds=[gcd(vsizes[i],vsizes[j])for i,j in pairs];L=list(product(*(range(d)for d in ds)));zeroV=V[0];zeroL=L[0]
 def wedge(v,w):return tuple((v[i]*w[j]-v[j]*w[i])%d for (i,j),d in zip(pairs,ds))
 def cross(v,w):return tuple(v[i]*w[j]%d for (i,j),d in zip(pairs,ds))
 K0=subgroup(kgen,ds)
 comm=set(wedge(v,w)for v,w in product(V,repeat=2)if wedge(v,w)in K0)
 C0=subgroup(comm,ds)
 W,Wq=quotient(L,K0,lambda a,b:add(a,b,ds));S,Sq=quotient(L,C0,lambda a,b:add(a,b,ds))
 B=lambda s:Wq[s]
 k2={s for s in S if B(s)==zeroL and Sq[add(s,s,ds)]==zeroL}
 rad=[v for v in V if all(Wq[wedge(v,w)]==zeroL for w in V)]
 assert rad==[zeroV],(vsizes,kgen,rad)
 # Abelian-group presentation for central H kernel S/2ker B.
 relcols=[tuple(d if i==j else 0 for i,d in enumerate(ds))for j in range(len(ds))]
 relcols += list(C0)+[add(k,k,ds)for k in K0]
 D=snf(Matrix(relcols).T)
 central=[x for x in D if x>1]
 assert prod(central)==len(W)*len(k2)
 return V,L,ds,zeroV,zeroL,wedge,cross,K0,C0,W,Wq,S,Sq,B,k2,central
def build(vsizes,data,carry):
 V,L,ds,zeroV,zeroL,wedge,cross,K0,C0,W,Wq,S,Sq,B,k2,central=data
 plusW=lambda a,b:Wq[add(a,b,ds)]
 plusS=lambda a,b:Sq[add(a,b,ds)]
 def beta(v,w):
  b=cross(v,w)
  for i,c in enumerate(carry):
   if (v[i]+w[i])>=vsizes[i]:b=add(b,c,ds)
  return Wq[b]
 E=list(product(V,W));ix={g:i for i,g in enumerate(E)}
 def mul(g,h):return add(g[0],h[0],vsizes),plusW(plusW(g[1],h[1]),beta(g[0],h[0]))
 # Quotient of W×S by exact derived pairs of twisted group.
 WS=list(product(W,S));D={(B(s),Sq[neg(add(s,s,ds),ds)])for s in S}
 plusWS=lambda a,b:(plusW(a[0],b[0]),plusS(a[1],b[1]))
 C,Cq=quotient(WS,D,plusWS)
 H=list(product(V,C));e=H[0]
 assert len(H)==len(E)*len(k2)
 def plus(g,h):
  v,c=g;w,d=h;term=(beta(v,w),Sq[neg(wedge(v,w),ds)])
  return add(v,w,vsizes),Cq[plusWS(plusWS(c,d),term)]
 def U(g):return g[0],Cq[(g[1],zeroL)]
 # Precompute conjugacy subgroup and canonical reps, together with universal ell_v.
 ell={};cq={}
 for v in V:
  lifts={Wq[wedge(x,v)]:Sq[wedge(x,v)]for x in V}
  for x in V:assert lifts[Wq[wedge(x,v)]]==Sq[wedge(x,v)]
  ell[v]=lifts
  _,q=quotient(W,set(lifts),plusW);cq[v]=q
 def K(g):
  v,w=g;rep=cq[v][w];t=plusW(w,Wq[neg(rep,ds)])
  return zeroV,Cq[(zeroL,ell[v][t])]
 reps=[i for i,(v,w)in enumerate(E)if cq[v][w]!=w]
 return E,ix,mul,H,e,plus,U,K,reps
def orders(H,e,plus):
 def scale(x,k):
  y=e
  while k:
   if k&1:y=plus(y,x)
   x=plus(x,x);k//=2
  return y
 vals=[]
 for p in [2,3,5]:
  r=[];a=1;k=1
  while len(H)%p**k==0:
   b=sum(scale(x,p**k)==e for x in H);d=0
   while b>a:
    assert b%p==0;b//=p;d+=1
   assert b==a
   r.append(d);a=sum(scale(x,p**k)==e for x in H)
   if a==len(H):break
   k+=1
  vals.append([p**sum(j<q for q in r)for j in range(r[0])]if r else [])
 size=max(map(len,vals),default=0);invs=[1]*size
 for f in vals:
  f=sorted(f)
  for i,d in enumerate(f):invs[size-len(f)+i]*=d
 assert prod(invs)==len(H)
 return invs
def exact_sparse_snf(A):
 # Unimodular unit pivots strip the many unit Smith factors before final exact residual SNF.
 import numpy as np
 X=np.array(A.tolist(),dtype=np.int64);units=0
 while X.size:
  assert int(np.max(np.abs(X),initial=0))<10**7 # products <10^14, exact in signed int64
  loc=np.argwhere(np.abs(X)==1)
  if not len(loc):break
  # prefer sparse pivot column to minimize affected rows
  counts=np.count_nonzero(X,axis=0)
  i,j=map(int,loc[np.argmin(counts[loc[:,1]])])
  pivot=X[i,:].copy()*X[i,j]
  coeff=X[:,j].copy()
  for r in np.flatnonzero(coeff):
   if r!=i:X[r,:]-=coeff[r]*pivot
  X=np.delete(np.delete(X,i,axis=0),j,axis=1)
  units+=1
 if X.size:
  return [1]*units+snf(hermite_normal_form(Matrix(X.tolist())))
 return [1]*units
def literal_matrix(E,ix,mul,reps):
 n=len(E);M=[[ix[mul(x,y)]for y in E]for x in E]
 def rr(x,y,j,rev):return int((M[y][x]if rev else M[x][y])==j)-int(x==j)-int(y==j)+int(j==0)
 return Matrix([[rr(x,y,j,False)for j in range(1,n)]+[rr(x,y,j,True)for j in reps]for x,y in product(range(1,n),repeat=2)]).T
cases=[
 ('D8',(2,2),[],False),('Q8',(2,2),[],True),('He3',(3,3),[],False),('Mod27',(3,3),[],True),
 ('He4',(4,4),[],False),('Carry4',(4,4),[],True),('He5',(5,5),[],False),
 ('three2',(2,2,2),[(1,0,0)],False),('three3',(3,3,3),[(1,0,0)],False),
 ('mixedW',(4,4,2),[],False),
 ('defect512',(2,2,2,2),[(1,0,0,0,0,1)],False),
 ('mixedDefect4096',(4,4,2,2),[(2,0,0,0,0,1)],False)
]
panels=Vpairs=literalPairs=Hpair=snfPanels=snfColumns=0
for name,vsizes,kgen,withcarry in cases:
 D=wedge_data(vsizes,kgen)
 V,L,ds,zeroV,zeroL,wedge,cross,K0,C0,W,Wq,S,Sq,B,k2,central=D
 carry=[zeroL]*len(vsizes)
 if withcarry:
  carry[0]=W[-1]
  if name=='Q8':carry[1]=W[-1]
 E,ix,mul,H,e,plus,U,K,reps=build(vsizes,D,carry)
 n=len(E);invs=orders(H,e,plus)
 if not withcarry:assert invs==invariant_factors(list(vsizes)+central)
 # All literal pairs on manageable groups; on larger groups every V pair with independent central coordinates sampled.
 if n<=512: wordpairs=product(E,repeat=2)
 else:wordpairs=(((v,W[(i+j)%len(W)]),(w,W[(3*i+j)%len(W)]))for i,v in enumerate(V)for j,w in enumerate(V))
 for x,y in wordpairs:
  xy,yx=mul(x,y),mul(y,x)
  assert plus(U(xy),K(yx))==plus(plus(U(x),U(y)),K(xy)),(name,x,y)
  literalPairs+=1
 if len(H)<=128:
  for x,y in product(H,repeat=2):assert plus(x,y)==plus(y,x);Hpair+=1
 if n<=64:
  A=literal_matrix(E,ix,mul,reps);Dsnf=exact_sparse_snf(A)
  assert len(Dsnf)==n-1+len(reps)
  assert [x for x in Dsnf if x>1]==invs,(name,Dsnf,invs)
  snfPanels+=1;snfColumns+=A.cols
 print(name,'G',n,'S',len(S),'K',len(K0)//len(C0),'K[2]',len(k2),'H',len(H),'invariants',invs,flush=True)
 panels+=1;Vpairs+=len(V)**2
print(dict(panels=panels,Vpairs=Vpairs,literalPairs=literalPairs,Hpair=Hpair,snfPanels=snfPanels,snfColumns=snfColumns))
# Larger exterior examples: no allocation of giant G^2 or W×S; exact finite wedge enumeration and Smith presentation.
for name,vs,kgen in [('oddDefect',(3,3,3,3),[(1,0,0,0,0,1)]),('order4Defect',(4,4,4,4),[(1,0,0,0,0,1)])]:
 V,L,ds,zeroV,zeroL,wedge,cross,K0,C0,W,Wq,S,Sq,B,k2,central=wedge_data(vs,kgen)
 invs=invariant_factors(list(vs)+central);assert prod(invs)==len(V)*len(W)*len(k2)
 print(name,'Vpairs',len(V)**2,'G',len(V)*len(W),'S',len(S),'K',len(K0)//len(C0),'K[2]',len(k2),'H',prod(invs),'invariants',invs,flush=True)
# Independent mod2 rank streaming, actual 512-element defect example.
D=wedge_data((2,2,2,2),[(1,0,0,0,0,1)])
E,ix,mul,H,e,plus,U,K,reps=build((2,2,2,2),D,[D[4]]*4)
n=len(E);rows=n-1+len(reps)
M=[[ix[mul(x,y)]for y in E]for x in E]
bits1=[0]+[1<<(i-1)for i in range(1,n)];bits2=[0]*n
for j,i in enumerate(reps):bits2[i]=1<<(n-1+j)
piv={}
for a,b in product(range(1,n),repeat=2):
 col=bits1[M[a][b]]^bits1[a]^bits1[b]^bits2[M[b][a]]^bits2[a]^bits2[b]
 while col:
  z=col.bit_length()-1
  if z in piv:col^=piv[z]
  else:piv[z]=col;break
assert rows-len(piv)==10
print(dict(defect512RectangleCols=(n-1)**2,rows=rows,rankMod2=len(piv),deficiency=rows-len(piv)))
