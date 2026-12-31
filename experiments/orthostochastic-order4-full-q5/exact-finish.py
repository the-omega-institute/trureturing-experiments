#!/usr/bin/env python3
# Standard library exact verifier of global witness minimum and all final log certificates.
# Input: stdout-compatible files produced by mub_multi_support.cpp and mub_multi_charts_lex.cpp.
import itertools
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
P=tuple(itertools.combinations(range(4),2));I={p:i for i,p in enumerate(P)};M=((0,5),(1,4),(2,3))
def vec(edge,k,l,T):
 a,b=edge;v=[0]*16
 if T:v[4*k+a]=v[4*k+b]=1;v[4*l+a]=v[4*l+b]=-1
 else:v[4*a+k]=v[4*b+k]=1;v[4*a+l]=v[4*b+l]=-1
 return tuple(v)
def decode(x,g):
 E=[[int(x>>(6*i+j)&1) for j in range(6)]for i in range(6)]
 ar=[[0]*4 for _ in range(6)]
 for l in range(1,4):
  for i in range(1,4):ar[I[0,i]][l]=(g>>(3*(i-1)+(l-1)))&1
  for i,j in P[3:]:
   p,q,r,t=I[i,j],I[0,i],I[0,j],I[0,l]
   ar[p][l]=ar[q][l]^ar[r][l]^E[p][t]^E[q][t]^E[r][t]
 R=[[a[k]^a[l] for k,l in P] for a in ar];C=[[R[i][j]^E[i][j]for j in range(6)]for i in range(6)]
 ac=[[0]+[C[I[0,i]][j]for i in range(1,4)]for j in range(6)]
 assert all(C[i][j]==(ac[j][P[i][0]]^ac[j][P[i][1]])for i in range(6)for j in range(6))
 return E,[[1-2*b for b in a]for a in ar],[[1-2*b for b in a]for a in ac]
def SG(z,N):
 S=[]
 for j,L in enumerate(N):
  t=-z[j]*sum(z[k] for k in L)
  S.append((t>0)-(t<0))
 return sum((v+1)<<(2*j)for j,v in enumerate(S))
@lru_cache(None)
def local(signs,Es,S,alts,eq,edge,T):
 N=[[]for _ in range(4)]
 for f,(k,l) in zip(Es,P):
  if f:N[k].append(l);N[l].append(k)
 if eq:
  opts=[]
  if eq==7:opts=[(1,1,1,1)]
  else:
   m=eq.bit_length()-1
   for a,b in [M[m],M[m][::-1]]:
    q=[1]*4
    for j in P[a]:q[j]=2
    opts.append(tuple(q))
  result=set()
  for p in opts:
   if SG([a*b for a,b in zip(signs,p)],N)!=S:continue
   result.add(frozenset(vec(edge,k,l,T)if p[k]>p[l]else vec(edge,l,k,T) for k,l in P if p[k]!=p[l]))
  assert result
  return result
 result=set()
 for order in itertools.permutations(range(4)):
  rank={j:k for k,j in enumerate(order)}
  if signs.count(1) in(1,3):
   if signs[order[-1]] != (1 if signs.count(1)==1 else -1):continue
  elif signs[order[0]]!=signs[order[-1]]:continue
  ss=[]
  for j,L in enumerate(N):
   if not L:ss.append(0);continue
   if len(L)==3:t=-signs[j]
   elif len(L)==1:t=signs[L[0]]
   else:t=signs[max(L,key=lambda k:rank[k])]
   ss.append(-signs[j]*t)
  if sum((v+1)<<(2*j)for j,v in enumerate(ss))!=S:continue
  result.add(frozenset(vec(edge,k,l,T)if rank[k]>rank[l]else vec(edge,l,k,T)for k,l in P if signs[k]!=signs[l]))
 assert result
 return result
@lru_cache(None)
def rref(eqs):
 A=[list(map(Q,v))for v in eqs];piv=[];i=0
 for j in range(16):
  k=next((k for k in range(i,len(A))if A[k][j]),None)
  if k is None:continue
  A[i],A[k]=A[k],A[i];t=A[i][j];A[i]=[a/t for a in A[i]]
  for k in range(len(A)):
   if k==i or not A[k][j]:continue
   t=A[k][j];A[k]=[a-t*b for a,b in zip(A[k],A[i])]
  piv.append(j);i+=1
 return tuple(zip(piv,map(tuple,A[:i])))
def reduce(v,B):
 v=list(map(Q,v))
 for j,b in B:
  t=v[j]
  if t:v=[a-t*c for a,c in zip(v,b)]
 return tuple(v)
pat=[sum((((w>>(i-1)&1)if i else 0)^((w>>(j-1)&1)if j else 0))<<k for k,(i,j)in enumerate(P))for w in range(8)]
perms=[tuple(I[tuple(sorted((p[i],p[j])))]for i,j in P)for p in itertools.permutations(range(4))]
mp=[tuple(6*a[i]+b[j]for i in range(6)for j in range(6))for a,b in itertools.product(perms,repeat=2)]
@lru_cache(None)
def canonical(x):
 inds=[i for i in range(36)if x>>i&1]
 return min(sum(1<<m[i]for i in inds)for m in mp)
def term(pos,neg):
 return tuple(int(i in pos)-int(i in neg)for i in range(16))
FARKAS={
 (14208178089,222):[((2,6),(0,4),1),((10,14),(8,12),2),((2,3),(10,11),2),((1,13),(3,15),1),((0,12),(2,14),1)],
 (14224702893,427):[((12,15),(0,3),1),((3,15),(0,12),1),((9,13),(10,14),1),((9,11),(13,15),1),((0,8),(1,9),1),((0,1),(8,9),1)]
}
cnt=Counter();hist=Counter()
for line in open('mub_multi_survivors_lex.txt'):
 x,g,mr,mc,*p=map(int,line.split());profiles=[tuple(p[i:i+3])for i in range(0,len(p),3)]
 assert len(profiles)==12
 cnt['input']+=1
 rows=[sum(pat[w]<<(6*i)for i,w in enumerate(q))for q in itertools.product(*[[w for w in range(1,8)if a>>w&1]for S,a,e in profiles[:6]])]
 cols=[sum(sum((pat[w]>>i&1)<<(6*i+j)for i in range(6))for j,w in enumerate(q))for q in itertools.product(*[[w for w in range(1,8)if a>>w&1]for S,a,e in profiles[6:]])]
 yset={a^b for a,b in itertools.product(rows,cols)};assert x in yset
 if min((y.bit_count(),y)for y in yset)<(x.bit_count(),x):cnt['nonminimal choice']+=1;continue
 if any(y.bit_count()==x.bit_count() and canonical(y)<x for y in yset):cnt['nonminimal relabeling']+=1;continue
 E,R,C=decode(x,g);eqs=set();ineq=set();options=[]
 for T,ss,EE,pp in [(False,R,E,profiles[:6]),(True,C,list(zip(*E)),profiles[6:])]:
  for i,(s,e,(S,alts,eq)) in enumerate(zip(ss,EE,pp)):
   for m in range(3):
    if eq>>m&1:
     for j in M[m]:
      k,l=P[j];eqs.add(vec(P[i],k,l,T))
   ds=local(tuple(s),tuple(e),S,alts,eq,P[i],T);options.append(ds)
   ineq|=set.intersection(*(set(a)for a in ds))
 def rect(k):
  i,j=divmod(k,6);return tuple(int(a//4 in P[i] and a%4 in P[j]) for a in range(16))
 def eqadd(k,l):eqs.add(tuple(a-b for a,b in zip(rect(k),rect(l))))
 for t in range(4):
  for a,b in M:
   u=[6*a+j for j in range(6)if E[a][j] and t in P[j]]
   v=[6*b+j for j in range(6)if E[b][j] and t in P[j]]
   if len(u)==len(v)==1:eqadd(u[0],v[0])
   u=[6*i+a for i in range(6)if E[i][a] and t in P[i]]
   v=[6*i+b for i in range(6)if E[i][b] and t in P[i]]
   if len(u)==len(v)==1:eqadd(u[0],v[0])
 for A,B in itertools.product(M,repeat=2):
  keys=[6*i+j for i in A for j in B if E[i][j]]
  if len(keys)==2:eqadd(*keys)
 B=rref(tuple(sorted(eqs)))
 contradiction=False
 for T,pp in [(False,profiles[:6]),(True,profiles[6:])]:
  for i,(S,alts,eq) in enumerate(pp):
   for m in range(3):
    if all(not any(reduce(vec(P[i],*P[j],T),B))for j in M[m]) and not(eq>>m&1):contradiction=True
 if contradiction:cnt['forced extra mult']+=1;continue
 # A degree-one node in a full-block even chart forces both pairs
 # of the neighboring complementary matching to be multiply balanced.
 H=[[sum(E[i][j]for i in A for j in B)for B in M]for A in M]
 leaf=False
 if all(sum(a)==0 for a in R+C) and all(h in (0,4)for row in H for h in row):
  for b in range(3):
   adj=[a for a in range(3)if H[a][b]]
   if len(adj)==1 and any(not(mr>>i&1)for i in M[adj[0]]):leaf=True
  for a in range(3):
   adj=[b for b in range(3)if H[a][b]]
   if len(adj)==1 and any(not(mc>>j&1)for j in M[adj[0]]):leaf=True
 if leaf:cnt['degree-one contradiction']+=1;continue
 # Exact elimination: each possible strict local order is inconsistent on the rational quotient.
 dead=False
 for ds in options:
  os=set()
  for a in ds:
   v=frozenset(reduce(w,B)for w in a)
   if any(not any(w)for w in v):continue
   if any(tuple(-z for z in w)in v for w in v):continue
   os.add(v)
  if not os:dead=True;break
 if dead:cnt['dead local order']+=1;hist[x,g]+=1;continue
 # The last two stated rational conic certificates use common local comparisons only.
 assert (x,g)in FARKAS
 cert=[(term(a,b),w)for a,b,w in FARKAS[x,g]]
 assert all(v in ineq and w>0 for v,w in cert)
 comb=tuple(sum(w*v[i]for v,w in cert)for i in range(16))
 assert not any(reduce(comb,B))
 cnt['Farkas contradiction']+=1;hist[x,g]+=1
assert cnt=={'input':564,'nonminimal choice':5,'nonminimal relabeling':9,'forced extra mult':440,'degree-one contradiction':96,'dead local order':12,'Farkas contradiction':2},cnt
print('PASS all multiply-balanced positive residue profiles:',dict(cnt))
print('mixed exact residue hist:',dict(hist))
