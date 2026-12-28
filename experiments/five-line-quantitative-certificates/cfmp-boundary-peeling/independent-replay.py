from fractions import Fraction as Q
from itertools import permutations,combinations
from collections import Counter
from random import Random
P=[[0,1,2,3,4,5,6,7,8],[1,2,0,4,5,3,7,8,6],[3,4,7,6,2,0,8,5,1],[4,5,6,0,8,7,1,3,2]]
inv=[[p.index(i) for i in range(9)]for p in P]
edge=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
def nb(c,f):return 9+P[f][c] if c<9 else inv[f][c-9]
def comp(faces):
 seen=set();out=[]
 for a in range(18):
  if a in seen:continue
  q=[a];seen.add(a)
  for b in q:
   for f in faces:
    z=nb(b,f)
    if z not in seen:seen.add(z);q.append(z)
  out.append(sorted(q))
 return out
assert len(comp(range(4)))==1
own={};owners=[]
for j,e in enumerate(edge):
 for C in comp([f for f in range(4)if f not in e]):
  n=len(owners);owners.append((j,C))
  for c in C:own[c,j]=n
assert [len(C) for _,C in owners]==[6,6,6,18,18,6,6,6,18,18]
rows=[[own[c,j] for j in range(6)]for c in range(18)]
assert all(r[1:3]==[3,4] and r[4:]==[8,9] for r in rows)
pairs=Counter((r[0],r[3])for r in rows)
assert pairs==Counter({(0,5):2,(1,5):2,(2,5):2,(0,6):3,(1,6):2,(2,6):1,(0,7):1,(1,7):2,(2,7):3})
for a in range(4):
 assert len(comp([f for f in range(4)if f!=a]))==1
 assert sum(a in edge[j] for j,_ in owners)==5
# Independent Gram polynomial and exact first, second derivatives as multilinear expansion.
perm=[(p,(-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4)))for p in permutations(range(4))]
slot={e:j for j,e in enumerate(edge)}
def polydelta(x):
 delta=Q(0);g=[Q(0)]*6;H=[[Q(0)]*6 for _ in range(6)]
 for p,sgn in perm:
  used=[slot[tuple(sorted((i,p[i])))]for i in range(4)if i!=p[i]]
  c=-sgn*(-1)**len(used)
  z=Q(c)
  for j in used:z*=x[j]
  delta+=z
  for a,j in enumerate(used):
   y=Q(c)
   for b,k in enumerate(used):
    if b!=a:y*=x[k]
   g[j]+=y
   for b,k in enumerate(used):
    if b==a:continue
    y=Q(c)
    for d,l in enumerate(used):
     if d not in (a,b):y*=x[l]
    H[j][k]+=y
 return delta,g,H
def N(x,i):
 u,v=edge[i];a,b=[k for k in range(4)if k!=u and k!=v]
 X=lambda j,k:x[slot[tuple(sorted((j,k)))]]
 r=X(u,v);s=X(u,a);t=X(u,b);o=X(a,b);c=X(v,b);d=X(v,a)
 return s*t+c*d+r*s*c+r*t*d-(r*r-1)*o
opp=[3,4,5,0,1,2]
xshared=list(map(Q,[2,50,2,5,2,2,Q(9,4),Q(7,4),5,2]))
frozen=set();boundary=[]
for c,row in enumerate(rows):
 x=[xshared[j] for j in row];D,g,H=polydelta(x);r=x[0];o=x[3]
 expected={(Q(2),Q(2)):0,(Q(50),Q(2)):0,(Q(2),Q(9,4)):Q(573,16),(Q(2),Q(7,4)):Q(-579,16),(Q(50),Q(9,4)):Q(-30723,16),(Q(50),Q(7,4)):Q(25725,16)}
 assert D==expected[r,o]
 assert all(g[j]==2*N(x,opp[j])for j in range(6))
 if D>0:frozen.update(row)
 if D==0:
  boundary.append(c);assert row[3]==5
  assert g[3]==(144 if r==2 else -7056)
  assert [j for j in range(6)if N(x,j)<0]==([1,4]if r==2 else[0,3])
assert frozen==set(range(10))-{5} and len(boundary)==6
assert 49*144-7056==0
# Rational boundaries from symmetric adjacent frame with distinct r,A,B, both interior endpoints.
def det(A):
 A=[row[:] for row in A];d=Q(1);n=len(A)
 for i in range(n):
  j=next((j for j in range(i,n)if A[j][i]),None)
  if j is None:return Q(0)
  if j!=i:A[i],A[j]=A[j],A[i];d=-d
  z=A[i][i];d*=z
  for k in range(i+1,n):
   v=A[k][i]/z
   for l in range(i+1,n):A[k][l]-=v*A[i][l]
 return d
rng=Random(299)
counts=Counter()
for k in range(300):
 r=Q(rng.randrange(3,20),2);A=Q(rng.randrange(3,25),2);B=Q(rng.randrange(3,25),2)
 if min(r,A,B)<=1:continue
 for o in [(A-B)**2/(r+1)-1,(A+B)**2/(r-1)+1]:
  if o<=1:continue
  x=[r,A,B,o,A,B];D,g,H=polydelta(x);assert D==0
  Ns=[N(x,j)for j in range(6)]
  assert all(g[j]==2*Ns[opp[j]]for j in range(6))
  C=1/(2*Ns[0]*Ns[3]);assert C>0
  assert all(C==1/(2*Ns[j]*Ns[opp[j]])for j in range(6))
  # true-length Hessian congruence via reciprocal sinh; tangent basis exact.
  M=[[H[i][j]+(x[i]*g[i]/(x[i]**2-1)if i==j else 0) for j in range(6)]for i in range(6)]
  V=[[Q(int(i==j))for i in range(6)]for j in range(1,6)]
  for j,v in zip(range(1,6),V):v[0]=-g[j]/g[0]
  S=[[sum(a[i]*M[i][j]*b[j]for i in range(6)for j in range(6))for b in V]for a in V]
  assert all(det([row[:m]for row in S[:m]])>0 for m in range(1,6))
  counts['boundary']+=1;counts['minor']+=5;counts['normal']+=6
print('carrier rows',pairs,'frozen',frozen,'boundary',boundary)
print(counts)
# Disjunctive direction peeling audited via independent exact Fourier-Motzkin / dual basic supports.
def feasible(A,d):
 rows=[([Q(z)for z in a],Q(-1))for a in A]
 for q in range(d-1,-1,-1):
  P=[(a,b)for a,b in rows if a[q]>0];N=[(a,b)for a,b in rows if a[q]<0]
  Z=[(a[:q]+a[q+1:],b)for a,b in rows if a[q]==0]
  for a,b in P:
   for c,e in N:
    Z.append(([-c[q]*a[j]+a[q]*c[j]for j in range(q)],-c[q]*b+a[q]*e))
  rows=list({(tuple(a),b):(a,b)for a,b in Z}.values())
  if any(all(x==0 for x in a)and b<0 for a,b in rows):return False
 return all(b>=0 for _,b in rows)
def solve_unique(A,b):
 M=[list(map(Q,a))+[Q(c)]for a,c in zip(A,b)];d=len(A[0]);row=0;where=[]
 for j in range(d):
  i=next((k for k in range(row,len(M))if M[k][j]),None)
  if i is None:return None
  M[row],M[i]=M[i],M[row];z=M[row][j];M[row]=[x/z for x in M[row]]
  for k in range(len(M)):
   if k==row:continue
   z=M[k][j];M[k]=[a-z*c for a,c in zip(M[k],M[row])]
  where.append(row);row+=1
 if any(all(x==0 for x in a[:-1])and a[-1] for a in M):return None
 return [M[i][-1]for i in where]
def cert(A,d):
 for k in range(1,min(len(A),d+1)+1):
  for I in combinations(range(len(A)),k):
   B=[[A[i][j]for i in I]for j in range(d)]+[[1]*k]
   q=solve_unique(B,[0]*d+[1])
   if q is not None and all(x>0 for x in q):return I
 raise AssertionError("missing Gordan dual")
stats=Counter()
for rep in range(300):
 d=rng.randrange(1,6);m=rng.randrange(1,7)
 supports=[];A=[]
 for i in range(m):
  S={j for j in range(d)if rng.random()<.65}
  if not S:S={rng.randrange(d)}
  supports.append(S);A.append([rng.randrange(-3,4)if j in S else 0 for j in range(d)])
 U=set(range(d))
 while U:
  B=[i for i,S in enumerate(supports)if S&U]
  if not B:break
  AA=[[A[i][j]for j in sorted(U)]for i in B]
  if feasible(AA,len(U)):break
  I=cert(AA,len(U));removed=set().union(*(supports[B[i]]for i in I))&U
  assert removed;U-=removed;stats['peels']+=1
 # All admissible nonzero support sets. Feasible strict constraints open on S, can
 # perturb to nonzero all coordinates of S; the empty support contributes none.
 union=set()
 for mask in range(1,1<<d):
  S={j for j in range(d)if mask>>j&1}
  AA=[[A[i][j]for j in sorted(S)]for i in range(m)if supports[i]&S]
  if feasible(AA,len(S)):union|=S
  stats['support_tests']+=1
 assert U==union
 stats['profiles']+=1
print('peeling controls',stats)
