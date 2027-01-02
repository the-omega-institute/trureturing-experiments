"""Exact literal tetrahedral quantum-block rank classification replay.
No floating eigenvalues or numeric PSD tests. All Gram entries rational.
General complex and arbitrary rank claims are analytic."""
from itertools import combinations, permutations
from collections import defaultdict,Counter
from fractions import Fraction as Q
import sympy as s
faces=[(0,1,2),(0,3,1),(0,2,3),(1,3,2)]
F=[((v,),tuple(sorted((v,f[(j+k)%3]))),tuple(sorted(f)))
   for k in (1,2) for f in faces for j,v in enumerate(f)]
assert len(set(F))==24
def share(i,j):return any(a==b for a,b in zip(F[i],F[j]))
def chk_set(S):assert len(S)==len(set(S)) and all(not share(i,j) for i,j in combinations(S,2))
def drop(h,j):return h[:j]+h[j+1:]
# Actual full pair rows and signed flag support.
rows=[defaultdict(list) for _ in range(3)]
for h in range(24):
 for j in range(3):rows[j][drop(F[h],j)].append(h)
assert all(len(r)==12 and all(len(xs)==2 and (xs[0]<12)!=(xs[1]<12) for xs in r.values()) for r in rows)
# connected signed adjacency
seen={0}
while True:
 new=seen|{j for row in rows for xs in row.values() if any(i in seen for i in xs) for j in xs}
 if new==seen:break
 seen=new
assert len(seen)==24

# Exact golden-ratio coordinate ring Z[phi], phi^2=phi+1.
Z=(0,0);O=(1,0);N=(-1,0);P=(0,1);M=(0,-1)
coords=[(Z,N,M),(N,M,Z),(M,Z,N),(P,Z,N),(P,Z,O),(O,M,Z),
        (Z,O,M),(N,P,Z),(O,P,Z),(Z,N,P),(Z,O,P),(M,Z,O)]
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):a,b=x;c,d=y;return (a*c+b*d,a*d+b*c+b*d)
def dot(u,v):
 out=Z
 for x,y in zip(u,v):out=add(out,mul(x,y))
 return out
assert len(set(coords))==12
assert all(dot(x,x)==(2,1) for x in coords)
geo=0
for i,j in combinations(range(12),2):
 val=dot(coords[i],coords[j])
 assert val==(0,1) if share(i,j) else val in ((0,-1),(-2,-1))
 geo+=1

# Actual W by relation weights, exact original incidence.
W=s.Matrix(12,12,lambda i,j:0 if i==j else sum(a*int(F[i][k]==F[j][k]) for k,a in enumerate((3,-3,-2))))
E=[(i,j) for i,j in combinations(range(12),2) if share(i,j)]
assert len(E)==30
for i,j in combinations(range(12),2):
 assert sum(x==y for x,y in zip(F[i],F[j]))<=1
 assert (W[i,j]!=0)==share(i,j)
x=s.Symbol('x');cp=(x+1)*(x+4)**2*(x**3-3*x**2-60*x-20)**3
assert s.expand(W.charpoly(x).as_expr()-cp)==0
f=lambda x:x**3-3*x**2-60*x-20
assert [s.sign(f(z)) for z in [-10,-1,0,10]]==[-1,1,-1,1]
D=[W[:k,:k].det() for k in range(2,13)]
assert D==[-4,-16,36,64,-1040,7056,-10780,83006,-97020,112000,-128000]
piv=[s.sign(D[j+1]/D[j]) for j in range(10)]
assert piv==[1,-1,1,-1,-1,-1,-1,-1,-1,-1]
# Direct rational block Schur elimination independent of characteristic polynomial.
S=[[Q(int(W[i,j])) for j in range(12)] for i in range(12)]
assert S[0][:2]==[0,-2] and S[1][:2]==[-2,0]
T=[[S[i][j]+(S[i][0]*S[1][j]+S[i][1]*S[0][j])/2 for j in range(2,12)] for i in range(2,12)]
signs=[]
while T:
 p=T[0][0];assert p;signs.append(1 if p>0 else -1)
 T=[[T[i][j]-T[i][0]*T[0][j]/p for j in range(1,len(T))] for i in range(1,len(T))]
assert signs==list(map(int,piv))
assert (1+signs.count(1),1+signs.count(-1))==(3,9)
# Exact independent-set packing and clique numbers for endpoint graph.
ind=[t for k in range(1,13) for t in combinations(range(12),k) if all(not share(i,j) for i,j in combinations(t,2))]
cl=[t for k in range(1,13) for t in combinations(range(12),k) if all(share(i,j) for i,j in combinations(t,2))]
assert max(map(len,ind))==max(map(len,cl))==3

# Primitive stable color classes, sign-block labels 0..11,12..23.
def classes_from_pairs(pairs):
 groups=defaultdict(list)
 for h,c in pairs:groups[c].append(h)
 return list(map(tuple,groups.values()))
P10=classes_from_pairs(enumerate([0,1,2,1,3,2,3,0,2,0,1,3]))
legacy=[0,1,2,3,4,5,4,2,3,0,1,5,3,5,1,0,2,4,0,4,5,1,3,2]
P11=classes_from_pairs((h+k*12,legacy[2*h+k]) for h in range(12) for k in range(2))
P12=[(0,4,19,21),(2,15,20,21),(5,14,18,22),(10,14,17,18),
     (7,9,12,16),(1,8,15,23),(11,12,17,20),(3,13,19,22),(6,13,16,23)]
def permflag(h,perm):
 f=F[h]
 return F.index(tuple(tuple(sorted(perm[a] for a in face)) for face in f))
even=[p for p in permutations(range(4)) if sum(p[i]>p[j] for i,j in combinations(range(4),2))%2==0]
assert len(even)==12
assert {permflag(0,p) for p in even}==set(range(12))
assert {permflag(12,p) for p in even}==set(range(12,24))
P13=[tuple(permflag(h,p) for h in (0,16,19,21)) for p in even]
def validate_classes(C,p,q):
 cnt=Counter()
 for S in C:chk_set(S);cnt.update(S)
 assert [cnt[i] for i in range(24)]==[p]*12+[q]*12
 assert len(C)==max(4*p,4*q,3*(p+q))
 for i,j in combinations(range(24),2):
  if share(i,j):assert not any(i in S and j in S for S in C)
 return C
for C,p,q in [(P10,1,0),(P11,1,1),(P12,1,2),(P13,1,3)]:validate_classes(C,p,q)
def swap(C):return [tuple(permflag(h,(1,0,2,3)) for h in S) for S in C]
def pack(p,q):
 if p<q:return swap(pack(q,p))
 if p>=3*q:return swap(P13)*q+P10*(p-3*q)
 d=p-q;a,b=divmod(d,2)
 return swap(P13)*a+swap(P12)*b+P11*(q-a-b)
npack=colors=0
for p in range(16):
 for q in range(16):
  if p+q==0:continue
  C=validate_classes(pack(p,q),p,q);npack+=1;colors+=len(C)

# Build actual rational Gram entries by block factors. Raw L+, L- rows
# rational; common normalization 12 Tr(A+B) applied to every entry.
def gram(Lp,Lm,r):
 p,q=len(Lp),len(Lm);assert p+q
 C=validate_classes(pack(p,q),p,q)
 # Actual weighted Gram factor row support indexed by color; columns (flag,Q-index)
 vectors=[{} for S in C]
 for h in range(24):
  L=Lp if h<12 else Lm
  ix=[j for j,S in enumerate(C) if h in S]
  assert len(ix)==len(L) and all(len(row)==r for row in L)
  for j,ls in zip(ix,L):
   for z,a in enumerate(ls):
    if a:vectors[j][h,z]=Q(a)
 total=12*sum(Q(a)*Q(a) for L in (Lp,Lm) for row in L for a in row)
 assert total>0
 rho=defaultdict(Q)
 for v in vectors:
  for a,x in v.items():
   for b,y in v.items():rho[a,b]+=x*y/total
 assert sum(x for (a,b),x in rho.items() if a==b)==1
 A=[[sum(Q(row[u])*Q(row[v]) for row in Lp)/total for v in range(r)] for u in range(r)]
 B=[[sum(Q(row[u])*Q(row[v]) for row in Lm)/total for v in range(r)] for u in range(r)]
 assert sum(12*(A[i][i]+B[i][i]) for i in range(r))==1
 # Check all principal Q blocks and conflicts on complete flag tensor labels.
 for h in range(24):
  for u,v in ((u,v) for u in range(r) for v in range(r)):
   assert rho.get(((h,u),(h,v)),0)==(A if h<12 else B)[u][v]
 for ((h,u),(k,v)),a in rho.items():
  if h!=k and share(h,k):assert a==0
 # Full actual reduced matrices (including all Q off-diagonal entries).
 for j in range(3):
  red=defaultdict(Q)
  for ((h,u),(k,v)),a in rho.items():
   if F[h][j]==F[k][j]:red[(drop(F[h],j),u),(drop(F[k],j),v)]+=a
  expected={((row,u),(row,v)):A[u][v]+B[u][v] for row in rows[j] for u in range(r) for v in range(r) if A[u][v]+B[u][v]}
  assert {k:v for k,v in red.items() if v}==expected
 # Verify actual factor full row rank: rational orthogonal-coordinate cases
 # have disjoint column supports; other small cases use exact elimination.
 nonempty=all(vectors)
 disjoint=sum(len(v) for v in vectors)==len(set().union(*(set(v) for v in vectors)))
 if disjoint:assert nonempty
 else:
  M=s.Matrix([[s.Rational(v.get((h,z),0).numerator,v.get((h,z),Q(0)).denominator) for h in range(24) for z in range(r)] for v in vectors])
  assert M.rank()==len(C)
 # rank of raw block maps and side σ checked by exact rational rank.
 for L,k in [(Lp,p),(Lm,q)]:
  if L:assert s.Matrix(L).rank()==k
  else:assert k==0
 SA=s.Matrix(A);SB=s.Matrix(B);ss=(SA+SB).rank()
 return len(C),sum(bool(v) for v in rho.values()),sum(bool(v) and a!=b for (a,b),v in rho.items()),ss,SA*SB!=SB*SA

checks=entries=coh=0
for p in range(9):
 for q in range(9):
  if not p+q:continue
  r=p+q
  Lp=[[int(j==i) for j in range(r)] for i in range(p)]
  Lm=[[int(j==p+i) for j in range(r)] for i in range(q)]
  d,e,c,ss,nc=gram(Lp,Lm,r)
  assert d==max(4*p,4*q,3*r) and ss==r and not nc
  checks+=1;entries+=e;coh+=c
# Noncommuting A,T and overlapping supports. Also singular side density.
raw=[
 ([[1,2]],[[1,0]],2),
 ([[1,2,0]],[[1,0,0]],3), # singular sigma
 ([[1,1,0],[0,1,2]],[[1,0,1]],3),
 ([[1,1,0],[0,1,2]],[[2,1,1],[1,0,2]],3),
 ([[1,0]],[[1,1],[0,1]],2),
 ([[1,0,0],[0,1,0]],[[1,1,0],[1,2,0]],3)]
noncomm=singular=0
for Lp,Lm,r in raw:
 d,e,c,ss,nc=gram(Lp,Lm,r)
 assert d==max(4*len(Lp),4*len(Lm),3*(len(Lp)+len(Lm)))
 noncomm+=int(nc);singular+=int(ss<r);checks+=1;entries+=e;coh+=c
assert noncomm>=4 and singular>=2
for ss in range(1,51):
 opt=min(max(4*p,4*q,3*(p+q)) for p in range(ss+1) for q in range(ss+1) if p+q>=ss)
 assert opt==(4 if ss==1 else 3*ss)
 for p,q in ((p,q) for p in range(ss+1) for q in range(ss+1) if p+q>=ss):
  d=max(4*p,4*q,3*(p+q))
  if ss>=2:assert (d==3*ss)==(p+q==ss and 4*p<=3*ss and 4*q<=3*ss)
print('exact phi pairs',geo,'weighted edges',len(E),'inertia',(3,0,9),
      'projective packing',3,'mixed charts',npack,'color slots',colors,
      'literal block Gram panels',checks,'nonzero entries',entries,'coherence',coh,
      'noncommuting controls',noncomm,'singular controls',singular,'support ranks checked',50,'PASS')
