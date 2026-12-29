import itertools as it, random, math
from fractions import Fraction as F
from functools import lru_cache
def dot(D,x): return tuple(sum(v*t for v,t in zip(row,x)) for row in zip(*D))
def det(M):
 n=len(M)
 if not n:return 1
 if n==1:return M[0][0]
 return sum((-1)**i*M[0][i]*det([r[:i]+r[i+1:] for r in M[1:]]) for i in range(n))
def sub(D,rows,cols): return [[D[j][i] for j in cols] for i in rows]
def rank(D):
 if not D:return 0
 for k in reversed(range(1,min(len(D),len(D[0]))+1)):
  if any(det(sub(D,R,C)) for R in it.combinations(range(len(D[0])),k) for C in it.combinations(range(len(D)),k)):return k
 return 0
def rows_for(D):
 k=rank(D)
 if not k:return ()
 return next(R for R in it.combinations(range(len(D[0])),k) if any(det(sub(D,R,C)) for C in it.combinations(range(len(D)),k)))
def index(D,R):
 if not R:return 1
 return math.gcd(*[abs(det(sub(D,R,C))) for C in it.combinations(range(len(D)),len(R))])
def own(D,R,y,g):
 return rank(D+[y])==len(R) and index(D+[y],R)==g
def verts(D,U,y,R):
 n=len(D);r=len(R)
 for C in it.combinations(range(n),r):
  M=sub(D,R,C);d=det(M)
  if not d:continue
  N=tuple(i for i in range(n) if i not in C)
  for b in it.product((0,1),repeat=len(N)):
   x=[0]*n
   for i,t in zip(N,b):x[i]=U[i]*t
   z=dot(D,x);w=[y[i]-z[i] for i in R]
   for k,j in enumerate(C):
    x[j]=F(det([row[:k]+[a]+row[k+1:] for row,a in zip(M,w)]),d)
   if all(0<=v<=u for v,u in zip(x,U)) and dot(D,x)==y:yield tuple(x)
def positive_targets(D,U):
 if not D:return {()}
 R=rows_for(D);g=index(D,R)
 lo=tuple(sum(min(0,a*u) for a,u in zip(row,U)) for row in zip(*D))
 hi=tuple(sum(max(0,a*u) for a,u in zip(row,U)) for row in zip(*D))
 out=set()
 for y in it.product(*[range(a,b+1) for a,b in zip(lo,hi)]):
  if not own(D,R,y,g):continue
  V=list(verts(D,U,y,R))
  if V and all(min(x[i] for x in V)<u and max(x[i] for x in V)>0 for i,u in enumerate(U)):out.add(y)
 return out
def support(D,U,m):
 if not D:return {()}
 return {dot(D,x) for x in it.product(*[range(m*u+1) for u in U])}
def passes(D,U,Y,m):
 S=support(D,U,m);return all(tuple(m*a for a in y) in S for y in Y)
rng=random.Random(20261230)
cases=targets=checks=coloops=0
for r in [1,2,3]:
 for k in range(8):
  n=r+1+(k%2)
  D=[tuple(int(i==j) for i in range(r)) for j in range(r)]
  D +=[tuple(rng.randint(-1,2) for _ in range(r)) for _ in range(n-r)]
  I=[i for i in range(n) if rank(D[:i]+D[i+1:])<r]
  E=[d for i,d in enumerate(D) if i not in I]
  if not E:continue
  coloops+=len(I); U0=[1]*len(E);Y0=positive_targets(E,U0);targets+=len(Y0)
  # test capacities 2 on coloops to produce positive integer fixed coordinates.
  for t in range(2):
   U=[2 if i in I else 1+rng.randrange(2) for i in range(n)]
   Y=positive_targets(D,U);targets+=len(Y)
   for m in range(1,4):
    assert passes(D,U,Y,m)==passes(E,U0,Y0,m) or not passes(E,U0,Y0,m)
    # universal test implication; reverse may use different U, namely unit on core
    checks+=1
  U=[2 if i in I else 1 for i in range(n)]
  Y=positive_targets(D,U)
  for m in range(1,4):
   assert passes(D,U,Y,m)==passes(E,U0,Y0,m);checks+=1
  cases+=1
# connected mixed hard examples, actual cycles + default bridges.
hard=0
for r in range(2,5):
 for W in range(3,13):
  unit=lambda j:tuple(int(i==j) for i in range(r))
  A=tuple((W-1)*a for a in unit(0));B=tuple(W*a for a in unit(0))
  D=[A,B]+[d for j in range(1,r) for d in [unit(j),tuple(a+b for a,b in zip(A,unit(j)))]]
  assert rank(D)==r and index(D,range(r))==1
  assert max(abs(det(sub(D,range(r),C))) for C in it.combinations(range(len(D)),r))==W
  assert all(rank(D[:i]+D[i+1:])==r for i in range(len(D)))
  t=F(1,W+r*(W-1));x=[t,t]+[q for _ in range(r-1) for q in [1-t,t]]
  z=[-1,1]+[q for _ in range(r-1) for q in [1,0]]
  assert all(0<a<1 for a in x) and dot(D,x)==(1,)*r and dot(D,z)==(1,)*r
  # actual matching cycles, each indexed vertex distinct, connect bridge from previous left to next right.
  records=[]; offset=0
  for i,d in enumerate(D):
   l=max(2,sum(d)); colors=[j+1 for j,a in enumerate(d) for _ in range(a)]+[0]*(l-sum(d))
   for j in range(l):
    records += [(offset+j,offset+j,colors[j],x[i],z[i]),(offset+j,offset+(j+1)%l,0,1-x[i],1-z[i])]
   if i:records.append((offset-1,offset,0,F(1),1))
   offset+=l
  for p in range(3):
   for a in set(e[p] for e in records):
    q=sum(e[3] for e in records if e[p]==a);s=sum(e[4] for e in records if e[p]==a)
    assert q==s and q>0
  assert all(e[3]>0 for e in records)
  C=(W-1)*(W-2)
  for m in range(1,C+W+3):
   feasible=any((m-(W-1)*a)>=0 and (m-(W-1)*a)%W==0 for a in range(m+1))
   if m==C-1:assert not feasible
   if m>=C:assert feasible
  hard+=1
print(f'PASS {cases} matrices, {coloops} coloop deletions, {targets} positive lattice targets, {checks} unit-zonotope scale comparisons, {hard} connected indecomposable actual sharp-order controls')
