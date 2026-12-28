from itertools import product
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy.polys.domains import ZZ
from math import prod
def snf(A):
 D=smith_normal_form(A,domain=ZZ)
 return [abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i]]
def complement_factors(ns):
 # A direct product of cyclic groups -> invariant factors sorted by prime valuations.
 primes=[2,3,5,7,11,13,17,19]
 vals=[]
 for p in primes:
  v=[]
  for x in ns:
   a=0
   while x%p==0:x//=p;a+=1
   v.append(a)
  vals.append(sorted(v))
 return [d for d in [prod(p**v[i]for p,v in zip(primes,vals))for i in range(len(ns))]if d>1]
def make(p,ns,ls):
 assert all(pow(l,n,p)==1 for l,n in zip(ls,ns))
 A=list(product(*(range(n)for n in ns)))
 def chi(a):return prod(pow(l,v,p)for l,v in zip(ls,a))%p
 def add(a,b):return tuple((x+y)%n for x,y,n in zip(a,b,ns))
 E=list(product(range(p),A));ix={x:i for i,x in enumerate(E)}
 def mul(g,h):
  (t,a),(s,b)=g,h
  return ((t+chi(a)*s)%p,add(a,b))
 def conjkey(g):
  t,a=g
  if chi(a)!=1:return 0,a
  return min(t*chi(b)%p for b in A),a
 reps=[i for i,g in enumerate(E)if g!=conjkey(g)]
 classes={conjkey(g)for g in E}
 return E,ix,mul,conjkey,reps,len(classes),add
def matrix(E,ix,mul,reps):
 n=len(E)
 def rr(x,y,j,rev):return int(ix[mul(E[y],E[x])if rev else mul(E[x],E[y])]==j)-int(x==j)-int(y==j)+int(j==0)
 return Matrix([[rr(x,y,j,False)for j in range(1,n)]+[rr(x,y,j,True)for j in reps]for x,y in product(range(1,n),repeat=2)]).T
cases=[
 ('S3',3,[2],[2]),('D10',5,[2],[4]),('D14',7,[2],[6]),
 ('C3rtC4',3,[4],[2]),('C3rtC6',3,[6],[2]),('C3rtC2xC2',3,[2,2],[2,1]),
 ('C3rtC4xC2',3,[4,2],[2,1]),('C5rtC4',5,[4],[2]),
 ('C5rtC8',5,[8],[2]),('C7rtC3',7,[3],[2]),('C7rtC6',7,[6],[3]),
 ('C7rtC9',7,[9],[2]),('C7rtC3xC2',7,[3,2],[2,1]),('C7rtC3xC3',7,[3,3],[2,1]),
 ('C11rtC5',11,[5],[3]),('C11rtC10',11,[10],[2]),('C13rtC12',13,[12],[2])
]
groups=literalPairs=snfGroups=snfCols=0
for name,p,ns,ls in cases:
 E,ix,mul,key,reps,k,add=make(p,ns,ls);n=len(E)
 for x,y in product(E,repeat=2):
  xy,yx=mul(x,y),mul(y,x)
  assert key(xy)==key(yx) and xy[1]==yx[1]==add(x[1],y[1])
  literalPairs+=1
 invs=complement_factors(ns)
 if n<=42:
  A=matrix(E,ix,mul,reps);D=snf(hermite_normal_form(A))
  assert len(D)==2*n-k-1 and [v for v in D if v>1]==invs,(name,D,invs)
  snfGroups+=1;snfCols+=A.cols
 print(name,'size',n,'classes',k,'expected torsion',invs,flush=True)
 groups+=1
print(dict(groups=groups,literalPairs=literalPairs,snfGroups=snfGroups,snfCols=snfCols))
# Graph test for S3, 3 vertices, one single order edge, two both-order edges
E,ix,mul,key,reps,k,add=make(3,[2],[2]);n=len(E)
edges=[(0,1,False),(0,2,True),(1,2,True)]
def col(w):
 out=[1]
 for i in range(3):out += [int(w[i]==j)for j in range(1,n)]
 for a,b,double in edges:
  x,y=E[w[a]],E[w[b]]
  out += [int(ix[mul(x,y)]==j)for j in range(1,n)]
  if double:out += [int(ix[mul(y,x)]==j)for j in reps]
 return out
M=Matrix([col(w)for w in product(range(n),repeat=3)]).T
D=snf(hermite_normal_form(M));assert len(D)==37 and [v for v in D if v>1]==[2,2,2]
print(dict(graphCols=M.cols,graphRank=len(D),graphTorsion=[v for v in D if v>1]))
