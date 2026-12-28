from itertools import product,permutations
from collections import defaultdict,Counter
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
def poly(*terms):
 r=defaultdict(int)
 for coeff,w in terms:
  for eps in product((-1,1),repeat=len(w)):
   r[sum(a*b for a,b in zip(eps,w))]+=coeff
  # scaled integer coefficients include 2^degree factors externally
 return {e:c for e,c in r.items() if c}
def lead(p):return max(p.items(),default=(0,0))
def roles(k):
 u,v=E[k];w,z=[i for i in range(4) if i not in (u,v)];p=[u,v,w,z]
 return [E.index(tuple(sorted((p[a],p[b])))) for a,b in E]
ROLES=[roles(k) for k in range(6)]
def cos_limit(w,k):
 r,a,b,o,c,d=[w[i] for i in ROLES[k]]
 N=poly((2,[a,b]),(2,[c,d]),(1,[r,a,c]),(1,[r,b,d]),(-1,[r,r,o]),(4,[o]))
 A=poly((1,[r,r]),(1,[a,a]),(1,[d,d]),(1,[r,a,d]),(-4,[]))
 B=poly((1,[r,r]),(1,[b,b]),(1,[c,c]),(1,[r,b,c]),(-4,[]))
 n,x=lead(N);a,y=lead(A);b,z=lead(B)
 if x==0 or 2*n<a+b:return (0,0,1)
 if 2*n>a+b:return (1 if x>0 else -1,1,1)
 from fractions import Fraction
 f=min(Fraction(x*x,4*y*z),Fraction(1));return (1 if x>0 else -1,f.numerator,f.denominator)

from fractions import Fraction as Q
from random import Random
from math import prod
triangles=((0,1,5),(0,2,4),(1,2,3),(3,4,5))
def regime(w):
 S=[w[j]+w[j+3] for j in range(3)];M=max(S);I={j for j in range(3) if S[j]==M}
 Ts=[sum(w[j] for j in x) for x in triangles];T=max(Ts);J=set(triangles[Ts.index(T)])
 if T>=2*M:assert Ts.count(T)==1
 m=len(I);sign=(T>2*M)-(T<2*M)
 C=(1,1,1);Z=(0,0,1);H=(1,1,4);NH=(-1,1,4);QTR=(1,1,2)
 v=[C]*6
 if sign>0:
  for j in J:v[j]=Z
 elif sign<0:
  if m==1:
   v=[(-1,1,1) if j%3 in I else C for j in range(6)]
  elif m==2:v=[Z if j%3 in I else C for j in range(6)]
  else:v=[H]*6
 elif m==1:
  j=next(iter(J & {k for k in range(6) if k%3 in I}))
  for k in J:v[k]=H
  v[j]=NH;v[(j+3)%6]=H
 elif m==2:
  for j in J:
   v[j]=Z if j%3 in I else QTR
   if j%3 in I:v[(j+3)%6]=QTR
 else:
  v=[(1,1,8) if j in J else (1,9,16) for j in range(6)]
 return (m,sign),v
def determinant_polynomial(w):
 a,b,c,d,e,f=w
 return poly((16,[]),*((-4,[x,x]) for x in w),
             (-4,[a,b,f]),(-4,[a,c,e]),(-4,[b,c,d]),(-4,[d,e,f]),
             (1,[a,a,d,d]),(1,[b,b,e,e]),(1,[c,c,f,f]),
             (-2,[a,d,b,e]),(-2,[a,d,c,f]),(-2,[b,e,c,f]))
def direct_det(xs):
 G=[[Q(1) if i==j else -xs[E.index(tuple(sorted((i,j))))] for j in range(4)] for i in range(4)]
 return sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))*prod(G[i][p[i]] for i in range(4)) for p in permutations(range(4)))
def evaluate(P,z):return sum(c*z**e for e,c in P.items())
def detformula(xs):
 a,b,c,d,e,f=xs;p=a*d;q=b*e;r=c*f
 return 1-sum(x*x for x in xs)-2*(a*b*f+a*c*e+b*c*d+d*e*f)+p*p+q*q+r*r-2*(p*q+p*r+q*r)
R=Random(291140)
counts=Counter()
def check(w):
 reg,v=regime(w);counts[reg]+=1
 D=determinant_polynomial(w);ex,lc=lead(D)
 assert lc!=0 and sum(D.values())==-256
 assert (lc>0)==(reg==(1,-1))
 for k in range(6):
  assert cos_limit(w,k)==v[k],(w,reg,k,cos_limit(w,k),v[k])
for w in product(range(1,7),repeat=6):check(w)
for _ in range(3000):
 w=[R.randrange(1,31) for j in range(6)]
 check(w)
for _ in range(500):
 w=[R.randrange(1,13) for j in range(6)]
 z=Q(R.randrange(3,11),2);x=[(z**v+z**(-v))/2 for v in w]
 D=determinant_polynomial(w);assert evaluate(D,z)==16*direct_det(x)==16*detformula(x)
 for k in range(6):
  r,a,b,o,c,d=[x[j] for j in ROLES[k]]
  N=a*b+c*d+r*(a*c+b*d)-(r*r-1)*o
  A=r*r+a*a+d*d+2*r*a*d-1;B=r*r+b*b+c*c+2*r*b*c-1
  assert A*B-N*N==-(r*r-1)*direct_det(x)
 # exact leading-term sign at finite z beyond sum of absolute lower coefficients
 z=Q(2+sum(abs(c) for c in D.values()))
 assert (evaluate(D,z)>0)==(lead(D)[1]>0)
print('all regimes',dict(sorted(counts.items())),sum(counts.values()),'500 actual determinant panels, 3000 physical cosine identities')

# Actual 18-cell protected face pairing and degree reconstruction.
p0=list(range(9));p1=[1,2,0,4,5,3,7,8,6];p2=[3,4,7,6,2,0,8,5,1];p3=[4,5,6,0,8,7,1,3,2]
parent=list(range(18*6));vp=list(range(18*4));ep=list(range(18*12));adj=defaultdict(set)
def find(P,x):
 while x!=P[x]:
  P[x]=P[P[x]];x=P[x]
 return x
def union(P,x,y):P[find(P,x)]=find(P,y)
for f,p in enumerate([p0,p1,p2,p3]):
 assert sorted(p)==list(range(9))
 for i,j in enumerate(p):
  j+=9;adj[i].add(j);adj[j].add(i)
  for k,(u,v) in enumerate(E):
   if f not in (u,v):
    union(parent,6*i+k,6*j+k)
    for z in (0,1):union(ep,12*i+2*k+z,12*j+2*k+z)
  for v in range(4):
   if v!=f:union(vp,4*i+v,4*j+v)
seen={0};todo=[0]
for i in todo:
 for j in adj[i]:
  if j not in seen:seen.add(j);todo.append(j)
assert len(seen)==18
assert all(find(ep,12*i+2*k)!=find(ep,12*i+2*k+1) for i in range(18) for k in range(6))
pairs=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),(1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[(a,3,4,b,8,9) for a,b in pairs]
owners={}
for i,row in enumerate(rows):
 for k,e in enumerate(row):
  assert owners.setdefault(find(parent,6*i+k),e)==e
assert len(owners)==10 and len(set(owners.values()))==10
assert Counter(sum((list(r) for r in rows),[]))=={0:6,1:6,2:6,3:18,4:18,5:6,6:6,7:6,8:18,9:18}
assert len({find(vp,4*i+v) for i in range(18) for v in range(4)})==4
# Actual positive target limit, using exact angle/pi for these three regimes.
w=[3,3,3,7,5,6,4,5,1,3]
angles={5:[Q(1,3),Q(1,3),Q(1,3),Q(2,3),0,0],
        6:[0,Q(1,2),Q(1,2),Q(1,4),Q(1,4),Q(1,4)],
        7:[0,Q(1,2),Q(1,2),Q(1,2),0,0]}
anglecos={0:(1,1,1),Q(1,3):(1,1,4),Q(2,3):(-1,1,4),Q(1,2):(0,0,1),Q(1,4):(1,1,2)}
tot=[Q(0)]*10;globalreg=Counter()
for row in rows:
 ww=[w[e] for e in row];rg,v=regime(ww);globalreg[rg]+=1
 assert lead(determinant_polynomial(ww))[1]<0
 for k,e in enumerate(row):
  alpha=angles[row[3]][k];assert cos_limit(ww,k)==anglecos[alpha]
  tot[e]+=alpha
assert tot==[Q(2,3),Q(2,3),Q(2,3),Q(8),Q(8),Q(4),Q(3,2),Q(3),Q(3,2),Q(3,2)]
assert all(x>0 for x in tot)
assert globalreg=={(1,0):6,(2,0):6,(3,1):6}
D=determinant_polynomial([3,7,5,6,1,3]);assert len(D)==35 and lead(D)==(18,-3) and all(c<0 for c in D.values())
print('first regime all-time ordinary: 35 strictly negative Laurent coefficients')
print('literal 18-cell all-positive owner targets, local zeros',dict(globalreg),[str(x) for x in tot])
