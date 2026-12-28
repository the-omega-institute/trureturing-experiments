from fractions import Fraction as F
from itertools import permutations,product
from collections import Counter,defaultdict
from random import Random
from math import prod
R=Random(291785)
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
pairs=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),(1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[(a,3,4,b,8,9) for a,b in pairs]
p0=list(range(9));p1=[1,2,0,4,5,3,7,8,6];p2=[3,4,7,6,2,0,8,5,1];p3=[4,5,6,0,8,7,1,3,2]
face={}
for f,p in enumerate((p0,p1,p2,p3)):
 assert sorted(p)==list(range(9))
 for i,j in enumerate(p):
  j+=9;face[i,f]=j;face[j,f]=i
  for k,(a,b) in enumerate(E):
   if f not in (a,b):assert rows[i][k]==rows[j][k]
assert len(face)==72
# Reconstruct actual owner quotient and link circles, not just row degree counts.
parent=list(range(18*6)); endpoints=list(range(18*12))
def find(P,x):
 while x!=P[x]:
  P[x]=P[P[x]];x=P[x]
 return x
def union(P,x,y):P[find(P,x)]=find(P,y)
for (i,f),j in face.items():
 for k,(a,b) in enumerate(E):
  if f not in (a,b):
   union(parent,6*i+k,6*j+k)
   for z in (0,1):union(endpoints,12*i+2*k+z,12*j+2*k+z)
ownerroots={}
for i,row in enumerate(rows):
 for k,e in enumerate(row):
  assert ownerroots.setdefault(find(parent,6*i+k),e)==e
  assert find(endpoints,12*i+2*k)!=find(endpoints,12*i+2*k+1)
assert len(ownerroots)==10 and len(set(ownerroots.values()))==10
# owner and link actual incidence.
D=Counter(sum((list(row) for row in rows),[]))
assert D=={0:6,1:6,2:6,3:18,4:18,5:6,6:6,7:6,8:18,9:18}
I=[{e for row in rows for k,e in enumerate(row) if v in E[k]} for v in range(4)]
assert I==[{0,1,2,3,4},{0,1,2,8,9},{3,5,6,7,9},{4,5,6,7,8}]
for v in range(4):
 seen={0};todo=[0]
 for i in todo:
  for f in range(4):
   if f==v:continue
   j=face[i,f]
   if j not in seen:seen.add(j);todo.append(j)
 assert len(seen)==18
assert Counter(a for a,b in pairs if b==5)=={0:2,1:2,2:2}
assert Counter(b for a,b in pairs)=={5:6,6:6,7:6}
# Rates and all maximizing local exposed faces.
w=[3,3,3,7,5,6,4,5,1,3];TR=((0,1,5),(0,2,4),(1,2,3),(3,4,5))
reg=Counter()
for row in rows:
 ww=[w[e] for e in row];s=[ww[k]+ww[k+3] for k in range(3)];M=max(s)
 ts=[sum(ww[k] for k in J) for J in TR];T=max(ts)
 J=TR[ts.index(T)]
 assert J==(1,2,3) and ts.count(T)==1
 rg=(s.count(M),(T>2*M)-(T<2*M));reg[rg]+=1
assert reg=={(1,0):6,(2,0):6,(3,1):6}
def target(t,alpha,beta,gamma):
 S=sum(t)
 return [2-4*x for x in t]+[2*S+6*alpha+3*gamma+3,2*S+6*beta+3*gamma+3,6-2*S,3*gamma,3,6*alpha,6*beta]
def aggregate(T,B):
 # Arbitrary exposed local faces independent per cell; T indexed by each b5, B by each b6.
 out=[F(0)]*10;ts=[[],[],[]];alphas=[];betas=[];gammas=[];idx=0;jdx=0
 for row in rows:
  if row[3]==5:
   t=T[idx];idx+=1;ts[row[0]].append(t);a=(1-2*t,t,t,1-t,0,0)
  elif row[3]==6:
   alpha,beta,gamma=B[jdx];jdx+=1;alphas.append(alpha);betas.append(beta);gammas.append(gamma)
   a=(0,alpha+gamma/2,beta+gamma/2,gamma/2,alpha,beta)
  else:a=(0,F(1,2),F(1,2),F(1,2),0,0)
  assert all(x>=0 for x in a)
  assert all(sum(a[k] for k in range(6) if v in E[k])<=1 for v in range(4))
  for k,e in enumerate(row):out[e]+=a[k]
 t=[sum(x)/2 for x in ts]
 alpha,beta,gamma=(sum(alphas)/6,sum(betas)/6,sum(gammas)/6)
 assert out==target(t,alpha,beta,gamma)
 s=sum(out[:3])
 assert out[7]==3 and out[8]+out[9]+2*out[6]==6
 assert out[5]==3+s/2 and out[3]==6-s/2+out[8]+out[6] and out[4]==6-s/2+out[9]+out[6]
 assert sum(out[i]*w[i] for i in range(10))==sum(max(max(sum(w[row[k]] for k in J) for J in TR)/F(2),max(w[row[k]]+w[row[k+3]] for k in range(3))) for row in rows)
def randomsimplex():
 a=R.randrange(0,101);b=R.randrange(0,101-a);return F(a,100),F(b,100),F(100-a-b,100)
for _ in range(5000):
 T=[F(R.randrange(0,101),200) for _ in range(6)];B=[randomsimplex() for _ in range(6)]
 aggregate(T,B)
 t=[F(R.randrange(0,101),200) for _ in range(3)];a,b,g=randomsimplex();k=target(t,a,b,g)
 S=sum(t);u=S/3
 dist=sum((x-2)**2 for x in k)
 assert max(k)>=6 and max(abs(x-2) for x in k)>=4
 # exact decomposition of square-distance into symmetric reduction plus residuals
 assert dist==F(149,3)+156*u*u+48*u+27*(g-F(4,9))**2+16*sum((x-u)**2 for x in t)+36*(a-b)**2
k=target([F(0)]*3,F(5,18),F(5,18),F(4,9))
assert k==[2,2,2,6,6,6,F(4,3),3,F(5,3),F(5,3)]
assert sum((x-2)**2 for x in k)==F(149,3)
print('exposed face averages/compatibility/minimax',5000)
# Exact cofactor cosine and scaled Jacobian checks with rational positive effective invariants.
def det(A):
 n=len(A);return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*prod(A[i][p[i]] for i in range(n)) for p in permutations(range(n)))
def cofac(A,i,j):return (-1)**(i+j)*det([[A[u][v] for v in range(4) if v!=j] for u in range(4) if u!=i])
def normcos(A,k):
 i,j=[a for a in range(4) if a not in E[k]]
 x=cofac(A,i,j);d=cofac(A,i,i)*cofac(A,j,j)
 assert d>0
 return (1 if x>0 else -1 if x<0 else 0)*min(F(1),x*x/d)
def sqsigned(x):return (1 if x>=0 else -1)*x*x
for _ in range(6000):
 x=F(R.randrange(1,101),20);y=F(R.randrange(1,101),20)
 # force ordinary region, including offset tie edges
 if abs(x-y)>1:y=x+F(R.randrange(-20,21),20);y=abs(y) or F(1,20)
 if abs(x-y)>1:x,y=y,x+F(1,100)
 assert abs(x-y)<=1
 d=x-y;s=x+y;h2=1-d*d;Q=1+4*x*y
 A=[[0,0,-F(1,2),-F(1,2)],[0,1,-y,-x],[-F(1,2),-y,0,-F(1,2)],[-F(1,2),-x,-F(1,2),0]]
 assert det(A)==((x-y)**2-1)/4
 expected=[F(1),sqsigned(-d),sqsigned(d),s*s/Q,
           (1 if h2-d*s>=0 else -1)*(h2-d*s)**2/Q,
           (1 if h2+d*s>=0 else -1)*(h2+d*s)**2/Q]
 assert [normcos(A,k) for k in range(6)]==expected
 if h2>0:
  # scaled derivatives by pi*sqrt(h2)
  ad=1+d*s/Q;bd=-1+d*s/Q;as_=h2/Q;bs=as_
  assert ad*bs-as_*bd==2*h2/Q
  assert s*s/Q>d*d # δ<arccos |d|
  assert Q==s*s+h2
 rho=F(R.randrange(1,101),100)
 H=[[0,-rho,-F(1,2),-F(1,2)],[-rho,1,0,0],[-F(1,2),0,0,-F(1,2)],[-F(1,2),0,-F(1,2),0]]
 # normalized star equality must be edge01 (opposite triangle23); physical star center1.
 assert det(H)==(rho*rho-1)/4
 assert [normcos(H,k) for k in range(6)]==[sqsigned(1-2*rho*rho),rho*rho,rho*rho,-rho*rho,F(1),F(1)]
print('effective offset and cofactor/Jacobian identities',6000)
# Uniform ideal allocation and exact Q(phi) Gram.
class P:
 def __init__(self,a=0,b=0):self.a,self.b=F(a),F(b)
 def __add__(self,y):
  y=y if isinstance(y,P) else P(y);return P(self.a+y.a,self.b+y.b)
 __radd__=__add__
 def __neg__(self):return P(-self.a,-self.b)
 def __sub__(self,y):return self+-y
 def __mul__(self,y):
  y=y if isinstance(y,P) else P(y)
  return P(self.a*y.a+self.b*y.b,self.a*y.b+self.b*y.a+self.b*y.b)
 __rmul__=__mul__
 def __pow__(self,n):
  r=P(1)
  for _ in range(n):r=r*self
  return r
 def __eq__(self,y):
  y=y if isinstance(y,P) else P(y);return self.a==y.a and self.b==y.b
phi=P(0,1)
G=[[P(0),-phi,P(-1),P(-1)],[-phi,P(0),P(-1),P(-1)],[P(-1),P(-1),P(0),-phi],[P(-1),P(-1),-phi,P(0)]]
assert phi**2==phi+1
assert det(G)==-phi-2
assert all(cofac(G,i,i)==-2*phi for i in range(4))
assert cofac(G,2,3)==P(-1) and cofac(G,1,3)==phi**2
K=F(18,5);low={0,1,2,5,6,7}
ideal=[F(3,5) if k%3==0 else F(1,5) for k in range(6)]
assert all(sum(ideal[j] for j in range(6) if v in E[j])==1 for v in range(4))
assert all(D[e]*(F(3,5) if e in low else F(1,5))==K for e in D)
print('uniform Golden ideal Gram and target threshold',str(K))
# All positive rate directions on this carrier have at most two possible deficient vertex labels.
for _ in range(10000):
 rates=[R.randrange(1,31) for j in range(10)];omitted=set()
 for row in rows:
  rr=[rates[e] for e in row];M=max(rr[k]+rr[k+3] for k in range(3))
  ts=[sum(rr[k] for k in J) for J in TR];T=max(ts)
  if T>=2*M:
   assert ts.count(T)==1
   J=TR[ts.index(T)];v=next(iter(set(range(4))-{a for k in J for a in E[k]}))
   omitted.add(v)
 assert len(omitted)<=2
print('all-positive rate omitted link labels',10000)

# Exact strict allocation construction in the equality box.
transfers=0;bounded=0;saturated=0
for mask in range(1<<10):
 for repetition in range(2):
  ke=[K if mask>>e&1 else K*F(R.randrange(1,100),100) for e in range(10)]
  A=[[ke[e]/D[e] for e in row] for row in rows]
  deficits=[[1-sum(A[i][j] for j in range(6) if v in E[j]) for i in range(18)] for v in range(4)]
  assert all(sum(deficits[v])==18-sum(ke[e] for e in I[v])>=0 for v in range(4))
  if any(sum(dd)==0 for dd in deficits):
   saturated+=1
   assert any(all(ke[e]==K for e in I[v]) for v in range(4))
   continue
  bounded+=1
  roots=[next(i for i in range(18) if deficits[v][i]>0) for v in range(4)]
  eps=min(min(min(row) for row in A),min(deficits[v][roots[v]] for v in range(4)))/10000
  for v in range(4):
   parent={roots[v]:None};todo=[roots[v]]
   for i in todo:
    for f in range(4):
     if f==v:continue
     j=face[i,f]
     if j not in parent:parent[j]=(i,f);todo.append(j)
   size={i:1 for i in todo}
   for j in reversed(todo[1:]):size[parent[j][0]]+=size[j]
   for j in todo[1:]:
    i,f=parent[j];delta=eps*size[j]/2
    for k,(u,w) in enumerate(E):
     if f in (u,w):continue
     sign=1 if v in (u,w) else -1
     A[i][k]+=sign*delta;A[j][k]-=sign*delta
    transfers+=1
  assert all(x>0 for a in A for x in a)
  assert all(sum(A[i][j] for j in range(6) if v in E[j])<1 for v in range(4) for i in range(18))
  assert all(sum(A[i][j] for i,row in enumerate(rows) for j,e in enumerate(row) if e==k)==ke[k] for k in range(10))
print('equality-box masks strict/saturated',bounded,saturated,'exact face transfers',transfers)
