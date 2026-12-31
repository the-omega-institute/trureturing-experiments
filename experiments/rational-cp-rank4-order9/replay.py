# Exact rank-four irrational CP counterexample, standard library only
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd
from functools import reduce
from hashlib import sha256

def K(a=0,b=0): return (F(a),F(b))
Z=K(); I=K(1); T=K(0,1)
def add(a,b): return K(a[0]+b[0],a[1]+b[1])
def neg(a): return K(-a[0],-a[1])
def sub(a,b): return add(a,neg(b))
def mul(a,b): return K(a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sig(a): return K(a[0],-a[1])
def sign(a):
    x,y=a
    if x>=0 and y>=0: return int(x>0 or y>0)
    if x<=0 and y<=0: return -int(x<0 or y<0)
    d=x*x-2*y*y
    assert d!=0
    return (1 if d>0 else -1)*(1 if x>0 else -1)
def ks(a): return reduce(add,a,Z)
def q(x):
    return sub(sub(mul(x[1],x[2]),mul(x[0],x[3])),
               mul(K(0,2),add(mul(x[0],x[2]),mul(x[1],x[3]))))
def polar(x,y): return sub(sub(q([add(a,b) for a,b in zip(x,y)]),q(x)),q(y))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def det(M):
    n=len(M)
    if n==1:return M[0][0]
    return sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(n))
def primitive(a):
    d=reduce(gcd,map(abs,a))
    assert d>0
    return tuple(x//d for x in a)

P=[(K(0,F(-12,13)),K(F(-28,13))),(K(0,F(-6,13)),K(F(13,28))),(K(F(5,13)),K(F(-49,71),F(61,71))),(K(F(25,13)),K(F(17,431),F(305,431))),(K(F(27,14)),K(F(31,49),F(41,49))),(K(F(135,14)),K(F(271,103),F(205,103)))]
B=[[add(I,mul(T,v)),sub(v,T),mul(u,sub(I,mul(T,v))),mul(u,add(T,v))] for u,v in P]
W=[K(-33148505870053818814006803274146984665379866155788090,29355410620189866273878172708280493053022769358476860),
K(282817400077645324144833924992740477567447387237842720,46212373936922957253853113308589387221018928755079680),
K(91050778789210568064044088547439915557805600099863935,-64330834249558816076492700117293781813452113663861950),
K(194025484886376304063446062597183351929932547138738125,-123663851564430721984186189100143481522267087066610042),
K(-284350387147132936017658629374993502274785322670045460,221497220684351620021497286112622481286373002086603760),
K(9559685220843691324821652609386559525743230718165292,-6707866321842953356303695431872479190826229224391840)]
W=[mul(K(169),w) for w in W]
assert all(sign(w)>0 for w in W)
G=[[ks(mul(w,mul(b[i],b[j])) for w,b in zip(W,B)) for j in range(4)] for i in range(4)]
assert all(z[1]==0 and z[0].denominator==1 for row in G for z in row)
G=[[int(z[0]) for z in row] for row in G]
assert det(G)>0
assert all(q(b)==Z and polar(b,[sig(x) for x in b])==Z and sign(q([sig(x) for x in b]))>0 for b in B)

R=[[-350868205,-2323714135,-1197703351,-230311185],[-1566295,-2675360,-10521927,1867190],[-45,-115,-143,-13],[81,-378,-70,-56],[336,156,-169,364],[81610758,159911808,-281985522,37921637],[486790047,-402056136,91937230,50283268],[823293234,-7326898767,-3443973680,-1670999134],[5281303224,-7830756036,3901201499,3594000111]]
n=len(B)
assert all(sign(ks(mul(K(r[k]),b[k]) for k in range(4)))>=0 for r in R for b in B)
assert any(det(list(rows))!=0 for rows in combinations(R,4))
bs=[ks(b[i] for b in B) for i in range(4)]
assert all(sign(ks(mul(K(r[k]),bs[k]) for k in range(4)))>0 for r in R)
# Exact extreme rays and rational rank
def norm(a):return primitive(a)
def extremes(RR):
 out=set()
 for rows in combinations(RR,3):
  n=tuple((-1)**i*det([r[:i]+r[i+1:] for r in rows]) for i in range(4))
  if not any(n):continue
  ds=[dot(n,y) for y in RR]
  if min(ds)>=0:out.add(norm(n))
  elif max(ds)<=0:out.add(norm(tuple(-x for x in n)))
 return sorted(out)
def rankQ(rows):
 if not rows:return 0
 A=[list(map(F,row)) for row in rows];rank=0
 for j in range(len(A[0])):
  p=next((i for i in range(rank,len(A)) if A[i][j]),None)
  if p is None:continue
  A[p],A[rank]=A[rank],A[p]; z=A[rank][j]; A[rank]=[x/z for x in A[rank]]
  for i in range(rank+1,len(A)):
   z=A[i][j];A[i]=[a-z*b for a,b in zip(A[i],A[rank])]
  rank+=1
  if rank==len(A):break
 return rank

def inv(x):
 d=x[0]*x[0]-2*x[1]*x[1]
 assert d
 return K(x[0]/d,-x[1]/d)
def div(x,y):return mul(x,inv(y))
def solveK(A,b):
 M=[list(row)+[r] for row,r in zip(A,b)];rank=0;piv=[]
 for j in range(len(A[0])):
  p=next((i for i in range(rank,len(M)) if M[i][j]!=Z),None)
  if p is None:continue
  M[rank],M[p]=M[p],M[rank];v=M[rank][j];M[rank]=[div(x,v) for x in M[rank]]
  for i in range(len(M)):
   if i==rank:continue
   v=M[i][j]
   if v!=Z:M[i]=[sub(x,mul(v,y)) for x,y in zip(M[i],M[rank])]
  piv.append(j);rank+=1
 if any(all(x==Z for x in row[:-1]) and row[-1]!=Z for row in M):return None
 free=set(range(len(A[0])))-set(piv);fixed={}
 for i,j in enumerate(piv):
  if all(M[i][k]==Z for k in free):fixed[j]=M[i][-1]
 return M,piv,fixed

rays=extremes(R);N=len(rays)
assert N==14
Q=[list(map(K,r)) for r in rays]
H=[[polar(x,y) for y in Q] for x in Q]
assert all(sign(q(x))>0 for x in Q)
checked=negatives=0
for k in range(1,5):
 for ix in combinations(range(N),k):
  AA=[[H[i][j] for j in ix]+[K(-1)] for i in ix]+[[I]*k+[Z]]
  he=solveK(AA,[Z]*k+[I])
  if he is None:continue
  MM,piv,fx=he
  assert k in fx
  checked+=1
  if sign(fx[k])<0:
   negatives+=1
   assert any(j in fx and sign(fx[j])<=0 for j in range(k)),(ix,fx)
assert checked==1470
zeros=[]
for i,j in combinations(range(N),2):
 h=H[i][j];dd=sub(mul(H[i][i],H[j][j]),mul(h,h))
 if dd==Z and sign(h)<0:
  ident=[k for k,b in enumerate(B) if rankQ([rays[i],rays[j],[x[0] for x in b],[x[1] for x in b]])==2]
  assert len(ident)==1,(i,j,ident)
  zeros.append((i,j,ident[0]))
assert sorted(z[2] for z in zeros)==list(range(6))
A=[[sum(r[i]*G[i][j]*s[j] for i in range(4) for j in range(4)) for s in R] for r in R]
C=[[ks(mul(K(r[k]),b[k]) for k in range(4)) for b in B] for r in R]
for i in range(len(R)):
 for j in range(len(R)):
  assert ks(mul(w,mul(C[i][k],C[j][k])) for k,w in enumerate(W))==K(A[i][j])
  assert A[i][j]>0
assert rankQ(A)==4
# Six tensor directions independent: compute their K rank by row reduction on augmented zero system.
pairidx=list(combinations(range(4),2))+[(i,i) for i in range(4)]
M=[[mul(b[i],b[j]) for b in B] for i,j in pairidx]
_,piv,_=solveK(M,[Z]*10)
assert len(piv)==6
print('R order',len(R),'rays',len(rays),'rays=',rays)
print('stationary supports:',checked,'negative lambda excluded:',negatives)
print('zero contact pairs and original atom:',zeros)
print('G literal:',G)
print('integer covariance G determinant:',det(G))
print('A all positive integer entries, rank 4, six independent atom tensors: PASS')
print('A SHA256:',sha256(('\n'.join(','.join(map(str,row)) for row in A)+'\n').encode()).hexdigest())
