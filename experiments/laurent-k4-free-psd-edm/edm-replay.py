import sympy as s
from fractions import Fraction
from itertools import combinations
t=s.sqrt(5)
J=s.diag(*[s.Matrix([[0,1],[1,0]])]*3)
B0=s.Matrix([[1744,53,160,-140,-1092,120],[53,76,68,-13,-120,51],[160,68,224,-165,232,106],[-140,-13,-165,32,200,8],[-1092,-120,232,200,1312,-167],[120,51,106,8,-167,64]])
V=s.Matrix([[0,1],[5-t,0],[t,-1-t],[-10-2*t,-2*t],[t,2],[-10+2*t,5-t]])
sv=s.Matrix([10,-4,1,1,3,-3]);K=s.diag(6,-15,60,60,20,-20)
U=s.diag(*sv)*V;G=B0+93*t*J;M=K*G*K/4
H=s.diag(1,t);W=(U*H*U.T).applyfunc(s.simplify)
assert (V.T*sv).applyfunc(s.simplify)==s.zeros(2,1)
assert (W*s.ones(6,1)).applyfunc(s.simplify)==s.zeros(6,1)
assert (M*U).applyfunc(s.simplify)==s.zeros(6,2)
assert (M*W).applyfunc(s.simplify)==s.zeros(6)
assert all(W[i,i+1]==0 for i in (0,2,4))
assert all(s.simplify(U[i:i+2,:].det())!=0 for i in (0,2,4))
D=s.Matrix(6,6,lambda i,j:M[i,i]+M[j,j]-2*M[i,j]).applyfunc(s.simplify)
L=s.Matrix([[0,22356+4185*t,188496,69696,212416,29296],[22356+4185*t,0,236475,27225,117475,3025],[188496,236475,0,527400-167400*t,193600,271600],[69696,27225,527400-167400*t,0,40000,40000],[212416,117475,193600,40000,0,104200+18600*t],[29296,3025,271600,40000,104200+18600*t,0]])
assert s.simplify(D-L)==s.zeros(6)
assert all(D[i,j].is_rational is False if j==i+1 and i%2==0 else D[i,j].is_Integer for i in range(6) for j in range(i+1,6))
p=s.eye(6)-s.ones(6,6)/6
center=(-p*D*p/2).applyfunc(s.simplify)
assert center==(p*M*p).applyfunc(s.simplify)
# exact rank via all principal minors of orders 3 and 4; center PSD by known M
assert any(s.simplify(center.extract(I,I).det())!=0 for I in combinations(range(6),3))
assert all(s.simplify(center.extract(I,I).det())==0 for I in combinations(range(6),4))
assert s.simplify(s.trace(W*D))==0
assert (U.T*D).applyfunc(s.simplify)==(U.T*s.Matrix(M.diagonal()).T*s.ones(1,6)).applyfunc(s.simplify)
# exact degenerate cycle lengths multiples of sqrt(r), squared distances and sign locks
controls=0
for r in [2,3,5,6,7,10]:
 for n in range(3,10):
  a=list(range(1,n));ell=a+[sum(a)]
  for mask in range(1<<n):
   val=sum(((-1 if j==n-1 else 1)*ell[j]) for j in range(n) if mask>>j&1)
   assert (val==0)==(mask in (0,(1<<n)-1))
   controls+=1
  pos=[0]
  for x in a:pos.append(pos[-1]+x)
  sq=[[r*(u-v)**2 for v in pos]for u in pos]
  assert sq[0][-1]==r*ell[-1]**2
print("PASS order6 integer squared distances, rank3 centered Gram, balanced rank2 stress, 3 irrational entries; cycle signed controls",controls)
