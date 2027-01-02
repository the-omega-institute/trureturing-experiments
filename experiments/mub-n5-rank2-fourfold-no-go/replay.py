"""Exact Fraction quaternion controls for common real modes and physical anchor signs.
Only n=2 is a 4UM here; n=4 is Designolle–Farkas's actual (4,3)-UM.
Other controls test the algebraic chart without claiming flatness or 4-UM existence."""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import isqrt
rng=Random(130126)
def vec(*v):return tuple(map(F,v))
O=vec(0,0,0,0); I=vec(1,0,0,0); J=vec(0,1,0,0); K=vec(0,0,1,0); L=vec(0,0,0,1)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sc(a,k):return tuple(k*x for x in a)
def co(a):return (a[0],-a[1],-a[2],-a[3])
def dot(a,b):return sum(x*y for x,y in zip(a[1:],b[1:]))
def cr(a,b):
 _,x,y,z=a;_,u,v,w=b
 return (F(0),y*w-z*v,z*u-x*w,x*v-y*u)
def mul(a,b):
 a0,b0=a[0],b[0];c=cr(a,b)
 return (a0*b0-dot(a,b),)+tuple(a0*b[k]+b0*a[k]+c[k] for k in range(1,4))
def qs(xs):
 s=O
 for x in xs:s=add(s,x)
 return s
def matmul(A,B):return [[qs(mul(x,y) for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def star(A):return [[co(x) for x in row] for row in zip(*A)]
def rmat(A):return [[sc(I,x) for x in row]for row in A]
def tr(A):return list(map(list,zip(*A)))
def rprod(A,B):return [[sum(x*y for x,y in zip(row,col))for col in zip(*B)]for row in A]
def eye(n):return [[F(i==j)for j in range(n)]for i in range(n)]
def modal(U,a,V):return [[qs(sc(q,u*v) for u,q,v in zip(ur,a,vr)) for vr in V] for ur in U]
def uncenter(X):n=len(X);return [[add(sc(I,F(1,n)),x)for x in row]for row in X]
def centered(T):n=len(T);return [[add(sc(I,F(-1,n)),x)for x in row]for row in T]
def norm(q):return sum(x*x for x in q)
def make_hadamard(n):return [[F((-1)**((i&j).bit_count()),isqrt(n))for j in range(n)]for i in range(n)]
def contrast_square(n):
 # Map e_0 to uniform using a rational Householder when n square.
 e=[F(1,isqrt(n))]*n; v=[F(i==0)-e[i]for i in range(n)]; d=sum(x*x for x in v)
 H=[[F(i==j)-2*v[i]*v[j]/d for j in range(n)]for i in range(n)]
 assert rprod(H,tr(H))==eye(n)
 return [r[1:]for r in H]
def randorth(m):
 M=eye(m)
 for _ in range(4):
  v=[F(rng.randrange(-3,4))for _ in range(m)]; d=sum(x*x for x in v)
  if d:M=rprod(M,[[F(i==j)-2*v[i]*v[j]/d for j in range(m)]for i in range(m)])
 return M
def randtriad():
 # Quaternion conjugation by rational unit q (stereographic sphere).
 v=[F(rng.randrange(-2,3),3)for _ in range(3)];d=1+sum(x*x for x in v);q=((2-d)/d,)+tuple(2*x/d for x in v)
 assert norm(q)==1
 a=mul(mul(q,J),co(q));c=mul(mul(q,K),co(q));b=mul(a,c)
 assert b==mul(mul(q,L),co(q))
 return a,c,b
def tensor(U,p,q,r):return sum(x[p]*x[q]*x[r]for x in U)
def verify(U,V,W,a,c):
 n=len(U);m=n-1;b=[mul(q,r)for q,r in zip(a,c)]
 assert all(x[0]==0 and norm(x)==1 for x in a+c+b)
 X=modal(U,a,V);Z=modal(V,c,W);Y=modal(U,b,W)
 assert matmul(X,Z)==Y
 P=[[sc(I,F(i==j)-F(1,n))for j in range(n)]for i in range(n)]
 for Q in (X,Z,Y):
  assert matmul(Q,star(Q))==P and matmul(star(Q),Q)==P
  assert all(q[0]==0 for row in Q for q in row)
  assert all(qs(row)==O for row in Q+tr(Q))
 TB,TC,TD=map(uncenter,(X,Z,Y))
 assert matmul(TB,TC)==TD
 assert all(matmul(T,star(T))==rmat(eye(n))for T in (TB,TC,TD))
 t=F(1,n); fourth={}; third={}; chirality={}
 for j,k,l in product(range(n),repeat=3):
  x,z,y=X[j][k],Z[k][l],Y[j][l]
  g=dot(x,y)+dot(z,y)-dot(x,z);h=dot(cr(x,z),y)
  fourth[j,k,l]=g;third[j,k,l]=mul(mul(TB[j][k],TC[k][l]),co(TD[j][l]))[0];chirality[j,k,l]=h
  assert third[j,k,l]==t**3+t*g+h
  cyc=mul(TB[j][k],TC[k][l])[0]+mul(TD[j][l],co(TC[k][l]))[0]+mul(co(TB[j][k]),TD[j][l])[0]
  assert cyc==3*t*t+g
 for p,q,r in product(range(m),repeat=3):
  g=sum(U[j][p]*V[k][q]*W[l][r]*fourth[j,k,l]for j,k,l in fourth)
  rhs=dot(a[q],b[r])*tensor(U,p,q,r)+dot(b[p],c[q])*tensor(W,p,q,r)-dot(a[p],c[r])*tensor(V,p,q,r)
  assert g==rhs
 for D in (U,V,W):
  arrays=[[[tensor(D,p,i,h)for h in range(m)]for i in range(m)]for p in range(m)]
  for p,q in product(range(m),repeat=2):
   A,B=arrays[p],arrays[q];AB,BA=rprod(A,B),rprod(B,A)
   assert all(AB[i][h]-BA[i][h]==F((i==q and h==p)-(i==p and h==q),n)for i,h in product(range(m),repeat=2))
   assert sum(A[i][h]*B[i][h]for i,h in product(range(m),repeat=2))==F(n-2,n)*(p==q)
   assert sum(A[i][i]for i in range(m))==0
 return X,Z,Y,fourth,third,chirality
# n2 actual 4UM: one contrast real mode and axes i,j,k. Use unnormalized
# contrast values ±1/√2; exact cancellation gives X,Z,Y entries ±1/2.
# Direct physical check, no irrational real basis stored.
for j,k,l in product(range(2),repeat=3):
 x=sc(J,F((-1)**(j+k),2));z=sc(K,F((-1)**(k+l),2));y=sc(L,F((-1)**(j+l),2));t=F(1,2)
 assert norm(x)==norm(z)==norm(y)==F(1,4)
 assert dot(x,y)+dot(z,y)-dot(x,z)==0
 assert dot(cr(x,z),y)==F(1,8)
 assert mul(mul(add(sc(I,t),x),add(sc(I,t),z)),co(add(sc(I,t),y)))[0]==F(1,4)
# n4 physical (4,3) construction, E=(1,i,j,k), F=(1,j,k,i).
H=make_hadamard(4);U=[row[1:]for row in H]
a=[J,K,L];b=[K,L,J];c=[mul(co(x),y)for x,y in zip(a,b)]
X,Z,Y,g,h,d=verify(U,U,U,a,c)
assert all(norm(q)==F(3,16)for A in (X,Z,Y)for row in A for q in row)
assert all(x==F(1,16)for x in h.values())
assert any(x!=0 for x in g.values()) # literal fourth failure despite all triples
# Additional exact modal controls, with full independent triad rotations and contrast changes.
count=0
for n in (4,9):
 base=contrast_square(n);m=n-1
 for _ in range(3 if n==4 else 1):
  U,V,W=[rprod(base,randorth(m))for z in range(3)]
  tri=[randtriad()for i in range(m)];a,c,b=map(list,zip(*tri))
  X,Z,Y,g,h,d=verify(U,V,W,a,c);count+=len(g)
print('PASS: 8 physical n2 selected charts; 64 actual n4 (4,3) charts with explicit fourth failure;',count,'arbitrary exact modal controls with literal quaternion product, tensor projection and compressed multiplication commutators.')
# Repeated-mode determinant identity in quaternion coordinates (symbolic).
import sympy as S
W,X,Y,Z=S.symbols('w x y z',real=True)
R=S.Matrix([[W*W+X*X-Y*Y-Z*Z,2*(X*Y-W*Z),2*(X*Z+W*Y)],
 [2*(X*Y+W*Z),W*W-X*X+Y*Y-Z*Z,2*(Y*Z-W*X)],
 [2*(X*Z-W*Y),2*(Y*Z+W*X),W*W-X*X-Y*Y+Z*Z]])
M=S.Matrix([[R[0,1],-R[0,2],0],[R[1,0],0,R[1,2]],[0,-R[2,0],R[2,1]]])
P=16*(W**2*X**2*Y**2+W**2*X**2*Z**2+W**2*Y**2*Z**2+X**2*Y**2*Z**2)
assert S.expand(M.det()-P)==0
# All exact rational stereographic controls incl support-degenerate axes.
rotations=0
for v in product(range(-2,3),repeat=3):
 d=1+sum(t*t for t in v);q=[F(2-d,d)]+[F(2*t,d)for t in v]
 z=R.subs(dict(zip((W,X,Y,Z),q)));det=M.det().subs(dict(zip((W,X,Y,Z),q)))
 assert z.T*z==S.eye(3)
 assert (det==0)==(sum(t!=0 for t in q)<=2)
 assert (det==0)==any(abs(z[i,i])==1 for i in range(3))
 if sum(abs(z[i,i])==1 for i in range(3))==1:
  h=[i for i in range(3)if abs(z[i,i])==1][0]
  # Every null vector vanishes in forbidden coordinate: a->W,b->V,c->U.
  assert all(v[2-h]==0 for v in M.subs(dict(zip((W,X,Y,Z),q))).nullspace())
 rotations+=1
# Two-color path minor with central left-handed triad.
A,B,C,D=S.symbols('A B C D',real=True)
a=[S.Matrix(v)for v in [(1,0,0),(1,0,0),(C,0,-D)]]
b=[S.Matrix(v)for v in [(0,A,B),(0,1,0),(0,1,0)]]
c=[S.Matrix(v)for v in [(0,B,-A),(0,0,-1),(-D,0,-C)]]
Pth=S.Matrix([[a[q].dot(b[r]),-a[p].dot(c[r]),b[p].dot(c[q])]for p,q,r in ((0,1,2),(1,0,2),(1,2,0))])
assert S.expand(Pth.det()+2*B**2*D**2)==0
# Literal all axis color relabelings: swapping B,C maps x,y,z to -x,z,y;
# swapping C,D maps x,y,z to y,x,-z. Check symbolic local dot expression.
x=S.Matrix(S.symbols('x0:3'));y=S.Matrix(S.symbols('y0:3'));z=S.Matrix(S.symbols('z0:3'))
g=lambda x,y,z:x.dot(y)+z.dot(y)-x.dot(z)
assert S.expand(g(x,y,z)-g(-x,z,y))==0 and S.expand(g(x,y,z)-g(y,x,-z))==0
# Exhaustive colored graph controls. A positive edge color is one of a,b,c.
# Geometric restrictions below are individually proved in the text.
from itertools import combinations, permutations
from collections import Counter
survivors=Counter();graphs=0
for n in (2,3,4):
 pairs=list(combinations(range(n),2))
 for colors in product(range(4),repeat=len(pairs)):
  graphs+=1;d=dict(zip(pairs,colors));edge=lambda i,j:d[tuple(sorted((i,j)))]
  # Triad axis equality transitivity; triangles monochromatic.
  if any((x==y!=0 and z!=x)or(y==z!=0 and x!=y)or(z==x!=0 and y!=z)or(x*y*z!=0 and len({x,y,z})>1) for i,j,k in combinations(range(n),3) for x,y,z in [(edge(i,j),edge(j,k),edge(k,i))]):continue
  if n==4:
   # A fourth group can have at most one edge to a monochromatic triangle
   # unless it shares the same axis with all of them.
   bad=False
   for i,j,k in combinations(range(n),3):
    x=edge(i,j)
    if x and x==edge(j,k)==edge(k,i):
     l=next(l for l in range(n)if l not in (i,j,k));v=[edge(l,a)for a in (i,j,k)]
     if sum(bool(t)for t in v)>1 and v!=[x,x,x]:bad=True;break
   if bad:continue
   # Alternating two-color cycle is geometrically forbidden.
   if any((a:=edge(p,q)) and (b:=edge(q,r)) and a!=b and edge(r,s)==a and edge(s,p)==b for p,q,r,s in permutations(range(4))):continue
  # Prime-partition obstruction: each forbidden color leaves <=1 isolated group.
  if any(sum(not any(edge(i,j) not in (0,f)for j in range(n)if i!=j)for i in range(n))>1 for f in (1,2,3)):continue
  degrees=sorted(sum(bool(edge(i,j))for j in range(n)if i!=j)for i in range(n))
  if n==2:assert False,'both groups isolated for some tensor'
  if n==3:assert degrees==[1,1,2];survivors['3-path']+=1
  if n==4:
   if degrees in ([1,1,2,2],[1,1,1,3]):
    leaf=next(i for i in range(4)if sum(bool(edge(i,j))for j in range(4)if i!=j)==1)
    j=next(j for j in range(4)if j!=leaf and edge(leaf,j));k=next(k for k in range(4)if k not in (leaf,j)and edge(j,k))
    assert edge(leaf,j)!=edge(j,k) and edge(leaf,k)==0
    # Zero diagonal and one off-diagonal yields zero determinant.
    aa,bb=S.symbols('aa bb');assert S.Matrix([[0,0,aa],[0,0,bb],[aa,bb,0]]).det()==0
    survivors['4-tree']+=1
   else:
    assert degrees==[2]*4
    used=[t for t in colors if t];assert sorted(Counter(used).values())==[1,1,2]
    forbidden=next(c for c in (1,2,3)if used.count(c)==2)
    allowed=[e for e in pairs if edge(*e) not in (0,forbidden)]
    assert len(allowed)==2 and not(set(allowed[0])&set(allowed[1]))
    assert all(any(edge(i,j)and edge(j,k)and edge(i,j)!=edge(j,k)for i,j,k in permutations(t)) for t in combinations(range(4),3))
    survivors['4-cycle']+=1
# Prime partition arithmetic: all nontrivial unital subalgebra partitions.
def parts(n):
 if not n:yield [];return
 for p in parts(n-1):
  yield p+[{n-1}]
  for i in range(len(p)):yield p[:i]+[p[i]|{n-1}]+p[i+1:]
ps=[p for p in parts(5) if len(p)>=2]
assert len(ps)==51
pairs_checked=0
for p,q in product(ps,repeat=2):
 assert all(5*len(a&b)!=len(a)*len(b)for a,b in product(p,q))
 pairs_checked+=1
print('PASS exact n5 graph certificate:',rotations,'relative rotations;',graphs,'colored graph controls;',dict(survivors),';',pairs_checked,'nontrivial partition pairs; exact repeated determinant / path minor / relabeling.')
