from fractions import Fraction as F
from itertools import permutations
from collections import Counter
from random import Random
rng=Random(2920)
edge=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
slot={e:i for i,e in enumerate(edge)}
terms=[]
for p in permutations(range(4)):
 sign=(-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4))
 used=[slot[tuple(sorted((i,p[i])))]for i in range(4)if p[i]!=i]
 terms.append((-sign*(-1)**len(used),used))
def det(x):
 z=0
 for c,u in terms:
  v=c
  for i in u:v*=x[i]
  z+=v
 return z
def grad(x):
 a=[0]*6
 for c,u in terms:
  for i,j in enumerate(u):
   z=c
   for k,l in enumerate(u):
    if i!=k:z*=x[l]
   a[j]+=z
 return a
counts=Counter()
for _ in range(1200):
 x=[F(rng.randrange(1,130),rng.randrange(1,6)) for _ in range(6)]
 x=[1+abs(v)for v in x]
 D=det(x)
 for s in [F(0),F(1,7),F(2,3),F(9,10),F(1)]:
  y=[1+s*(a-1)for a in x]
  assert det(y)>=16*(1-s**3)+s**3*min(16,D)
  counts['radial']+=1
for _ in range(250):
 r=F(rng.randrange(3,18),2);a=F(rng.randrange(3,22),2);b=F(rng.randrange(3,22),2)
 for o in [(a-b)**2/(r+1)-1, (a+b)**2/(r-1)+1]:
  if o<=1:continue
  x=[r,a,b,o,a,b];D=det(x);assert D==0
  assert -sum(v*(u-1)for v,u in zip(grad(x),x))>=48
  counts['boundary_normals']+=1
# Literal identity-face owner reconstruction, independent from author's incidence arrays.
def owners(P):
 N=len(P[0]);inv=[[p.index(i)for i in range(N)]for p in P]
 def nb(i,f):return N+P[f][i]if i<N else inv[f][i-N]
 def components(faces):
  out=[];seen=set()
  for i in range(2*N):
   if i in seen:continue
   z=[i];seen.add(i)
   for u in z:
    for f in faces:
     v=nb(u,f)
     if v not in seen:seen.add(v);z.append(v)
   out.append(z)
  return out
 assert len(components(range(4)))==1
 ow={};deg=[];k=0
 for j,e in enumerate(edge):
  for comp in components([f for f in range(4)if f not in e]):
   for t in comp:ow[t,j]=k
   deg.append(len(comp));k+=1
 return [[ow[t,j]for j in range(6)]for t in range(2*N)],deg
P12=[[0,1,2,3,4,5],[2,5,4,1,0,3],[4,3,5,2,1,0],[1,4,0,5,3,2]]
P18=[[0,1,2,3,4,5,6,7,8],[1,2,0,4,5,3,7,8,6],[3,4,7,6,2,0,8,5,1],[4,5,6,0,8,7,1,3,2]]
rows,deg=owners(P12);assert deg==[6,6,12,12,6,6,12,12]
x=[F(2),F(9,4),F(5),F(2),F(2),F(9,4),F(5),F(2)]
O=set();flat=[]
for row in rows:
 local=[x[j]for j in row];D=det(local);assert D in [0,F(573,16),F(18975,256)]
 if D>0:O.update(row)
 else:flat.append(row);assert grad(local)==[144,-144,144,144,-144,144];assert -sum(g*(u-1)for g,u in zip(grad(local),local))==576
assert len(flat)==3 and len(O)==8
assert F(3*24,2*72*72)==F(1,144)
rows,deg=owners(P18);assert deg==[6,6,6,18,18,6,6,6,18,18]
x=list(map(F,[2,2,3,5,2,2,2,F(9,4),5,2]))
O=set();types=Counter();N={}
for row in rows:
 local=[x[j]for j in row];D=det(local)
 if D>0:O.update(row)
 else:
  assert D==0
  key=(row[0],row[3]);types[key]+=1
  g=[0]*10
  for j,z in zip(row,grad(local)):g[j]+=z
  N[key]=g
assert len(O)==10 and types==Counter({(0,5):2,(0,6):3,(1,5):2,(1,6):2})
u=[N[k]for k in [(0,5),(0,6),(1,5),(1,6)]]
assert all(u[0][i]+u[3][i]==u[1][i]+u[2][i]for i in range(10))
assert u[0][3]==-144 and u[2][1]-u[0][1]==144 and u[1][6]-u[0][6]==144
# Nonpolyhedral normal cone arithmetic: direct coefficient allocation differs from root parameter formula.
def f(S,X,Y,t):return 9*((S-X-Y+t)**2+t*t-(X-t)**2)-4*(Y-t)**2
for _ in range(1000):
 S=F(rng.randrange(1,300),7);X=S*F(rng.randrange(0,31),30);Y=S*F(rng.randrange(0,31),30)
 L=max(0,X+Y-S);U=min(X,Y)
 a=L+(U-L)*F(rng.randrange(0,21),20);b=a+(U-a)*F(rng.randrange(0,21),20)
 assert f(S,X,Y,b)-f(S,X,Y,a)==(b-a)*(18*S-10*Y+5*(a+b))
 assert f(S,X,Y,b)-f(S,X,Y,a)>=8*S*(b-a)
 counts['cone_monotonic']+=1
for X,Y in [(0,0),(0,1),(1,0),(1,1)]:
 L=max(0,X+Y-1);U=min(X,Y);assert L==U and f(1,X,Y,L)
assert f(9,4,5,0)<0<f(9,4,5,4) and f(9,4,5,2)==0
for Y in [F(j,1000)for j in range(210,291)]:
 X=(9-18*Y+5*Y*Y)/(18*(1-Y))
 assert 0<X<1 and 0<Y<1 and X+Y<1 and f(1,X,Y,0)==0<f(1,X,Y,min(X,Y))
 counts['curved_boundary']+=1
# Exact finite radii bounds.
B=51;R=F(1,1000*B**14);G=30*B**4;K=2400*B**4;m=F(1,630000*B**36);theta=F(1,G)
c=m*theta**2/8
assert c==F(1,4536000000*B**44)
assert c*R/2==F(1,9072000000000*B**58)
assert G*R<1 and K*R/2<25 and 10*B**3*R<1
assert 6*B**4*R<F(1,2*B**6) and B**3*G*R<F(1,4*B**6)
assert (F(1,630000*6**36)*F(1,100*6**4)/4)==F(1,252000000*6**40)
assert F(1,12000)*F(1,1600)/4==F(1,76800000)
# Q(sqrt(3)) exact arithmetic, no floating point.
class R3:
 def __init__(self,a=0,b=0):self.a=F(a);self.b=F(b)
 @staticmethod
 def cast(x):return x if isinstance(x,R3)else R3(x)
 def __add__(x,y):
  y=R3.cast(y);return R3(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return R3(-x.a,-x.b)
 def __sub__(x,y):return x+-R3.cast(y)
 def __rsub__(x,y):return R3.cast(y)+-x
 def __mul__(x,y):
  y=R3.cast(y);return R3(x.a*y.a+3*x.b*y.b,x.a*y.b+x.b*y.a)
 __rmul__=__mul__
 def __pow__(x,n):
  y=R3(1)
  for _ in range(n):y=y*x
  return y
 def __eq__(x,y):
  y=R3.cast(y);return x.a==y.a and x.b==y.b
 def pos(x):
  if x.a>=0 and x.b>=0:return x.a>0 or x.b>0
  if x.a<=0 and x.b<=0:return False
  if x.a>0:return x.a*x.a>3*x.b*x.b
  return 3*x.b*x.b>x.a*x.a
L=R3(F(7,4));H=R3(0,F(3,4));x=[L,H,H,L,H,H]
assert det(x)==F(11979,256)
for j,(u,v) in enumerate(edge):
 a,b=[k for k in range(4)if k!=u and k!=v]
 X=lambda i,k:x[slot[tuple(sorted((i,k)))]]
 r=X(u,v);z=X(u,a);w=X(u,b);o=X(a,b);c=X(v,b);d=X(v,a)
 N=z*w+c*d+r*z*c+r*w*d-(r*r-1)*o
 R=r*r+z*z+d*d+2*r*z*d-1;S=r*r+w*w+c*c+2*r*w*c-1
 assert N.pos() and R.pos()and S.pos()
 assert N*N*4==R*S*(1 if j in [0,3]else 3)
 counts['full_turn_cosines']+=1
print(counts)
