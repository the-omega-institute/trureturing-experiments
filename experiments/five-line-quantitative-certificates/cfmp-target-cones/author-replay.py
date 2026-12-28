from fractions import Fraction as Q
from itertools import permutations,product
from random import Random
from collections import Counter
from math import prod
rng=Random(12928)
edges=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
frames=[[0,1,2,3,4,5],[1,2,0,4,5,3],[2,1,0,5,4,3],
 [3,1,5,0,4,2],[4,5,0,1,2,3],[5,4,0,2,1,3]]
opp=[3,4,5,0,1,2]
perms=[(p,(-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4)))for p in permutations(range(4))]
def gram(x):
 G=[[int(i==j) for j in range(4)] for i in range(4)]
 for z,(i,j) in zip(x,edges):G[i][j]=G[j][i]=-z
 return G
def delta(x):
 G=gram(x);return -sum(sgn*prod(G[i][p[i]] for i in range(4)) for p,sgn in perms)
def num(x,i):
 r,a,b,o,c,d=[x[j] for j in frames[i]]
 return a*b+c*d+r*(a*c+b*d)-(r*r-1)*o
def grad(x):return [2*num(x,opp[j]) for j in range(6)]
def raw_square(x,i):
 r,a,b,o,c,d=[x[j] for j in frames[i]]
 N=num(x,i);D1=r*r+a*a+d*d+2*r*a*d-1;D2=r*r+b*b+c*c+2*r*b*c-1
 return N*N/(D1*D2),N
def radcheck(x):
 D=delta(x)
 if D<0:return 0
 for s in [Q(0),Q(1,10),Q(1,2),Q(7,10),Q(999,1000),Q(1)]:
  y=[1+s*(v-1) for v in x]
  assert delta(y)>=16*(1-s**3)+s**3*min(16,D)
  assert delta(y)>=16*(1-s)
 return 6
radial=0;boundary=0
for i in range(2000):
 x=[Q(rng.randrange(4,25),4) for _ in range(6)]
 radial+=radcheck(x)
for i in range(500):
 r,a,b=[Q(rng.randrange(5,40),4)for _ in range(3)]
 for o in [(a-b)**2/(r+1)-1,(a+b)**2/(r-1)+1]:
  if o<=1:continue
  x=[r,a,b,o,a,b];assert delta(x)==0
  radial+=radcheck(x)
  rho=-sum(g*(v-1)for g,v in zip(grad(x),x))
  assert rho>=48
  boundary+=1

# Exact Q(sqrt 3), no floating point; enough for the full-turn root.
class R:
 def __init__(self,a=0,b=0):
  if isinstance(a,R):self.a,self.b=a.a,a.b
  else:self.a,self.b=Q(a),Q(b)
 def __add__(self,v):
  v=R(v);return R(self.a+v.a,self.b+v.b)
 __radd__=__add__
 def __neg__(self):return R(-self.a,-self.b)
 def __sub__(self,v):return self+-R(v)
 def __rsub__(self,v):return R(v)+-self
 def __mul__(self,v):
  v=R(v);return R(self.a*v.a+3*self.b*v.b,self.a*v.b+self.b*v.a)
 __rmul__=__mul__
 def __truediv__(self,v):
  v=R(v);d=v.a*v.a-3*v.b*v.b
  assert d;return self*R(v.a/d,-v.b/d)
 def __eq__(self,v):
  v=R(v);return (self.a,self.b)==(v.a,v.b)
 def __pow__(self,n):
  z=R(1)
  for _ in range(n):z=z*self
  return z
 def positive(self):
  if self.b==0:return self.a>0
  if self.a>=0 and self.b>0:return True
  if self.a<=0 and self.b<0:return False
  if self.a>0:return self.a*self.a>3*self.b*self.b
  return 3*self.b*self.b>self.a*self.a
L=R(Q(7,4));H=R(0,Q(3,4))
for k in range(3):
 x=[L if i in (k,k+3) else H for i in range(6)]
 assert delta(x)==Q(11979,256)
 for i in range(6):
  q,n=raw_square(x,i)
  assert n.positive() and q==(Q(1,4)if i in (k,k+3)else Q(3,4))

def carrier(ps):
 m=len(ps[0]);ow=[[-1]*6 for _ in range(2*m)];deg=[]
 for k,(a,b) in enumerate(edges):
  f,g=[i for i in range(4)if i not in(a,b)]
  inv={v:u for u,v in enumerate(ps[g])};unseen=set(range(m))
  while unseen:
   i=min(unseen);C=[]
   while i in unseen:unseen.remove(i);C.append(i);i=inv[ps[f][i]]
   e=len(deg);deg.append(2*len(C))
   for u in C:ow[u][k]=ow[m+ps[f][u]][k]=e
 return ow,deg
p12=[[0,1,2,3,4,5],[2,5,4,1,0,3],[4,3,5,2,1,0],[1,4,0,5,3,2]]
ow12,d12=carrier(p12);assert d12==[6,6,12,12,6,6,12,12]
x12=list(map(Q,[2,Q(9,4),5,2,2,Q(9,4),5,2]))
B=[];O=[]
for c in ow12:
 x=[x12[e]for e in c];D=delta(x)
 assert D>=0
 if D==0:
  assert -sum(g*(v-1)for g,v in zip(grad(x),x))==576
  B.append(c)
 else:O.append(c)
 assert radcheck(x)==6
assert len(B)==3 and len(set(map(tuple,B)))==1 and set().union(*map(set,O))==set(range(8))
# c=1/(2*72^2), sqrt rho=24, 3 identical boundary cells.
assert Q(3*24,2*72**2)==Q(1,144)

p18=[[0,1,2,3,4,5,6,7,8],[1,2,0,4,5,3,7,8,6],[3,4,7,6,2,0,8,5,1],[4,5,6,0,8,7,1,3,2]]
ow18,d18=carrier(p18);assert d18==[6,6,6,18,18,6,6,6,18,18]
x18=list(map(Q,[2,2,3,5,2,2,2,Q(9,4),5,2]))
B=[];O=[]
for c in ow18:
 x=[x18[e]for e in c];D=delta(x)
 assert D>=0
 if D==0:B.append(c)
 else:O.append(c)
assert len(B)==len(O)==9 and set().union(*map(set,O))==set(range(10))
assert Counter((c[0],c[3])for c in B)=={(0,5):2,(0,6):3,(1,5):2,(1,6):2}
normals=[]
for a,b in [(0,5),(0,6),(1,5),(1,6)]:
 c=[a,3,4,b,8,9];g=grad([x18[e]for e in c]);u=[Q(0)]*10
 for e,v in zip(c,g):u[e]+=v/144
 normals.append(u)
u1,u2,u3,u4=normals
assert [x+y for x,y in zip(u1,u4)]==[x+y for x,y in zip(u2,u3)]
# Basis u1, u3-u1, u2-u1 explicitly independent by common owner3,
# varying owner1 and owner6 coordinates.
assert [u1[3],u1[1],u1[6]]==[-1,0,0]
assert [u3[i]-u1[i]for i in [3,1,6]]==[0,1,0]
assert [u2[i]-u1[i]for i in [3,1,6]]==[0,0,1]

def poly(S,X,Y,t):return 9*((S-X-Y+t)**2+t*t-(X-t)**2)-4*(Y-t)**2
def member(S,X,Y):
 if not(0<=X<=S and 0<=Y<=S):return False
 L=max(0,X+Y-S);U=min(X,Y)
 return poly(S,X,Y,L)<=0<=poly(S,X,Y,U)
semialgebraic=0
for s in product(range(8),repeat=4):
 if s[0]**2+s[3]**2!=s[1]**2+s[2]**2:continue
 b=[m*x for m,x in zip([2,3,2,2],s)]
 S=sum(b);X=b[2]+b[3];Y=b[1]+b[3];t=b[3]
 assert poly(S,X,Y,t)==0 and member(S,X,Y)
 semialgebraic+=1
for X,Y in product([0,1],repeat=2):assert not member(1,X,Y)
assert member(9,4,5) and poly(9,4,5,0)<0<poly(9,4,5,4)
gapchecks=0
for i in range(1000):
 S=Q(rng.randrange(1,30),3);X=S*Q(rng.randrange(0,11),10);Y=S*Q(rng.randrange(0,11),10)
 L=max(0,X+Y-S);U=min(X,Y);t=L+(U-L)*Q(1,3);u=L+(U-L)*Q(2,3)
 assert poly(S,X,Y,u)-poly(S,X,Y,t)>=(8*S*(u-t))
 gapchecks+=1

# Explicit ball constants and conservative derivative/error inequalities.
B=Q(51);G=30*B**4;K=2400*B**4;R0=1/(1000*B**14)
assert G*R0<1 and K*R0/2<25 and 10*B**3*R0<1
assert 6*B**4*R0<1/(2*B**6) and B**3*G*R0<1/(4*B**6)
theta=1/G;m=1/(630000*B**36);c=m*theta**2/8
assert c==1/(4536000000*B**44) and c*R0/2==1/(9072000000000*B**58)
assert c<1/(2*B**6)
B=Q(6);assert (1/(630000*B**36))/(400*B**4)==1/(252000000*B**40)
assert 1/Q(12000)/1600/4==1/Q(76800000)
print('PASS',radial,'radial inequalities;',boundary,'exact radial boundary normals;',semialgebraic,'quadratic compatibility witnesses;',gapchecks,'monotone gaps; actual 12/18 owner and target cone controls, exact full-turn Gram/cosines, explicit radii')
