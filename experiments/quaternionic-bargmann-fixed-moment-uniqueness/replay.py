from fractions import Fraction as F
from itertools import product
from random import Random

def ss(xs):return sum(x*x for x in xs)
def prod(xs):
 z=F(1)
 for x in xs:z*=x
 return z
def s2(x):return x[0]*x[1]+x[0]*x[2]+x[1]*x[2]
def gm(g):return 1-ss(g)+2*prod(g)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
rng=Random(6847)
lorentz=negative=balanced=0
for _ in range(40000):
 k=[F(rng.randrange(-19,20),20) for _ in range(3)]
 if prod(k)>=0 or gm(k)<=0:continue
 a=[1+x for x in k];w=sum(a)-2
 C=sum(a)**2-2*ss(a)
 assert C==w*w+2*(1-ss(k)) and C>w*w
 q=[F(rng.randrange(1,16),rng.randrange(1,16)) for _ in range(3)]
 assert dot(a,q)**2>=C*s2(q)>w*w*s2(q)
 lorentz+=1
 if w==0:continue
 ell=dot(a,q)/w
 # Balanced rank-one equations cannot hold.
 assert ell*ell>s2(q)
 if w>0:
  A=F(rng.randrange(1,12),12);B=F(rng.randrange(1,12),12)
  # Pick independently scaled positive slopes within the exact support bounds.
  d0=min([1/(A*x) for x in q]+[(2-y)/(B*y*x) for y,x in zip(a,q)])
  q=[x*d0*F(1,2) for x in q]
  assert all(A*x<1 and B*x<(2-y)/y for x,y in zip(q,a))
  ell=dot(a,q)/w
  S1=sum(q);S2=s2(q);S3=prod(q)
  # Polynomial comparison at -A,0,B (root expansion).
  for s in [-A,F(0),B]:
   assert prod([1+x*s for x in q])-(1+ell*s)**2==s*((S1-2*ell)+(S2-ell*ell)*s+S3*s*s)
  if A==B:
   assert ell*ell>S2
   balanced+=1
  if all(x<0 for x in k):
   j=max(range(3),key=lambda j:a[j])
   assert a[j]>F(2,3) and w<min(a)
   assert ell>S1 and B*q[j]<(2-a[j])/a[j]<2
   assert all(A*B*S3<2*q[t] for t in range(3) if t!=j)
   assert A*B*S3<S1 and 2*ell>S1+A*B*S3
   negative+=1

# Exact complex arithmetic, all magnitudes chosen rational.
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def conj(x):return (x[0],-x[1])
def mul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def scale(s,x):return(s*x[0],s*x[1])
def norm(x):return x[0]*x[0]+x[1]*x[1]
def div(x,y):return scale(1/norm(y),mul(x,conj(y)))
def sumz(xs):
 z=(F(0),F(0))
 for x in xs:z=add(z,x)
 return z
def prodz(xs):
 z=(F(1),F(0))
 for x in xs:z=mul(z,x)
 return z
def cross(x,y):return x[0]*y[1]-x[1]*y[0]
def phase(t):return ((1-t*t)/(1+t*t),2*t/(1+t*t))
recon=unique=badcircle=0
for _ in range(9000):
 u=[phase(F(rng.randrange(-10,11),rng.randrange(1,11))) for _ in range(3)]
 if all(cross(u[0],x)==0 for x in u):continue
 radii=[F(rng.randrange(1,7),rng.randrange(2,8)) for _ in range(3)]
 beta=[scale(r,x) for r,x in zip(radii,u)]
 W=[4*x[0] for x in beta];n=[norm(x) for x in beta]
 Ar=[mul(conj(beta[(i+1)%3]),beta[(i+2)%3]) for i in range(3)]
 assert prodz(Ar)==(prod(n),0)
 eta=phase(F(rng.randrange(-7,8),rng.randrange(1,8)))
 lam=F(rng.randrange(1,7),rng.randrange(1,7))
 U=[scale(lam,div(x,eta)) for x in Ar]
 P=prodz(U)
 K=scale(1/(lam**3*prod(n)),conj(P))
 assert K==prodz([eta]*3) and norm(K)==1
 Q=sumz([scale(w,x) for w,x in zip(W,U)])
 assert mul(eta,Q)[1]==0
 if norm(Q):
  assert mul(K,div(Q,conj(Q)))==eta
  unique+=1
 b=[(radii[0],0),scale(1/radii[0],Ar[2]),scale(1/radii[0],conj(Ar[1]))]
 assert [norm(x) for x in b]==n
 assert [mul(conj(b[(i+1)%3]),b[(i+2)%3]) for i in range(3)]==Ar
 j=next(j for j in [1,2] if b[j][1])
 def recover(W):
  x=F(W[0],4)/radii[0]
  y=(x*b[j][0]-F(W[j],4))/b[j][1]
  z=(x,y)
  assert [4*mul(z,v)[0] for v in b]==W
  return z
 xi=recover(W)
 assert norm(xi)==1 and [mul(xi,x) for x in b]==beta
 # Pure determinant/linear-span condition isn't a unit-circle test.
 xi2=recover([2*w for w in W])
 assert norm(xi2)==4
 badcircle+=1
 recon+=1
print("PASS negative-product Lorentz panels",lorentz,"balanced panels",balanced,"all-negative support panels",negative)
print("PASS exact complex reconstruction",recon,"nonzero-Q coherent phase uniqueness",unique,"nonunit linear-fit controls",badcircle)
# Universal uppercase-support curvature: actual-middle/endpoint scalar Gram
# panels (not quartet existence claims and not requiring negative k product).
curvature=zero=bothpositive=0
for _ in range(40000):
 k=[F(rng.randrange(-19,20),20) for _ in range(3)]
 if gm(k)<=0:continue
 a=[1+x for x in k];w=sum(a)-2
 P0=prod(a)
 assert 2*P0-w*w==gm(k)>0
 A=F(rng.randrange(1,13),12);B=F(rng.randrange(1,13),12)
 d=[min(x/A,(2-x)/B)*F(rng.randrange(1,16),20) for x in a]
 low=[x-A*y for x,y in zip(k,d)]
 high=[x+B*y for x,y in zip(k,d)]
 if gm(low)<0 or gm(high)<0:continue
 assert all(-1<x<1 for x in low+high)
 D=sum(d);sstar=min((2-x)/y for x,y in zip(a,d))
 assert sstar>B
 bb=[x+sstar*y for x,y in zip(a,d)]
 assert all(0<x<=2 for x in bb) and 2 in bb
 def P(s):return prod([x+s*y for x,y in zip(a,d)])
 def W(s):return w+D*s
 def rho(s):return W(s)**2/(2*P(s))
 rs=rho(sstar);r0=rho(F(0));rm=rho(-A);rp=rho(B)
 assert rs>=1 and r0<1
 assert max(rm,rp)>r0
 if rm>r0 and rp>r0:bothpositive+=1
 curvature+=1
 if not w:
  assert rm>0 and rp>0;zero+=1;continue
 def FF(s):return P(s)-P0*W(s)**2/(w*w)
 p3=prod(d)
 FFs=FF(sstar);Fm=FF(-A);Fp=FF(B)
 assert FFs<0 and min(Fm,Fp)<0
 H=p3*(sstar+A)*(sstar-B)+(Fm/(-A))*(B-sstar)/(A+B)+(Fp/B)*(sstar+A)/(A+B)
 assert sstar*H==FFs
 cm=sstar*(sstar-B)*P(-A)/(A*(A+B));cp=sstar*(sstar+A)*P(B)/(B*(A+B))
 assert cm>0 and cp>0
 gap= P(sstar)*(1-r0)+r0*p3*sstar*(sstar+A)*(sstar-B)
 assert cm*(rm-r0)+cp*(rp-r0)==P(sstar)*(rs-r0)+r0*p3*sstar*(sstar+A)*(sstar-B)
 assert cm*(rm-r0)+cp*(rp-r0)>=gap>0
 assert max(rm-r0,rp-r0)>=gap/(cm+cp)
print("PASS universal endpoint curvature Gram panels",curvature,"middle real-part zero",zero,"both endpoints larger",bothpositive)

# Actual unit quaternion row cocycle formula, and conjugate two-mass
# controls (arbitrary literal quaternion rows, not asserted MU quartets).
qrows=mirror=lines=0
for _ in range(3000):
 a0,b0=phase(F(rng.randrange(-9,10),rng.randrange(1,10)))
 c0,d0=phase(F(rng.randrange(-9,10),rng.randrange(1,10)))
 if not all([a0,b0,c0,d0]):continue
 la=phase(F(rng.randrange(-9,10),rng.randrange(1,10)))
 a=scale(a0,phase(F(rng.randrange(-9,10),rng.randrange(1,10))))
 b=scale(b0,phase(F(rng.randrange(-9,10),rng.randrange(1,10))))
 c=scale(c0,phase(F(rng.randrange(-9,10),rng.randrange(1,10))))
 d=scale(d0,phase(F(rng.randrange(-9,10),rng.randrange(1,10))))
 def actual(a,b,c,d,l):
  alpha=add(prodz([conj(a),l,c]),prodz([b,conj(l),conj(d)]))
  # A=I,B=Fourier as row reference: B-C first component a, C-D alpha, D-B conj(lc).
  beta=prodz([a,alpha,conj(mul(l,c))])
  M=prodz([conj(mul(a,b)),c,d]);z=mul(l,l)
  assert beta==add((norm(a)*norm(c),F(0)),conj(mul(z,M)))
  assert norm(a)+norm(b)==norm(c)+norm(d)==1 and norm(M)>0
  return beta,norm(alpha)
 actual(a,b,c,d,la);qrows+=1
 # A pair with real component products: opposite l phases yield equal masses.
 a,b,c,d=[(x,F(0)) for x in [a0,b0,c0,d0]]
 v,x=actual(a,b,c,d,la);w,y=actual(a,b,c,d,conj(la))
 assert x==y and w==conj(v)
 if mul(la,la)!=mul(conj(la),conj(la)):
  assert v!=w
  mirror+=1
 # Exactly equally spaced real lines in the complex plane, Q(sqrt(3)) coefficients:
 # squared real projections (c/2 ± sqrt(3)*s/2)^2 have opposite irrational parts.
 c,s=phase(F(rng.randrange(-9,10),rng.randrange(1,10)))
 r0=(c*c,F(0));r1=((c*c+3*s*s)/4,-c*s/2);r2=((c*c+3*s*s)/4,c*s/2)
 assert add(add(r0,r1),r2)==(F(3,2),F(0))
 lines+=1
print("PASS literal quaternion Bargmann rows",qrows,"distinct conjugate-phase mass pairs",mirror,"equally spaced line controls",lines)

# Literal mixed-spinor Bargmann cycle and gauge-invariance controls.
# Quaternion stored as (a,b) for a+bJ; all operations exact complex rationals.
CZ=(F(0),F(0));CO=(F(1),F(0));QONE=(CO,CZ)
def sub(x,y):return add(x,scale(F(-1),y))
def qm(p,q):
 a,b=p;c,d=q
 return (sub(mul(a,c),mul(b,conj(d))),add(mul(a,d),mul(b,conj(c))))
def qc(p):
 a,b=p;return (conj(a),scale(F(-1),b))
def unitq():
 x=[F(rng.randrange(-6,7),rng.randrange(1,7)) for _ in range(3)]
 D=1+sum(t*t for t in x)
 a=(F(2)*x[0]/D,F(2)*x[1]/D)
 b=(F(2)*x[2]/D,(1-sum(t*t for t in x))/D)
 assert norm(a)+norm(b)==1
 return a,b
def entry(h,i,j):
 a,b=h
 return [[a,b],[scale(F(-1),conj(b)),conj(a)]][i][j]
def rowchannel(p,flip):
 sg=[int(i==flip) for i in range(3)] # flip=-1 is all plus
 return prodz([entry(qm(qc(p[i]),p[(i+1)%3]),sg[i],sg[(i+1)%3]) for i in range(3)])
def rowT(p):
 return prod([norm(qm(qc(p[i]),p[(i+1)%3])[1]) for i in range(3)])
def channels(rows):
 V=[[rowchannel(p,f) for p in rows] for f in [-1,0,1,2]]
 A=[[mul(conj(v[(i+1)%3]),v[(i+2)%3]) for i in range(3)] for v in V]
 return V,A
def admissible(rows):
 return all(norm(x)>0 for p in rows for i in range(3)
            for x in qm(qc(p[i]),p[(i+1)%3]))
mixed=adjacent=gauge=ref=0
for _ in range(1500):
 rows0=[[unitq() for _ in range(3)] for _ in range(3)]
 if not admissible(rows0):continue
 V,A=channels(rows0);T=[rowT(p) for p in rows0]
 for m in range(3):
  assert prodz([V[j][m] for j in [1,2,3]])==scale(-T[m],V[0][m]);mixed+=1
  assert prodz([A[j][m] for j in [1,2,3]])==scale(T[(m+1)%3]*T[(m+2)%3],A[0][m]);adjacent+=1
 # Common left row quaternion, arbitrary right complex phase per ray:
 # all four products unchanged. Individual complement phase signs cancel.
 rows1=[]
 for p in rows0:
  left=unitq();rows1.append([qm(qm(left,x),(phase(F(rng.randrange(-8,9),rng.randrange(1,8))),CZ)) for x in p])
 assert channels(rows1)==(V,A);gauge+=1
 # Each of the three references can be put to 1 with the common left row gauge.
 # Then hold one nonreference fixed and change the other by a common left C unit.
 # For that reference, its single-flip adjacent-product ratio equals the plus ratio.
 for root in range(3):
  rows=[[qm(qc(p[root]),x) for x in p] for p in rows0]
  assert all(p[root]==QONE for p in rows) and channels(rows)==(V,A)
  other=(root+1)%3;vary=(root+2)%3
  l=(phase(F(rng.randrange(-8,9),rng.randrange(1,8))),CZ)
  rows2=[[qm(l,x) if i==vary else x for i,x in enumerate(p)] for p in rows]
  if not admissible(rows2):continue
  V2,A2=channels(rows2)
  for r in range(3):
   assert div(A2[root+1][r],A[root+1][r])==div(A2[0][r],A[0][r])
  ref+=1
# Exact finite character compatibility with all three reference identities:
# exponents e0,eB,eC,eD in Z/3, singles sum equals e0 by product identity.
chars=0
for e0,e1,e2,e3 in product(range(3),repeat=4):
 if e1==e0 and e2==e0 and e3==e0 and (e1+e2+e3-e0)%3==0:
  assert e0==0
  chars+=1
assert chars==1
print("PASS mixed quaternion row identities",mixed,"adjacent-product identities",adjacent,"common gauge panels",gauge,"reference changes and single-flip ratio panels",ref,"finite character controls",81)
