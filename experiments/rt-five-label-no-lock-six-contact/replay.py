"""Exact rational interval certificate for actual five-label nonuniform no-lock RT.
All interval endpoints are outward-rounded dyadics; no floating-point arithmetic."""
from fractions import Fraction as F
D=2**140
def lo(x):return F(x.numerator*D//x.denominator,D)
def hi(x):return -lo(-x)
class I:
 def __init__(self,a,b=None):
  if isinstance(a,I):self.a,self.b=a.a,a.b;return
  a=F(a);b=a if b is None else F(b);assert a<=b;self.a,self.b=lo(a),hi(b)
 def __add__(self,y):
  y=I(y);return I(self.a+y.a,self.b+y.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,y):return self+-I(y)
 def __rsub__(self,y):return I(y)+-self
 def __mul__(self,y):
  y=I(y);v=[self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b];return I(min(v),max(v))
 __rmul__=__mul__
 def inv(self):
  assert self.a*self.b>0,(self.a,self.b)
  return I(1/self.b,1/self.a)
 def __truediv__(self,y):return self*I(y).inv()
 def __rtruediv__(self,y):return I(y)*self.inv()
 def __pow__(self,n):
  assert n>=0; r=I(1)
  for _ in range(n):r=r*self
  return r
 def pos(self):return self.a>0
 def neg(self):return self.b<0
 def nonzero(self):return self.pos() or self.neg()
class AD:
 def __init__(self,v,d=0):
  if isinstance(v,AD):self.v,self.d=v.v,v.d
  else:self.v,self.d=I(v),I(d)
 def __add__(self,y):
  y=AD(y); return AD(self.v+y.v,self.d+y.d)
 __radd__=__add__
 def __neg__(self):return AD(-self.v,-self.d)
 def __sub__(self,y):return self+-AD(y)
 def __rsub__(self,y):return AD(y)+-self
 def __mul__(self,y):
  y=AD(y);return AD(self.v*y.v,self.d*y.v+self.v*y.d)
 __rmul__=__mul__
 def __truediv__(self,y):
  y=AD(y);return AD(self.v/y.v,(self.d*y.v-self.v*y.d)/(y.v*y.v))
 def __rtruediv__(self,y):return AD(y)/self
 def __pow__(self,n):
  r=AD(1)
  for _ in range(n):r=r*self
  return r
k=200;n=[3,34,161,131,119];ranks=[F(x,k)for x in n];sign=[1,-1,1,-1,1];c=F(1,20000)
def geom(R):
 d=R*c;b=c/(1+c*c-c*d);a=1/(1/d+b-c)
 p=[a,b,R*0+c,d,R*0+c];C=[[1+sign[i]*sign[j]*p[i]*p[j]for j in range(5)]for i in range(5)]
 t=(1-c*d)**2/(1+c*c);U=[p[i]*n[i]for i in range(5)]
 return p,C,t,U
def root(R):
 p,C,t,U=geom(R)
 return ranks[4]*U[4]+sum(sign[i]*U[i]*C[i][4]/t for i in range(4))
l=F(1545351566539,10**12);u=F(1545351566540,10**12)
assert root(l)>0 and root(u)<0
R=I(l,u);derivative=root(AD(R,1)).d;assert derivative.neg()
p,C,t,U=geom(R);assert t.pos() and (1-t).pos()
assert all(x.pos()for x in p) and (p[0]-p[2]).pos()
assert all((C[i][j]-t).pos()for i in range(5)for j in range(i+1,5))
# Symbolic identities can be checked directly by rational expansion; verify
# all four triple identities at distinct exact rational arguments.
for rr in [l,u,(l+u)/2,F(3,2),F(8,5)]:
 pp,CC,tt,UU=geom(rr)
 for i,j,h in [(0,1,2),(0,1,4),(1,2,3),(2,3,4)]:
  assert tt*CC[i][h]==CC[i][j]*CC[j][h]
 assert pp[0]!=pp[2] and pp[4]==pp[2]
# Correct actual Gram: F=(1/k)diag(p)Ldiag(p), upper Fij=(Cij/t) Ui Vj.
V=[None]*4+[I(1)];den=[]
for j in reversed(range(4)):
 D_j=sign[j]*ranks[j]*U[j]+sum(sign[i]*U[i]*C[i][j]/t for i in range(j))
 assert D_j.nonzero();den.append(D_j)
 V[j]=-U[j]*sum(sign[i]*V[i]*C[i][j]/t for i in range(j+1,5))/D_j
 assert V[j].pos()
W=[V[i]/U[i]for i in range(5)];pi=[V[i]/p[i]for i in range(5)]
assert all((W[i]/W[j]-(C[i][j]/t)**2).pos()for i in range(5)for j in range(i+1,5))
X=[[I(0)for j in range(5)]for i in range(5)]
for i in range(5):
 X[i][i]=ranks[i]*U[i]*V[i]
 for j in range(i+1,5):X[i][j]=X[j][i]=U[i]*V[j]*C[i][j]/t
# exact KERNEL by scalar root and recursion, not approximate equality
# Check strict positive lifted tridiagonal factor pivots in leaf order.
g,h,j,z=X[0][2],X[0][4],X[2][4],X[1][3]
P=X[1][4]-h;Q=X[3][4]-j
assert P.pos() and Q.pos()
xh=h*h/P;xj=j*j/Q;xg=X[0][1]-g-h-xh;assert xg.pos()
yg=g*g/xg;xl=X[1][2]-g-z-yg;assert xl.pos()
yl=z*z/xl;res=X[2][3]-j-z-xj-yl;assert res.pos()
assert X[0][3].pos()
# Ordinary CP factorization via two nonnegative Schur pivots.
def schur(X):
 return [[X[i][j]-X[i][0]*X[0][j]/X[0][0]for j in range(1,len(X))]for i in range(1,len(X))]
A=schur(X);B=schur(A)
assert all(q.pos()for row in A for q in row)and all(q.pos()for row in B for q in row)
# Physical exact route reconstruction and caps, all active upper and own.
# Identities by definition (exact rational argument tests below).
gamma=[]
for j in range(5):
 gcap=n[j]*n[j]*(C[j][j]-t)+sum(k*n[i]*(C[i][j]**2/t-t)for i in range(j))
 assert gcap.pos() and (F(1,100)-gcap).pos();gamma.append(gcap)
# Route multiplier checked independently on exact rational R endpoint panels.
# These are algebra-check panels, not certified optimizers unless R is root.
route=0
for rr in [l,u,(l+u)/2]:
 pp,CC,tt,UU=geom(rr);VV=[None]*4+[F(1)]
 for j in reversed(range(4)):
  DD=sign[j]*ranks[j]*UU[j]+sum(sign[i]*UU[i]*CC[i][j]/tt for i in range(j))
  VV[j]=-UU[j]*sum(sign[i]*VV[i]*CC[i][j]/tt for i in range(j+1,5))/DD
 for i in range(5):
  assert k*ranks[i]*UU[i]*VV[i]/(pp[i]*pp[i])==n[i]**2*(VV[i]/pp[i])
  for j in range(i+1,5):
   L=k*UU[i]*VV[j]*CC[i][j]/(tt*pp[i]*pp[j])
   Mup=CC[i][j]**2/tt;Mdown=tt
   Nij=CC[i][j]*L/Mup;Nji=CC[i][j]*L/Mdown
   assert Nij==k*n[i]*VV[j]/pp[j]
   assert Nji<k*n[j]*VV[i]/pp[i]
   assert Nij*Nji==L*L
   route+=2
# Print rational rounded enclosures only, no binary floating approximation.
def bounds(x,scale=10**9):
 return (x.a.numerator*scale//x.a.denominator, -((-x.b.numerator*scale)//x.b.denominator),scale)
print('Root bracket',l,u,'endpoint signs +,-; derivative enclosure',bounds(derivative))
print('Min C-t enclosure',bounds(min((C[i][j]-t for i in range(5)for j in range(i+1,5)),key=lambda x:x.a),10**12))
print('Path five pivots',*[bounds(x)for x in (P,Q,xg,xl,res)],'isolated14',bounds(X[0][3]))
print('All 10 reverse price margins strict; five source caps',*[bounds(g)for g in gamma])
print('Prefix kernel denominators strict signs',[1 if d.pos()else -1 for d in den[::-1]])
print('Two Schur residual entrywise lower bounds',bounds(min((x for a in A for x in a),key=lambda x:x.a)),bounds(min((x for a in B for x in a),key=lambda x:x.a)))
print('Exact literal rational endpoint route checks',route,'PASS')
