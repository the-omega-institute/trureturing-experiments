#!/usr/bin/env python3
"""Exact transverse Jacobian rank at a literal balanced, fully supported witness."""
from fractions import Fraction as F
from itertools import product
# Exact square-root quotient arithmetic, no floating point.
P=(2,3,5,7,-1);N=32
def bas(k=0,t=1):
 a=[F(0)]*N;a[k]=F(t);return tuple(a)
O=bas(t=0);ONE=bas();SQ2=bas(1);SQ3=bas(2);SQ5=bas(4);SQ7=bas(8);II=bas(16)
def a(x,y):return tuple(u+v for u,v in zip(x,y))
def n(x):return tuple(-u for u in x)
def sc(x,k):return tuple(u*k for u in x)
def m(x,y):
 z=[F(0)]*N
 for i,u in enumerate(x):
  if not u:continue
  for j,v in enumerate(y):
   if not v:continue
   t=u*v
   for k,p in enumerate(P):
    if ((i&j)>>k)&1:t*=p
   z[i^j]+=t
 return tuple(z)
def c(x):return tuple(-u if j&16 else u for j,u in enumerate(x))
def sm(xs):
 q=O
 for x in xs:q=a(q,x)
 return q
def sub(x,y):return a(x,n(y))
def real(x):return sc(a(x,c(x)),F(1,2))
def imag(x):return m(sc(sub(x,c(x)),F(-1,2)),II)
def ns(x):return m(x,c(x))
def dot(x,y):return sm(m(u,v) for u,v in zip(x,y))
def cross(x,y):return tuple(sub(m(x[(i+1)%3],y[(i+2)%3]),m(x[(i+2)%3],y[(i+1)%3])) for i in range(3))
def qm(q,r):
 x,y=q;u,v=r
 return sub(m(x,u),m(y,c(v))),a(m(x,v),m(y,c(u)))
def qs(q):return c(q[0]),n(q[1])
def qn(q):return a(ns(q[0]),ns(q[1]))
def ce(x):return x,O
def qsc(q,z):return m(q[0],z),m(q[1],z)
def rot_raw(q,x):
 v=(m(II,x[0]),a(x[1],m(II,x[2])))
 u=qm(qm(q,v),qs(q));assert real(u[0])==O
 return imag(u[0]),real(u[1]),imag(u[1])
def nz(v):return any(x!=O for x in v)
def parallel(x,y):return not nz(cross(x,y))
W=[ONE,a(bas(t=F(-1,2)),sc(m(II,SQ3),F(1,2))),O];W[2]=c(W[1])
def w(k):return W[k%3]
inv2=sc(SQ2,F(1,2));inv3=sc(SQ3,F(1,3))


def va(u,v):return tuple(a(x,y) for x,y in zip(u,v))
def vs(u,k):return tuple(sc(x,k) for x in u)
axis=(ONE,O,O); J=(O,ONE)
def qimag(q):return imag(q[0]),real(q[1]),imag(q[1])
def qadd(q,r):return a(q[0],r[0]),a(q[1],r[1])
def qsum(L):
 z=(O,O)
 for e in L:z=qadd(z,e)
 return z
def qeq(q,r):return q==r
def hfun(X,Y):
 return lambda p,j:(m(inv2,X[(p-j)%3]),m(inv2,Y[(p+j)%3]))
def dephase(H):
 L=[qs(H(p,0)) for p in range(3)];R=[qm(qs(H(0,j)),H(0,0)) for j in range(3)]
 D=lambda p,j:qm(qm(L[p],H(p,j)),R[j])
 z=D(1,1);assert real(z[0])==bas(t=F(-1,2)) and qn(z)==ONE
 Z=[ce(ONE),z,qs(z)]
 for p,j in product(range(3),repeat=2):assert D(p,j)==Z[(p*j)%3]
 S=tuple(m(sc(SQ3,F(2,3)),v) for v in qimag(z))
 assert dot(S,S)==ONE
 masses=[sc(a(ONE,dot(S,rot_raw(L[p],axis))),F(1,2)) for p in range(3)]
 return L,R,z,S,masses

u=a(bas(t=F(-1,4)),sc(m(II,m(SQ3,SQ5)),F(1,4)))
v=a(bas(t=F(-3,4)),sc(m(II,SQ7),F(1,4)))
X=[ONE,ONE,u];Y=[ONE,ONE,v]
inv6=sc(m(SQ2,SQ3),F(1,6))
def trace(X):return sm(m(X[(k+1)%3],c(X[k])) for k in range(3))
assert trace(X)==bas(t=F(1,2)) and trace(Y)==bas(t=F(-1,2))
def dft(x):return [m(inv6,sm(m(x[k],w(i*k)) for k in range(3))) for i in range(3)]
A,B=dft(X),dft(Y);U=list(zip(A,B))
assert all(qn(q)==ONE and q[0]!=O and q[1]!=O for q in U)
Z=[m(al,be) for al,be in U];ZP=[m(c(al),be) for al,be in U]
axis=(ONE,O,O)
for i in range(3):
 raw=(O,real(Z[i]),imag(Z[i]));assert rot_raw(qs(U[i]),raw)==(O,real(ZP[i]),imag(ZP[i]))
rows=[]
# Unknowns: t[0:3], t'[3:6], b real/imag[6:12], c real/imag[12:18], da[18].
for i,j in product(range(3),repeat=2):
 aa=[O]*19;aa[i]=ONE;h=m(c(Z[i]),w(2*i*j));aa[6+2*j]=real(h);aa[7+2*j]=real(m(h,II));rows.append(aa)
for i,j in product(range(3),repeat=2):
 aa=[O]*19;aa[3+i]=ONE;h=m(c(ZP[i]),w(2*i*j));aa[12+2*j]=real(h);aa[13+2*j]=real(m(h,II));rows.append(aa)
for p,j in product(range(3),repeat=2):
 aa=[O]*19
 g=(m(inv2,X[(p-j)%3]),m(inv2,Y[(p+j)%3]))
 vb=rot_raw(g,axis);vc=rot_raw(qs(g),axis)
 assert vb[0]==vc[0]==O
 aa[6+2*p],aa[7+2*p]=vb[1],vb[2];aa[12+2*j],aa[13+2*j]=vc[1],vc[2];aa[18]=bas(t=2);rows.append(aa)
# Exact modular field specialization. Each radicand has a square root modulo prime.
def prime(p):return p>=2 and all(p%d for d in range(2,int(p**.5)+1))
p0=None
for p in range(1009,5000):
 if not prime(p):continue
 rt=[next((j for j in range(p) if j*j%p==d%p),None) for d in P]
 if None not in rt:p0=p;break
assert p0
def mod(z):
 val=0
 for k,co in enumerate(z):
  if not co:continue
  assert co.denominator%p0
  t=co.numerator*pow(co.denominator,-1,p0)
  for j,r in enumerate(rt):
   if (k>>j)&1:t=t*r
  val=(val+t)%p0
 return val
M=[[mod(x) for x in row] for row in rows]
R0=[row[:] for row in M];ids=list(range(len(M)));rk=0;det=1
for col in range(19):
 piv=next((i for i in range(rk,len(M)) if M[i][col]),None)
 if piv is None:continue
 M[rk],M[piv]=M[piv],M[rk];ids[rk],ids[piv]=ids[piv],ids[rk]
 v=M[rk][col];det=det*v%p0
 for j in range(col,19):M[rk][j]=M[rk][j]*pow(v,-1,p0)%p0
 for i in range(rk+1,len(M)):
  v=M[i][col]
  for j in range(col,19):M[i][j]=(M[i][j]-v*M[rk][j])%p0
 rk+=1
print("prime",p0,"roots",rt,"rank",rk,"pivot rows",ids[:rk],"pivot product",det)
assert rk==19
# Independently compute determinant of the selected 19 rows in pivot order.
J=[R0[i][:] for i in ids[:rk]];dd=1
for j in range(19):
 assert J[j][j]!=0
 d=J[j][j];dd=dd*d%p0
 for i in range(j+1,19):
  f=J[i][j]*pow(d,-1,p0)%p0
  for k in range(j,19):J[i][k]=(J[i][k]-f*J[j][k])%p0
assert dd==det==492
assert all(r*r%p0==d%p0 for r,d in zip(rt,P))
print('selected exact minor modular determinant',dd)

# Exact infinitesimal complex-trace perturbation, proving all anchor row masses split.
DX=[O,sc(II,F(4,5)),sc(m(II,X[2]),F(2,5))]
DY=[O,sc(II,F(-4,7)),sc(m(II,Y[2]),F(-2,7))]
def ds(q):return qs(q[0]),qs(q[1])
def dm(q,r):return qm(q[0],r[0]),qadd(qm(q[1],r[0]),qm(q[0],r[1]))
def Hd(p,j):return ((m(inv2,X[(p-j)%3]),m(inv2,Y[(p+j)%3])),(m(inv2,DX[(p-j)%3]),m(inv2,DY[(p+j)%3])))
def dmass(H):
 L=[ds(H(p,0)) for p in range(3)];R=[dm(ds(H(0,j)),H(0,0)) for j in range(3)]
 z=dm(dm(L[1],H(1,1)),R[1]);S=[tuple(m(sc(SQ3,F(2,3)),q) for q in qimag(zz)) for zz in z]
 Ms=[];Ds=[]
 iq=(ce(II),(O,O))
 for l in L:
  a0,b0=dm(dm(l,iq),ds(l));A0,B0=qimag(a0),qimag(b0)
  Ms.append(sc(a(ONE,dot(S[0],A0)),F(1,2)))
  Ds.append(sc(a(dot(S[0],B0),dot(S[1],A0)),F(1,2)))
 return Ms,Ds
MB,DB=dmass(Hd);MC,DC=dmass(lambda p,j:ds(Hd(j,p)))
print("B mass mod",list(map(mod,MB)),"C mass mod",list(map(mod,MC)))
print("B derivative mod",list(map(mod,DB)),"C derivative mod",list(map(mod,DC)))
assert MB[0]==MB[1] and MB[1]!=MB[2] and DB[0]!=DB[1]
assert MC[1]==MC[2] and MC[0]!=MC[1] and DC[1]!=DC[2]
assert sm(MB)!=bas(t=F(3,2)) and sm(MC)!=bas(t=F(3,2))

# Literal actual complex witness using raw positive quaternion ray representatives.
rho=[sc(SQ2,F(1,3)),sc(m(SQ5,SQ7),F(1,12)),sc(m(SQ5,SQ7),F(1,12))]
for i,zi in enumerate(Z):assert ns(zi)==m(rho[i],rho[i])
AR=[(rho[i],m(II,Z[i])) for i in range(3)]
AQ=[[AR[i] if i==j else (O,O) for j in range(3)] for i in range(3)]
BQ=[[ce(m(inv3,w(i*j))) for j in range(3)] for i in range(3)]
CQ=[[qsc(qm(U[i],ce(w(i*j))),inv3) for j in range(3)] for i in range(3)]
def Q(M):
 N0=[[O]*6 for _ in range(6)]
 for i,j in product(range(3),repeat=2):
  x,y=M[i][j]
  N0[2*i][2*j]=x;N0[2*i][2*j+1]=y
  N0[2*i+1][2*j]=n(c(y));N0[2*i+1][2*j+1]=c(x)
 return N0
A,B,C=map(Q,(AQ,BQ,CQ))
NR=[[qn(r) for r in AR for _ in range(2)],[ONE]*6,[ONE]*6]
def ipcol(X,Y,i,j):return sm(m(c(X[k][i]),Y[k][j]) for k in range(6))
for X,NN in zip((A,B,C),NR):
 for i,j in product(range(6),repeat=2):
  assert ipcol(X,X,i,j)==(NN[i] if i==j else O)
for i,j in ((0,1),(0,2),(1,2)):
 X,Y=(A,B,C)[i],(A,B,C)[j]
 for p,r in product(range(6),repeat=2):
  assert ns(ipcol(X,Y,p,r))==sc(m(NR[i][p],NR[j][r]),F(1,6))
print("108 exact raw complex Gram and108 relative norm controls, normalized physical entries 1/6")

# All independent ordered-ratio phase sheets at the same strict trace point.
def jac(X,Y):
 A,B=dft(X),dft(Y);U=list(zip(A,B))
 Z=[m(al,be) for al,be in U];ZP=[m(c(al),be) for al,be in U]
 rows=[]
 for i,j in product(range(3),repeat=2):
  aa=[O]*19;aa[i]=ONE;h=m(c(Z[i]),w(2*i*j));aa[6+2*j]=real(h);aa[7+2*j]=real(m(h,II));rows.append(aa)
 for i,j in product(range(3),repeat=2):
  aa=[O]*19;aa[3+i]=ONE;h=m(c(ZP[i]),w(2*i*j));aa[12+2*j]=real(h);aa[13+2*j]=real(m(h,II));rows.append(aa)
 for p,j in product(range(3),repeat=2):
  aa=[O]*19;g=(m(inv2,X[(p-j)%3]),m(inv2,Y[(p+j)%3]));vb=rot_raw(g,axis);vc=rot_raw(qs(g),axis)
  aa[6+2*p],aa[7+2*p]=vb[1],vb[2];aa[12+2*j],aa[13+2*j]=vc[1],vc[2];aa[18]=bas(t=2);rows.append(aa)
 return rows
def rankmat(rows):
 M=[[mod(z) for z in row] for row in rows];ids=list(range(27));rk=0;dt=1
 for j in range(19):
  i=next((i for i in range(rk,27) if M[i][j]),None)
  if i is None:continue
  M[i],M[rk]=M[rk],M[i];ids[i],ids[rk]=ids[rk],ids[i];v=M[rk][j];dt=dt*v%p0
  for k in range(j,19):M[rk][k]=M[rk][k]*pow(v,-1,p0)%p0
  for i in range(rk+1,27):
   v=M[i][j]
   for k in range(j,19):M[i][k]=(M[i][k]-v*M[rk][k])%p0
  rk+=1
 return rk,dt,ids[:rk]
from itertools import permutations
u0=a(bas(t=F(-1,4)),sc(m(II,m(SQ3,SQ5)),F(1,4)))
v0=a(bas(t=F(-3,4)),sc(m(II,SQ7),F(1,4)))
R1=[ONE,u0,c(u0)];R2=[ONE,v0,c(v0)]
counts={};products=[];patterns=set()
for xr,yr in product(permutations(R1),permutations(R2)):
 x=[ONE,xr[0],m(xr[0],xr[1])];y=[ONE,yr[0],m(yr[0],yr[1])]
 rr=jac(x,y);rk,dt,ids=rankmat(rr);counts[rk]=counts.get(rk,0)+1
 assert rk==19 and dt!=0
 J0=[[mod(z) for z in rr[i]] for i in ids];dd=1
 for j in range(19):
  assert J0[j][j]!=0
  vv=J0[j][j];dd=dd*vv%p0
  for i in range(j+1,19):
   ff=J0[i][j]*pow(vv,-1,p0)%p0
   for k in range(j,19):J0[i][k]=(J0[i][k]-ff*J0[j][k])%p0
 assert dd==dt
 patterns.add(tuple(ids));products.append(dt)
print('36 phase sheets rank19, modular pivot products',products)
print('all36 selected minor determinants independently recalculated; distinct row patterns',len(patterns))

# Global variable-trace clock-bearing axial uniqueness: all cyclic sign masks.
for eps in product((-1,1),repeat=3):
 counts=[1+eps[(i+1)%3]*eps[i] for i in range(3)]
 if len(set(eps))==1:assert counts==[2,2,2]
 else:assert sorted(counts)==[0,0,2]
print("8 exact cyclic sign masks for global variable-trace clock-bearing uniqueness")
