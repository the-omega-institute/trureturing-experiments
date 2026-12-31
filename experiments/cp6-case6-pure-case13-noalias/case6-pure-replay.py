from fractions import Fraction as F
from itertools import product
def trig(t):
 return ((1-t*t)/(1+t*t),2*t/(1+t*t))
def mul(a,b):
 return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def neg(a):return (a[0],-a[1])
def mix(*a):
 z=(F(1),F(0))
 for x in a:z=mul(z,x)
 return z
def outer(v,w=F(1)):return [[w*x*y for y in v] for x in v]
def add(*ms):return [[sum(m[i][j] for m in ms) for j in range(6)] for i in range(6)]
def rank(a):
 m=[list(r) for r in a];n=0
 for j in range(len(m[0])):
  q=next((i for i in range(n,len(m)) if m[i][j]),None)
  if q is None:continue
  m[n],m[q]=m[q],m[n];v=m[n][j];m[n]=[x/v for x in m[n]]
  for i in range(n+1,len(m)):
   v=m[i][j]
   if v:m[i]=[x-v*y for x,y in zip(m[i],m[n])]
  n+=1
 return n
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def calc(A,x):
 M=A[5][5];y=M-x;w,h,z,l,u,v=A[1][5],A[3][5],A[2][5],A[4][5],A[1][4],A[2][3]
 X,Y,L,D4,D5=A[1][3],A[2][4],A[3][4],A[3][3],A[4][4]
 p=X*x-w*h;q=Y*y-z*l;D=p*q-u*v*x*y
 N4=u*((D4*x-h*h)*q-v*L*x*y);N5=v*((D5*y-l*l)*p-u*L*x*y)
 C=L*q-v*(D5*y-l*l);B=L*p-u*(D4*x-h*h)
 assert N4+q*B==L*D and p*C+N5==L*D
 return (M,y,w,h,z,l,u,v,X,Y,L,D4,D5,p,q,D,N4,N5,C,B)
panels=0; rank_checks=0; pairings=0; moments=0; missing=0
for i,j,k in product(range(4),range(4),range(4)):
 a,b,c,e=map(trig,[F(1,20+i),F(1,15+j),F(1,25+k),F(1,30+i+j+k)])
 d=trig(F(1,4));co=lambda a:a[0];si=lambda a:a[1]
 # All angles and tested sums are <π/2 for these exact rational half-angle panels.
 assert mix(d,neg(a),neg(c),neg(e))[1]>0
 assert mix(b,d,e)[0]>0 and mix(b,d,e)[1]>0
 assert mix(a,b,c,e,e)[0]>0
 dscale=[F(i+2,3),F(j+3,4),F(k+4,5),F(i+j+5,6),F(j+k+6,7),F(i+k+7,8)]
 sc=lambda v:[x/y for x,y in zip(v,dscale)]
 p12=sc([1,1,0,0,0,0]);p13=sc([1,0,1,0,0,0])
 U=sc([0,si(c),0,si(mix(b,c)),si(b),0])
 V=sc([0,0,si(c),si(a),si(mix(a,c)),0])
 W=sc([0,si(d),0,si(mix(b,d)),0,si(b)])
 Z=sc([0,0,si(mix(a,e)),0,si(e),si(a)])
 rays=[p12,p13,U,V,W,Z]
 assert rank(rays)==6;rank_checks+=1
 S=[[1,-1,-1,co(b),co(a),co(e)],[-1,1,1,-co(b),co(mix(b,c)),co(mix(b,d))],[-1,1,1,co(mix(a,c)),-co(a),-co(e)],[co(b),-co(b),co(mix(a,c)),1,-co(c),-co(d)],[co(a),co(mix(b,c)),-co(a),-co(c),1,co(mix(a,e))],[co(e),co(mix(b,d)),-co(e),-co(d),co(mix(a,e)),1]]
 S=[[F(S[ii][jj])*dscale[ii]*dscale[jj] for jj in range(6)] for ii in range(6)]
 for r in rays:
  sr=[dot(row,r) for row in S]
  assert dot(sr,r)==0 and all(t>=0 for t in sr);pairings+=1
 # pair span columns genuinely mixed; both original coordinate pair rays retained as span.
 f1=[x+2*y for x,y in zip(p12,p13)];f2=[3*x+y for x,y in zip(p12,p13)]
 pair=add(outer(f1,F(2,3)),outer(f2,F(3,5)))
 Ru,Rv,Rw,Rz=[outer(r,F(jj+2+i, jj+3+k)) for jj,r in enumerate([U,V,W,Z])]
 A=add(pair,Ru,Rv,Rw,Rz);x=Rw[5][5]
 M,y,w,h,z,l,u,v,X,Y,L,D4,D5,p,q,D,N4,N5,C,B=calc(A,x)
 T=Ru[3][4];J=Rv[3][4]
 assert all(t>0 for t in (x,y,p,q,D,T,J,C,B));assert N4==p*C and N5==q*B
 assert T==N4/D==p*C/D and J==N5/D==q*B/D
 P=p/x;Q=q/y
 assert P==Ru[1][3] and Q==Rv[2][4]
 assert u/P<Q/v
 assert (u*P/T,P*T/u,u*T/P)==(Ru[1][1],Ru[3][3],Ru[4][4])
 assert (v*Q/J,v*J/Q,Q*J/v)==(Rv[2][2],Rv[3][3],Rv[4][4])
 assert (w*w*C+u*D)/(x*C)==Ru[1][1]+Rw[1][1]
 assert (z*z*B+v*D)/(y*B)==Rv[2][2]+Rz[2][2]
 a0,b0,c0=A[0][0],A[0][1],A[0][2];kap=pair[1][1]-b0*b0/a0;eta=A[1][2]-b0*c0/a0
 assert kap>0 and eta<0
 assert kap*(pair[2][2]-c0*c0/a0)==eta*eta
 assert pair==add(outer([1,b0/a0,c0/a0,0,0,0],a0),outer([0,1,eta/kap,0,0,0],kap))
 moments+=10;panels+=1
 # Missing activity readout: all 15 masks excluding full.
 for mask in range(15):
  blocks=[r if mask&(1<<jj) else outer([0]*6) for jj,r in enumerate([Ru,Rv,Rw,Rz])]
  A0=add(pair,*blocks);x0=blocks[2][5][5];y0=blocks[3][5][5]
  if not mask&4:assert x0==0
  elif not mask&8:assert x0==A0[5][5]
  elif not mask&1:assert x0==A0[1][5]*A0[3][5]/A0[1][3]
  elif not mask&2:assert y0==A0[2][5]*A0[4][5]/A0[2][4]
  else:raise AssertionError
  missing+=1
print('genuine exact panels',panels,'rank',rank_checks,'copositive ray controls',pairings,'moment checks',moments,'missing masks',missing)

# Synthetic degenerate polynomial controls. These check identities of the degenerate
# normalization algebra, not the existence of a genuine exposing angle panel.
import sympy as s
x=s.symbols('x');D4,D5,L=s.symbols('D4 D5 L');cases=[(5,4,5,1,2,1,1,1,2),(4,5,6,2,1,3,1,2,3),(4,3,5,1,1,1,1,2,2)]
deg=0
for M,X,Y,w,h,z,l,u,v in cases:
 y=M-x;p=X*x-w*h;q=Y*y-z*l;D=p*q-u*v*x*y
 N4=u*((D4*x-h*h)*q-v*L*x*y);N5=v*((D5*y-l*l)*p-u*L*x*y)
 C=L*q-v*(D5*y-l*l);B=L*p-u*(D4*x-h*h)
 sol=s.solve(s.Poly(N4-p*C,x).all_coeffs(),[D4,D5,L])
 assert sol
 assert s.expand((N4-p*C).subs(sol))==s.expand((N5-q*B).subs(sol))==0
 Cs=C.subs(sol);Bs=B.subs(sol)
 E=s.cancel((w*w*Cs+u*D)/x);H=s.cancel((z*z*Bs+v*D)/y)
 assert s.Poly(E,x).degree()<=1 and s.Poly(H,x).degree()<=1
 assert s.cancel(w*w/x+u*p/(x*(N4/D).subs(sol))-E/Cs)==0
 assert s.cancel(z*z/y+v*q/(y*(N5/D).subs(sol))-H/Bs)==0
 s2,s3,eta=s.symbols('s2 s3 eta')
 G=s.expand((s2*Cs-E)*(s3*Bs-H)-eta*eta*Cs*Bs)
 assert s.Poly(G,x).degree()<=2
 deg+=1
print('synthetic identically-zero quadratic panels',deg,'Möbius reductions',2*deg)
