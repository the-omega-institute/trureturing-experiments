# Exact polynomial certificates for the joint zero-covariance arbitrary-twist exclusion.
# SymPy used solely for rational polynomial expansion/division; no Groebner
# solver, numerical roots, or inequality optimization is needed by this replay.
import sympy as s
from itertools import product
x,y,z,w,v,u=s.symbols('x y z w v u',real=True)
I=s.I;h=x+I*y;eta=z+I*w
q=4*v*v+v-2;qu=4*u*u-v-2;qw=w*w-20*v+11
checks=0
def eq(a,b):
 global checks
 assert s.expand(a-b)==0
 checks+=1
eq((4*v-2)*(1+v)-v,q)
eq(4*(1-v*v)-(v+2),-q)
eq(1-(4*v-2)**2-(20*v-11),-4*q)
same=[
 [u*((4*v-2)*w+16*v-10),-3*v*w-6*v+6,4*(v-1)*(w+1)],
 [u*((2-4*v)*w+6),3*v*w-2*v+2,4*(1-v)],
 [u*((4*v-2)*w-16*v+10),-3*v*w+6*v-6,4*(v-1)*(1-w)]]
opp=[
 [u*((2-4*v)*w-6),-3*v*w-2*v+2,4*(1-v)],
 [u*((4*v-2)*w-16*v+10),3*v*w-6*v+6,4*(v-1)*(1-w)],
 [u*((2-4*v)*w+6),-3*v*w+2*v-2,4*(1-v)]]
def reduce(f):
 f=s.expand(f)
 f=s.rem(f,qu,u); f=s.rem(f,qw,w); f=s.rem(f,q,v)
 return s.expand(f)
for ep,expected in [(1,same),(-1,opp)]:
 subst={x:v,y:u,z:2-4*v} if ep==1 else {x:u,y:v,z:4*v-2}
 # normalized nonconstant Fourier coefficient = A L^(±1)+B
 A=[s.conjugate(h)*(1-ep*s.conjugate(eta)),s.conjugate(h)*(ep*eta-1),h*(1-ep*s.conjugate(eta)),h*(1-ep*eta)]
 B=[I*(h-1)+s.conjugate(eta)*(-1+ep*h),eta*(1-ep*I*h)-h+I,
    I*(s.conjugate(h)-1)+s.conjugate(eta)*(1-ep*s.conjugate(h)),
    eta*(1+ep*I*s.conjugate(h))-s.conjugate(h)-I]
 rows=[]
 for j,(a,b) in enumerate(zip(A[:3],B[:3])):
  g=s.expand(a*s.conjugate(b));c=s.expand(a*s.conjugate(a)+b*s.conjugate(b)-6)
  ar=2*s.re(g);br=(-2 if j<2 else 2)*s.im(g)
  row=[(ar+br)/2,(ar-br)/2,c]
  vals=[reduce(t.subs(subst,simultaneous=True)) for t in row]
  rows.append(vals)
  for val,exp in zip(vals,expected[j]):eq(val,exp)
 # transformed determinant equals original augmented determinant / (-2)
 bracket=4*v*v*w*w-16*v*v-15*v*w*w+44*v+2*w*w-28
 eq(-2*s.det(s.Matrix(rows)), -32*ep*u*(v-1)*bracket)
 eq(bracket.subs(w*w,20*v-11),80*v**3-360*v*v+249*v-50)
 eq(bracket.subs(w*w,20*v-11),(20*v-95)*q+384*v-240)
 assert q.subs(v,1)!=0 and q.subs(v,-1)!=0 and q.subs(v,s.Rational(5,8))==s.Rational(3,16)
 checks+=3


# Exact robust quotient coefficient bounds for the closed radius 10^-8.
def coefficient_sum(f):
 return sum(abs(c) for c in s.Poly(f,u,v,w,z).coeffs())
K_expected={
 1:[[1167,1175,1348],[1183,1137,1520],[1167,1175,1348]],
 -1:[[1183,1137,1520],[1167,1175,1348],[1183,1137,1520]]}
for ep,expected in [(1,same),(-1,opp)]:
 subst={x:v,y:u} if ep==1 else {x:u,y:v}
 z0=ep*(2-4*v)
 A=[s.conjugate(h)*(1-ep*s.conjugate(eta)),s.conjugate(h)*(ep*eta-1),h*(1-ep*s.conjugate(eta))]
 B=[I*(h-1)+s.conjugate(eta)*(-1+ep*h),eta*(1-ep*I*h)-h+I,
    I*(s.conjugate(h)-1)+s.conjugate(eta)*(1-ep*s.conjugate(h))]
 for j,(a,b) in enumerate(zip(A,B)):
  g=s.expand(a*s.conjugate(b));c=s.expand(a*s.conjugate(a)+b*s.conjugate(b)-6)
  ar=2*s.re(g);br=(-2 if j<2 else 2)*s.im(g)
  row=[(ar+br)/2,(ar-br)/2,c]
  for k,r in enumerate(row):
   f=s.expand(r.subs(subst,simultaneous=True)-expected[j][k]);orig=f;parts=[];norms=[]
   for p,sym in [(z-z0,z),(qu,u),(qw,w),(q,v)]:
    D,f=s.div(f,p,sym);parts.append(D*p);norms.append(coefficient_sum(D))
   eq(f,0);eq(orig,sum(parts))
   K=sum(a*b for a,b in zip((20,2,68,2),norms))
   assert K==K_expected[ep][j][k] and K<=1520
   checks+=1
D=s.Rational(1,250000);eps=s.Rational(1,10**8)
assert 360*eps<D and D<s.Rational(1,1000)
assert (1-D/2)/3>s.Rational(1,4) and (1-5*D)/2>s.Rational(3,8)
assert s.Rational(7)*D/s.Rational(3,8)<20*D and 20*D<=1
assert (11-68*D)/20>s.Rational(1,2)
assert q.subs(v,s.Rational(59,100))==-s.Rational(11,625)<-2*D
assert q.subs(v,s.Rational(3,5))==s.Rational(1,25)>2*D
assert 1618*D<1 and 48/s.Integer(5)-1>8
assert 16+1520*D<17
assert 36*17**2*1520*D+1536*D<64
assert 32*s.Rational(4,5)*s.Rational(2,5)*8>64
print("PASS",checks,"exact mean, determinant, quotient identities; both orientations; rational neighborhood bounds")
