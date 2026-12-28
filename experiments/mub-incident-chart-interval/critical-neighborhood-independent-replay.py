import sympy as s
from fractions import Fraction as F
u,v,w,z,l,m=s.symbols("u v w z l m", real=True);I=s.I
q=4*v*v+v-2;qu=4*u*u-v-2;qw=w*w-20*v+11
Ktable=[]
for E in [1,-1]:
 h=v+I*u if E==1 else u+I*v; eta=z+I*w; H=s.conjugate(h);Q=s.conjugate(eta)
 L=l+I*m;Lc=l-I*m
 # Direct normalized component harmonics, without using author A,B arrays.
 P=L*H+I*(h-1);QQ=-E*L*H-1+E*h
 R=1-E*I*h+E*L*H;S=-h+I-L*H
 Pm=Lc*h+I*(H-1);Qm=-E*Lc*h+1-E*H
 vals=[P+Q*QQ,eta*R+S,Pm+Q*Qm]
 if E==1:
  expected=[(u*((4*v-2)*w+16*v-10),-3*v*w-6*v+6,4*(v-1)*(w+1)),(u*((2-4*v)*w+6),3*v*w-2*v+2,4*(1-v)),(u*((4*v-2)*w-16*v+10),-3*v*w+6*v-6,4*(v-1)*(1-w))]
 else:
  expected=[(u*((2-4*v)*w-6),-3*v*w-2*v+2,4*(1-v)),(u*((4*v-2)*w-16*v+10),3*v*w-6*v+6,4*(v-1)*(1-w)),(u*((2-4*v)*w+6),-3*v*w+2*v-2,4*(1-v))]
 Ks=[]
 for f,target in zip(vals,expected):
  a=s.expand(f).coeff(l);b=s.expand(f).coeff(m);c=s.expand(f).subs({l:0,m:0})
  A=2*s.re(a*s.conjugate(c));B=2*s.re(b*s.conjugate(c));C=s.expand(a*s.conjugate(a)+c*s.conjugate(c)-6)
  row=[(A+B)/2,(A-B)/2,C];krow=[]
  for lhs,rhs in zip(row,target):
   residual=s.expand(lhs-rhs);orig=residual;coeffs=[];terms=[]
   for divisor,var in [(z-E*(2-4*v),z),(qu,u),(qw,w),(q,v)]:
    quot,rem=s.div(residual,divisor,var);terms.append(quot*divisor)
    coeffs.append(sum(abs(x) for x in s.Poly(quot,u,v,w,z).coeffs()));residual=rem
   assert s.expand(residual)==0 and s.expand(orig-sum(terms))==0
   krow.append(sum(x*y for x,y in zip(coeffs,[20,2,68,2])))
  Ks.append(krow)
 Ktable.append(Ks)
print(Ktable)
assert Ktable==[[[1167,1175,1348],[1183,1137,1520],[1167,1175,1348]],[[1183,1137,1520],[1167,1175,1348],[1183,1137,1520]]]
delta=F(1,250000);epsilon=F(1,100000000)
assert 360*epsilon<delta
assert (1-delta/2)/3>F(1,4)
assert (1-5*delta)/2>=F(3,8)
assert 7*delta/F(3,8)<20*delta and 1+20*delta<2
assert (11-68*delta)/20>F(1,2)
qf=lambda x:4*x*x+x-2
assert qf(F(59,100))==-F(11,625)<-2*delta and qf(F(3,5))==F(1,25)>2*delta
actual=1536*delta;err=36*17**2*1520*delta
assert 16+1520*delta<17 and actual+err<64
assert 1618*delta<1 and 32*F(4,5)*F(2,5)*8>64
print('PASS exact independent quotient constants',actual,err,actual+err,'gap',32*F(4,5)*F(2,5)*8)