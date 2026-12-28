# Exact symbolic diagonal branch certificate; no numerical or Groebner black box.
import sympy as s
x,y,z,q,J=s.symbols('x y z q J')
Q=s.Rational
D=(1+x*x)*(1+y*y);B=(1-x*x)*(1-y*y);H=1+x*y
T=(3+6*x*x-x**4)/4;V=(3+6*y*y-y**4)/4
F0=-(1-y*y)*x/2;F1=(1-x*x)*y/2;F2=y-x
F=F0**2+F1**2+F2**2-F0*F1-F0*F2-F1*F2
D0=1+q+z*z;B0=1-q+z*z;H0=1+z
Fsym=(q*z*z-3*q*z+3*q+z**3-3*z)/4
TV=(-3*q*q-6*q*z*z+18*q+z**4+42*z*z+9)/16
sumplus=(-q*q+6*q+2*z*z+6)/4
summinus=(-q*z*z+3*q+12*z*z)/4
checks=0
def eq(a,b):
  global checks
  assert s.cancel(a-b)==0
  checks+=1
def symcheck(a,b):eq(a,b.subs({q:x*x+y*y,z:x*y}, simultaneous=True))
for a,b in [(D,D0),(B,B0),(H,H0),(F,Fsym),(T*V,TV),(T+V,sumplus),(V*x*x+T*y*y,summinus)]:symcheck(a,b)
Am=4*q**2*z**2+6*q**2*z+3*q**2+4*q*z**4+12*q*z**3-6*q*z**2-36*q*z-18*q-2*z**5-49*z**4-84*z**3-42*z**2-18*z-9
Bm=-2*q*z**2-3*q*z+7*z**3+6*z**2-9*z-6
Cm=q-z*z+4*z-1
Jm=-z*(z*z-q-3)/(4*H0)
eq(-8*(Jm+B0/4)*H0-2*D0+4*H0**2,0)
eq(2*(q+2*z)-D0,Cm)
eq(16*H0**2*(Jm**2-TV),Am)
eq(H0*(4*(summinus+Jm*z+Fsym)-6*D0),Bm)
a=z**6-4*z**5-9*z**4-4*z**3+11*z**2-3
b=z**4-6*z**3-8*z**2+6*z+3
eq(Am.subs(q,z*z-4*z+1),8*a)
eq(Bm.subs(q,z*z-4*z+1),-2*b)
u=-8*z**3+55*z**2+22*z-101
v=8*z**5-39*z**4-44*z**3+28*z**2+128*z-53
eq(u*a+v*b,144)
P=q**2*z**2+3*q**2*z+3*q**2+q*z**4+12*q*z-9*q+z**5-16*z**4-42*z**3+48*z**2-27*z
Qp=-q**2*z-q**2+q*z**3-2*q*z**2+q*z+6*q+z**4-4*z**3-10*z**2+12*z-3
R=q**2-12*q*z**2-4*q*z-12*q+3*z**4-36*z**3+22*z**2-36*z+3
Jp=-(z**3-z*q+3*z*z-3*q-15*z+3)/(4*H0)
g1=(Jp+B0/4)**2-3*(q+2*z)+D0/2
g2=(Jp+B0/4-H0)**2-3*D0/2
eq(g2-g1,0)
eq(16*H0**2*(Jp**2-TV),4*P)
eq(H0*(4*(sumplus+Jp+Fsym)-6*D0),Qp)
eq(16*H0**2*g1,4*R)
rP=H0*((13*z**3+27*z**2+33*z+27)*q-(3*z**5-31*z**4-30*z**3-6*z**2-81*z+9))
rQ=(-11*z**3-18*z**2-15*z-6)*q+3*z**5-32*z**4-18*z**3-24*z**2-21*z
c=R.coeff(q,1);d=R.subs(q,0)
A=2*z**8-23*z**7-25*z**6-267*z**5-3*z**4-153*z**3+45*z**2+27*z-27
B=2*z**8-11*z**7-49*z**6-135*z**5-165*z**4-81*z**3-75*z**2-45*z-9
# Explicit quadratic resultant norm identities, valid by direct multiplication
for f,rh,target in [(P,rP,24*H0**4*A),(Qp,rQ,-12*H0**2*B)]:
  div,rem=s.div(f,R,q);eq(rem,rh);eq(f,div*R+rh)
  aa=s.expand(rh).coeff(q,1);bb=rh.subs(q,0)
  eq(rh*(bb-aa*c-aa*q)+aa**2*R,target)
U=-360034380817708*z**7+2208907863498694*z**6+7455463628568032*z**5+19352931842801058*z**4+16520023725368643*z**3+1567615941501957*z**2+9462538852349721*z+439636087989855
Vv=360034380817708*z**7-4369114148404942*z**6-1762738444747736*z**5-46504379036537370*z**4+29407590832645269*z**3-41071475644602993*z**2+33620681591668467*z-12137877976949613
eq(U*A+Vv*B,97370727416820432)
print("PASS explicit rational polynomial identities",checks, "both orientation ideals excluded with H nonzero")
