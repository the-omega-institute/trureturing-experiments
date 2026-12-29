import sympy as s
from fractions import Fraction as F
from itertools import product
l,a,b,c=s.symbols('l a b c',real=True)
assert s.expand(b*(c*c-a*a)-a*(c*c-b*b)-c*(b*b-a*a)-(b-a)*(c-b)*(c-a))==0
# Traceless real symmetric 3x3 universal fourth moment.
x,y,z,u,v=s.symbols('x y z u v',real=True)
R=s.Matrix([[x,z,u],[z,y,v],[u,v,-x-y]])
assert s.expand(s.trace(R**4)-s.trace(R**2)**2/2)==0
# D norm identity before unit specialization yields ||D||²=||R e||² if norm(R)=1.
I=s.I*s.Matrix([[0,-1,0],[1,0,0],[0,0,0]])/s.sqrt(2)
e=s.Matrix([0,0,1]);D=R**2-I**2
assert s.expand(s.trace(D**2)-(s.trace(R**2)**2/2+s.Rational(1,2)-s.trace(R**2)+(R*e).dot(R*e)))==0
# Weight identities of the exact inverse graph.
t=s.symbols('t',real=True)
r=1/(1+t);q=l*l*t/(1+l*l*t)
assert s.simplify(1-r-q-(1-l*l)*t/((1+t)*(1+l*l*t)))==0
# Every exact rational ordered sample reproduces strict triangle failure.
panels=0
for a,b,c in product(range(1,8),repeat=3):
 if not a<b<c: continue
 aa=[F(a,3),F(b,3),F(c,3)]
 ts=[u*u for u in aa]
 dd=[ts[2]-ts[1],-(ts[2]-ts[0]),ts[1]-ts[0]]
 assert sum(dd)==sum(t*d for t,d in zip(ts,dd))==0
 for ll in [F(1,5),F(-2,3),F(9,10)]:
  cc=[d*(1+t)*(1+ll*ll*t)/u for d,t,u in zip(dd,ts,aa)]
  kx=[u/(1+t) for u,t in zip(aa,ts)];ky=[-ll*u/(1+ll*ll*t) for u,t in zip(aa,ts)]
  ww=[(1-ll*ll)*t/((1+t)*(1+ll*ll*t)) for t in ts]
  assert sum(k*z for k,z in zip(kx,cc))==sum(k*z for k,z in zip(ky,cc))==0
  norm=[w*abs(c) for w,c in zip(ww,cc)]
  assert norm[1]-norm[0]-norm[2]==(1-ll*ll)*(aa[1]-aa[0])*(aa[2]-aa[1])*(aa[2]-aa[0])>0
  panels+=1
print('PASS exact traceless fourth moment, D norm identity, inverse graph weights and strict triangle failure;',panels,'ordered rational slope panels')
