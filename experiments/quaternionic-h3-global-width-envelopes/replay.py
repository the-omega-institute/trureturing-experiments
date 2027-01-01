from fractions import Fraction as F
from itertools import product,permutations
# Exact constants: no floating-point threshold.
assert F(4)*F(35,192)<F(15,16)**2
assert F(312,128)<F(5,2) and F(208,224)<1
assert F(312,224)<F(3,2)
assert F(130,256)**2<3 and F(78,256)<3
assert F(3,128)**2*F(1,2)<F(1,16)**2
assert 1882**2>6*768**2 and 549**2>6*224**2
assert 256**2==65536
# Discriminant-scale and variance factors: S^3>=4delta, gS>=4delta/3.
assert F(4,768)==F(1,192) and F(4,3*224)>F(1,192)
assert F(2,3)*F(3,4)**2==F(3,8)
assert F(2,3)*F(3,8)==F(1,4)
assert 96**2*6==55296
for g,S0 in [(F(1,7),F(2,3)),(F(1,100),F(3,4)),(F(3,8),F(3,4))]:
 delta=g*(S0-g)*S0
 assert S0**3>=4*delta and g*S0>=F(4,3)*delta
assert F(1,128)**2/F(6)**3<F(1,64)**2
# Exact rational cyclotomic complex Q(w), w^2+w+1=0.
class C:
 def __init__(self,a=0,b=0):
  if isinstance(a,C):self.a,self.b=a.a,a.b
  else:self.a,self.b=F(a),F(b)
 def __add__(x,y):
  y=C(y);return C(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return C(-x.a,-x.b)
 def __sub__(x,y):return x+-C(y)
 def __rsub__(x,y):return C(y)+-x
 def __mul__(x,y):
  y=C(y);return C(x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a-x.b*y.b)
 __rmul__=__mul__
 def __truediv__(x,y):
  y=C(y);return x*y.bar()*F(1,y.norm())
 def __pow__(x,n):
  if n==0:return C(1)
  if n<0:return (C(1)/x)**(-n)
  if n==1:return x
  return x*x**(n-1)
 def bar(x):return C(x.a-x.b,-x.b)
 def norm(x):return x.a*x.a-x.a*x.b+x.b*x.b
 def __eq__(x,y):
  y=C(y);return (x.a,x.b)==(y.a,y.b)
w=C(0,1);roots=[C(1),w,w*w]
assert w**3==1 and sum(roots)==0
def unit(t):return C(1-3*t*t+2*t,4*t)/(1+3*t*t)
cnt=0
for a,b,c in permutations(range(3)):
 for p,q in product(range(-4,5),repeat=2):
  x=roots[a]*unit(F(p,1024));y=roots[b]*unit(F(q,1024));z=(x*y).bar()
  L=[x,y,z];D=sum(L)
  assert x*y*z==1 and all(l.norm()==1 for l in L)
  assert D.norm()<F(1,16)**2
  for l in L:
   assert l**3-1==D*l*l-D.bar()*l
   assert (l**3-1).norm()<=4*D.norm()
   assert min((l-r).norm() for r in roots)<=4*D.norm()
  cnt+=1
# Ideal distinct-chirp autocorrelation expansion checked for all exponents and
# literal rational cyclotomic amplitudes. Distinct masses assumed in theorem;
# formula itself holds also degenerate amplitudes.
n=0
for c,d,k in product(range(3),range(3),(1,2)):
 for P,Q in [(C(2,1),C(1,-2)),(C(F(1,3),F(2,5)),C(F(-4,7),F(3,8)))]:
  f=[w**((c*i*i+d*i)%3)*(P+Q*w**((k*i)%3)) for i in range(3)]
  corr=sum(f[i].bar()*f[(i+1)%3] for i in range(3))
  if c==0:assert corr==3*w**(d%3)*(P.norm()+Q.norm()*w**k)
  elif (2*c+k)%3==0:assert corr==3*w**((c+d+k)%3)*P.bar()*Q
  else:assert (2*c-k)%3==0 and corr==3*w**((c+d)%3)*Q.bar()*P
  n+=1
# Exact finite quadratic-chirp incompatibility of constant chi and both
# relative chirps. Include every linear coefficient as in actual row model.
rows=[(a,b) for a,b in product((1,2),range(3))]
count=0
for A,B,C0,D0 in product(rows,repeat=4):
 chi=tuple((A[i]+B[i]-C0[i]-D0[i])%3 for i in range(2))
 cc=(C0[0]-A[0])%3;dd=(D0[0]-A[0])%3
 if chi==(0,0):
  assert cc==0 or dd==0
  count+=1
# For nonconstant chi, ratio root must be remaining root; that ratio gives
# unique unit target; check both choices theta exactly.
for th in roots[1:]:
 R=-(1-th*th)/(th-th*th)
 assert R.norm()==1 and (1+R*th)==th*th*(1+R)
 assert (1-th).norm()==3 and (th-th*th).norm()==3
# Dependent exact sharp width control: alpha=(0,0,sqrt3/2), beta real
# (1,1,-1/2). All alpha adjacent products zero; beta corr zero and norms sum1.
x=[F(0),F(0),F(3,4)];b=[F(1),F(1),F(-1,2)]
assert all(a+y*y==1 for a,y in zip(x,b))
assert sum(b[i]*b[(i+1)%3] for i in range(3))==0
assert max(x)-min(x)==F(3,4)
print('PASS exact constants;',cnt,'near-root phase panels;',n,'literal interference autocorrelations;',count,'constant-chi incompatible chirp tuples; sharp dependent span 3/4')
