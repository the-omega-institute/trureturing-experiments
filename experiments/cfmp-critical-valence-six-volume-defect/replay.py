from fractions import Fraction as Q
from itertools import product
from math import comb
import sympy as s
a,b,p,q=s.symbols('a b p q')
W=s.Matrix([[1,-q,-p,-b],[-q,1,-b,-b],[-p,-b,1,-a],[-b,-b,-a,1]])
Delta=s.expand(-W.det())
assert s.expand(Delta.subs(b,1)-(1+a)*(1+q)*(1+a+2*p+(1-a)*q))==0
x,y,z=s.symbols('x y z')
H=s.Poly(s.expand((s.Rational(4,5)*Delta.subs(b,1)-Delta.subs(b,s.Rational(17,20))).subs({
    a:s.Rational(1,2)+s.Rational(7,20)*x,
    p:s.Rational(1,2)+s.Rational(7,20)*y,
    q:s.Rational(1,2)+s.Rational(7,20)*z})),x,y,z)
deg=H.degree_list()
coeff=[]
for I in product(*(range(d+1) for d in deg)):
    coeff.append(sum(v*s.prod(s.Rational(comb(i,k),comb(d,k))
                 for i,k,d in zip(I,K,deg))
                 for K,v in H.terms() if all(k<=i for k,i in zip(K,I))))
assert min(coeff)==s.Rational(1887,8000)>0 and len(coeff)==27
def gsq(a): return 4*a**3/((1+a)**4*(1+4*a-a*a))
assert gsq(Q(1,2))>Q(189,1000)**2
assert gsq(Q(31,50))>Q(21,100)**2
assert gsq(Q(1,2))*Q(5,4)>Q(21,100)**2
assert Q(1,6)<Q(409,1000)**2
assert Q(1414,1000)**2<2
assert Q(1575,1000)**2>4*Q(31,50)
assert Q(1843,1000)**2<4*Q(17,20)
assert Q(268,1000)>max(Q(161,1000),Q(157,1000))
assert Q(2*161*157,586**2)<Q(3,20)
assert Q(21,100)-Q(3,20)*(Q(21,100)-Q(189,1000))>Q(206,1000)
assert Q(206,1000)-Q(3,1000)==Q(203,1000)
assert Q(409,1000)-Q(3,1000)==2*Q(203,1000)
assert Q(3,4000)/8>Q(1,12000)
# Independent edge incidence defect identity.
r=s.symbols('r:6')
opp=[(0,5),(1,4),(2,3)]
allpairs=[(i,j) for i in range(6) for j in range(i+1,6)]
adj=[ij for ij in allpairs if ij not in opp]
Ua=sum((r[i]-r[j])**2 for i,j in adj)
Uo=sum((r[i]-r[j])**2 for i,j in opp)
ts=[r[i]+r[j] for i,j in opp]
D=sum((ts[i]-ts[j])**2 for i in range(3) for j in range(i+1,3))+Uo
assert s.expand(Ua-Uo-D)==0
print('PASS: 27 exact Bernstein coefficients, min',min(coeff),
      '; rational Hessian/area constants, six-slot polynomial identity')
