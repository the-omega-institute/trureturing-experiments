import sympy as s
from fractions import Fraction as Q
x,c=s.symbols('x c',real=True)
f=c*c*(1-x)/(x+c*c*(1-x));w=1-x-f
assert s.simplify(s.diff(f,x)+c*c/(c*c+(1-c*c)*x)**2)==0
assert s.simplify(s.diff(f,x,2)-2*c*c*(1-c*c)/(c*c+(1-c*c)*x)**3)==0
assert s.simplify(w-(1-c*c)*x*(1-x)/(x+c*c*(1-x)))==0
assert s.simplify((1-c)/(1+c)-w-(1-c)*(c-(1+c)*x)**2/((1+c)*(x+c*c*(1-x))))==0
assert s.simplify(w/((1-c)/(1+c))-(1+c)**2*x*(1-x)/(x+c*c*(1-x)))==0
assert s.simplify(f.subs(x,s.Rational(1,3))-s.Rational(1,3)-(4*c*c-1)/(3*(1+2*c*c)))==0
panels=0
for i in range(1,30):
 C=Q(i,30);Wmax=(1-C)/(1+C)
 for j in range(1,30):
  X=Q(j,30);Y=C*C*(1-X)/(X+C*C*(1-X))
  if X>Q(1,3) and Y>Q(1,3):
   assert X<Q(2,3) and C>Q(1,2)
   W=1-X-Y;assert W>Wmax/2
   for k in range(21,31):
    D=Q(k,60);assert D>Q(1,3) and D*W>Wmax/6;panels+=1
print('PASS exact convexity, maximum loss, strict threshold and middle-mode loss;',panels,'rational panels')
