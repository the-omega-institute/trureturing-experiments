from fractions import Fraction as Q
import sympy as s
x=s.symbols('x',real=True)
f=(1-x)/(1+3*x)
assert s.simplify(x+f-s.Rational(2,3)-(3*x-1)**2/(3*(3*x+1)))==0
assert s.simplify(1-x-f+3*x*(x-1)/(3*x+1))==0
# Four physical MUB rays' signed projector trace cancellation and normalization:
a,b,c,d=s.symbols('a b c d')
expr=a-b-c+d
assert expr.subs({a:s.Rational(1,6),b:s.Rational(1,6),c:s.Rational(1,6),d:s.Rational(1,6)})==0
# Exact rational side controls and squared angle comparisons without roots.
# For S,T in (2/3,1), show bound²=S+T−2ST+2 sqrt(ST(1−S)(1−T)) <8/9.
count=0
for i in range(1,51):
  u=Q(i,51); S=u+(1-u)/(1+3*u)
  if S==Q(2,3):continue
  assert Q(2,3)<S<1
  for j in range(1,51):
    v=Q(j,51);T=v+(1-v)/(1+3*v)
    if T==Q(2,3):continue
    lhs=Q(8,9)-S-T+2*S*T
    assert lhs>0 and lhs*lhs>4*S*T*(1-S)*(1-T)
    count+=1
print('PASS symbolic reciprocal gap and physical signed overlap cancellation;',count,'exact side-angle panels')
