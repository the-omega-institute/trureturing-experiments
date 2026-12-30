from fractions import Fraction as F
assert F(173,100)**2 < 3 < F(7,4)**2
assert (3+2*F(941,1000))*F(1,80)>F(59,1000)
assert F(1,3)*F(1,80)==F(1,240)
assert 3+2*F(7,4)*(F(1,3)+F(1,80))+3*F(1,240)<F(169,40)
assert 3+2*F(173,100)*3==F(669,50)
x=F(581,1000); y=F(67,200)
q=x**4+2*F(169,40)*x*x-3*F(239,240)**2
assert q<0
assert 2*F(669,50)*y*y>3
assert x-y==F(123,500)
assert (x-y)**2>F(3,50)
assert F(97,100)**2<F(941,1000)
print('PASS stronger projection chamber, exact small-root quartic', q)
