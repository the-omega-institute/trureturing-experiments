from fractions import Fraction as F
a=lambda w: w*w-F(2,3)*w**3
z_gap=F(27,50)**2-F(13,25)**2
assert z_gap==F(53,2500)
jensen=F(3,8)*F(6,25)*z_gap*z_gap
assert jensen==F(25281,625000000)>F(1,25000)
assert 4*F(2,25)**2==F(16,625)
transverse=F(1,3)-a(F(12,25))-a(F(23,50))+F(2,625)
assert transverse==F(518,15625)<F(1,30)
assert 27*F(1,30)**2*F(1,3)==F(1,100)
assert F(1,8)-F(1,10)>F(1,25000)
assert 3*F(12,25)>1
area=F(1,2)*F(24,25)*F(1,25)
assert area==F(12,625)
assert area*F(1,25000)==F(48,62500000)
print('PASS exact Jensen, transverse covariance, determinant, multiplicity and unfolding coefficient',jensen,transverse,area)
