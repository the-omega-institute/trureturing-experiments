from fractions import Fraction as F
A=F(501,500);d=F(5,114)
h0=(1-1/A+d*(A+A*A))/2
assert h0<F(9,200)
h1=(1-1/A+d*(A+F(9,200)**2))/2
assert h1<F(3,125)
assert F(3,125)/F(999,1000)<F(1,40)
assert F(1,1)/A>F(999,1000)**2
assert 1-1/A<F(2,5)
print("PASS exact general duplicate projection and min-source constants",h0,h1)
