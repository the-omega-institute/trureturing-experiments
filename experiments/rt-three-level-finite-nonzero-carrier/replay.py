from fractions import Fraction as F
d=F(1,10**6); s=d
assert 1-2*s*s>F(99,100)
assert 2-F(199,100)*F(2,9)<F(8,5)
assert 9*s<1
assert F(8,5)+2*d*F(16,25)<F(199,100)
assert 2*F(999,1000)-d*F(9,2)>F(19,10)
assert d+2*s*s+20*d*s*s<2*d
assert F(1,20)-(2*d)**2>F(1,5)**2
assert 2*F(999,1000)-4*d*d>F(19,10)
assert 20*d*s/F(19,10)<F(1,1000)
assert (9+F(1,1000))*s<10*d
assert 10*d+4*d*d+18*F(1,10**11)<F(1,50000)
assert F(1999,2000)**2>F(500,501)
h0=F(21,2)*d
assert d*(1+h0*h0)/2<d
assert 1+d*d+45*F(1,10**12)<1+F(1,50000)
assert 2*500000+1>1/d
# exact rational line-circle intersections fixture: line x=3/5 hits only ±4/5.
for sign in [-1,1]:
 x=F(3,5); y=sign*F(4,5)
 assert x*x+y*y==1
print("PASS exact three-level angle/product, unit duplicate and count constants")
