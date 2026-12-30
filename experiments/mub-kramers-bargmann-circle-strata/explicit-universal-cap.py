from fractions import Fraction as F
T=10**10
e=F(1,200000)
assert F(1,4*T)==e*e
assert F(1,T)<F(1,100)
assert 3+2*F(7,4)*F(2,100)+3*F(1,10000)<F(31,10)
Q=F(13,20)**4+2*F(31,10)*F(13,20)**2-3*F(9999,10000)**2
assert Q<0
assert F(1,10)+e<F(8,25)**2
assert 4*e+F(16,25)<F(13,20)
assert F(1,4)**2<F(1,10)
delta=30*e
assert 2*delta<F(1,8)
assert F(3,2)**2<3
assert 4*e+4*delta<125*e
assert 2*1000*e<F(13,40)
assert F(2,3)**2<F(3,4)
assert 3*F(1,10)**2*F(2,3)==F(1,50)
assert 3000*e==F(3,200)<F(1,50)
print('PASS exact universal T',T,'remaining mass quartic',Q)
