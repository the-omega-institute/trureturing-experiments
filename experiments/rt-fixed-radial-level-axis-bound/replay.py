from fractions import Fraction as F
d=F(1,10**6);s=d;A=F(501,500);K=F(3,1000)
assert 20*4*A<100 # (2*sqrt(A)*sqrt(20))²<10²
assert 2-F(199,100)*F(2,9)<F(8,5)
assert F(8,5)+2*d*F(16,25)<F(199,100)
assert A-1+d*A+2*A*s*s+20*d*A*s*s<K
assert 1-s*s-d*A*K>F(998,1000)
assert K/(F(999,1000)+F(998,1000))<F(1,500)
assert F(999,1000)/(d*A)>F(9,2)
assert F(1,20)-F(1,500)**2>F(1,5)**2
assert 2*F(999,1000)-d*A*2*F(1,500)>F(19,10)
assert d*A*20*s/F(19,10)<F(1,1000)
assert 1-20*d>0
assert 2**5*4==128
# Norm fixture: F(s)=s+sqrt(1-s²) has conjugate s−sqrt(1−s²), norm 2s²−1.
# Exact verification at algebraic root s²=1/2 is purely polynomial.
assert 2*F(1,2)-1==0
print("PASS exact fixed-level stable branch, angle and norm degree controls")
