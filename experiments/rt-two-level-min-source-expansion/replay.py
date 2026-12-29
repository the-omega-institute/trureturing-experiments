from fractions import Fraction as F
assert F(3,5)+F(5,3)-2==F(4,15)
assert F(2,1)-F(4,5)==F(6,5)
assert F(2)+F(6,5)==F(16,5)
assert F(16,5)*6+F(8,5)+2==F(114,5)
assert 1-F(5,114)==F(109,114)
assert F(11,10)+F(5,109)*F(121,400)<F(13,10)
assert F(1,2)+F(5,109)*F(1,16)<1
assert F(2,3)+F(5,114)*F(25,9)/4<F(7,10)
assert F(7,10)/(F(12,7)-F(5,114)*F(5,3))<F(3,7)
assert 1-F(3,7)**2>F(9,10)**2
assert F(5,114)*F(16,9)/(F(12,7)-F(5,114)*F(6,7))<F(1,20)
assert F(109,114)*F(71,40)>1
print("PASS exact min-source cap, outer-support and angular expansion controls")
