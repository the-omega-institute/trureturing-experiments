from fractions import Fraction as F
d=F(5,114)
assert F(12,7)-d*F(3,7)>F(5,3)
assert F(109,114)*F(71,40)>F(5,3)
for l,S,v in [(F(1,5),F(1,2),F(44657,27075)),(F(1,25),F(1,5),F(5345351,3384375)),(F(1,32),F(1,25),F(648559226,423046875)),(F(1,35),F(1,32),F(182994707,110899200))]:
 q=d/l+2*S+F(18,25)*(d*d/l+4*d*S+4*S**3)
 assert q==v<F(5,3)
A=1/((1-d)*(1-2*F(1,35)**2))
assert A==F(139650,133307)<F(21,20)
assert F(1,35)*F(41,20)+F(1,20)*F(1,35)**2<F(1,2)
D=F(3,5)*(d+2*F(1,35)**2)
assert 2*F(21,20)*D*D==F(121081827,77389375000)<F(1,500)
print("PASS exact angular bootstrap four cutoffs, maximum mixed expansion and reciprocal floor final bound")
