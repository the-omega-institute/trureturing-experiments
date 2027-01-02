from fractions import Fraction as F
from itertools import product
# trine Gram exact; all signs squared norm 0 or 4
G=[[F(1) if i==j else F(-1,2) for j in range(3)] for i in range(3)]
assert {sum(s[i]*s[j]*G[i][j] for i in range(3) for j in range(3)) for s in product((-1,1),repeat=3)}=={0,4}
delta=[F(1,4),F(-1,4),F(0)]
dot=[F(1,10),F(-1,20),F(-1,20)]
rad=[(a+b)**2+(1-F(1,100))*(1-a*a) for a,b in zip(delta,dot)]
assert rad==[F(1681,1600),F(1629,1600),F(397,400)]
w=[F(41,40),1,F(39,40)]
assert all(a>=b*b for a,b in zip(rad,w)) and any(a>b*b for a,b in zip(rad,w))
assert sum(w)==3
assert F(1,3)-(1+max(map(abs,delta)))/6==F(1,8)
assert F(1,2)+(2+sum(map(abs,delta)))/12==F(17,24)<F(3,4)
print('PASS exact all-sign trine bounds, three radicands, strict support, full positivity')
