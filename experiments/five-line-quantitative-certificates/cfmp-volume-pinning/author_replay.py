from fractions import Fraction as F
from itertools import permutations,product
from random import Random
from math import prod
R=Random(291784)
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
pairs=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),(1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[(a,3,4,b,8,9) for a,b in pairs]
other=[r for r in rows if r[0]!=0]
assert len(other)==12 and set(sum((list(r) for r in other),[]))==set(range(1,10))
def det(A):
 return sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))*prod(A[i][p[i]] for i in range(4)) for p in permutations(range(4)))
def actual(x):
 return det([[F(1) if i==j else -x[E.index(tuple(sorted((i,j))))] for j in range(4)] for i in range(4)])
def coefficients(a,b,o,c,d):
 return o*o-1, -2*(a*d+b*c+o*(a*c+b*d)), 1-sum(x*x for x in (a,b,o,c,d))-2*(a*b*o+c*d*o)+(a*c-b*d)**2
def lower(r):return F(5,4)*r*r-F(175,2)*r-F(375,4)
assert lower(72)==F(345,4)
for _ in range(1000):
 r=F(R.randrange(720,2500),10)
 a,b,o,c,d=[F(R.randrange(15,26),10) for i in range(5)]
 A,B,C=coefficients(a,b,o,c,d)
 assert A>=F(5,4) and B>=-F(175,2) and C>=-F(375,4)
 assert lower(r)-lower(72)==(r-72)*(F(5,4)*(r+72)-F(175,2))>=0
 assert actual([r,a,b,o,c,d])==A*r*r+B*r+C>=lower(r)>0
# Exact corners in five pinned cosh coordinates.
for a,b,o,c,d in product([F(3,2),F(5,2)],repeat=5):
 A,B,C=coefficients(a,b,o,c,d)
 assert A>=F(5,4) and B>=-F(175,2) and C>=-F(375,4)
 assert actual([F(72),a,b,o,c,d])>=F(345,4)
print('pinned-neighborhood exact positive determinant',1000,'and 32 corners')
for r in [F(2),F(16),F(169,10),F(17),F(171,10),F(18),F(72)]:
 assert actual([r,F(2),F(2),F(2),F(2),F(2)])==(1+r)*3*(r-17)
def raw(r,a,b,o,c,d):
 return a*b+c*d+r*(a*c+b*d)-(r*r-1)*o,r*r+a*a+d*d+2*r*a*d-1,r*r+b*b+c*c+2*r*b*c-1
assert raw(*([F(2)]*6))==(18,27,27)
assert raw(F(17),F(2),F(2),F(2),F(2),F(2))==(-432,432,432)
assert raw(F(2),F(2),F(2),F(17),F(2),F(2))==(-27,27,27)
print('literal unmarked all-nine coverage, regular and threshold17 raw cosine',7)
