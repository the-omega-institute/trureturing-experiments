import sympy as s
from fractions import Fraction as Q
from itertools import combinations
t=s.symbols('t',positive=True)
A=t**4; B=t; C=1+t**(-4)
G=s.Matrix([[1,-A,-B,-B],[-A,1,-B,-B],[-B,-B,1,-C],[-B,-B,-C,1]])
D=(A-1)*(C-1)-4*B**2
def eq(a,b): assert s.simplify(a-b)==0
eq(G.det(),(1+A)*(1+C)*D)
eq((s.ones(1,4)*G.inv()*s.ones(4,1))[0],2*(2-A-C+4*B)/D)
K=G.adjugate()
# length Gram cofactor angle convention complementary indices; squared for cross
phiA=(2*B**2-(A-1)*C)/(A-1+2*B**2)
phiC=(2*B**2-(C-1)*A)/(C-1+2*B**2)
phiB2=B**2*(A+1)*(C+1)/((A-1+2*B**2)*(C-1+2*B**2))
eq(K[2,3]**2/(K[2,2]*K[3,3]),phiA**2)
eq(K[0,1]**2/(K[0,0]*K[1,1]),phiC**2)
eq(K[0,2]**2/(K[0,0]*K[2,2]),phiB2)
assert s.limit(phiA,t,s.oo)==-1
assert s.limit(phiC,t,s.oo)==1
assert s.limit(phiB2,t,s.oo)==1
for n in range(2,101):
 assert D.subs(t,n)<0
 assert (2-A-C+4*B).subs(t,n)<0
# exact principal angle minors (with trig identities)
d=s.symbols('d',real=True)
a=s.pi-4*d
Gangle=s.Matrix([[1,-s.cos(d),-s.cos(d),-s.cos(d)],[-s.cos(d),1,-s.cos(d),-s.cos(d)],[-s.cos(d),-s.cos(d),1,-s.cos(a)],[-s.cos(d),-s.cos(d),-s.cos(a),1]])
KA=Gangle.adjugate()
assert s.trigsimp(KA[0,0]+4*s.sin(d)*s.sin(3*d)*s.sin(2*d)**2,method='fu')==0
assert s.trigsimp(KA[2,2]+4*s.cos(3*d/2)*s.cos(d/2)**3,method='fu')==0
assert Q(243,50000)<Q(1,24)
assert Q(9,2)*Q(1,10000)*(2+48+4)==Q(243,10000)
print('PASS exact determinant, cofactor-angle limits, spacelike equal-distance sign, 99 rational controls, principal cofactor factors, strict ratio constants')

