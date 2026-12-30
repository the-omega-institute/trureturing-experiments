import sympy as s
from itertools import product,permutations
m,v,u,k=s.symbols('m v u k',real=True)
A=m**4-m*m*v+4*m*u-v*v/12;B=(1-m)**4-(1-m)**2*v-4*(1-m)*u-v*v/12
S1=3*m;S2=3*m*m-v/2;S3=m**3-m*v/2+u
assert s.expand((4*S1*S3-S2*S2)/3-A)==0
assert s.expand(A.subs({m:1-m,u:-u},simultaneous=True)-B)==0
summ=s.expand(3*(-(2*m-1)**2+2*v/3+A+B))
assert s.expand(summ.subs(m,(k+1)/2)-(3*(1-k*k)**2/8+(1-3*k*k)*v/2+12*k*u-v*v/2))==0
AA=A.subs(u,0);BB=B.subs(u,0)
assert s.expand(((2*m-1)**2-AA-BB)**2-4*AA*BB-4*v*v*(2*m-1)**2/3)==0
D=A.subs({m:s.Rational(1,2),u:0})
assert s.expand(D-(s.Rational(1,16)-v/4-v*v/12))==0
assert s.simplify(D.subs(v,(2*s.sqrt(3)-3)/2))==0
assert s.simplify(1+6*D/v-(3/(8*v)-s.Rational(1,2)-v/2))==0
# Every sign pattern on the 3 edges among equal-spaced anchors admits a vertex transposition.
edges=[(0,1),(0,2),(1,2)]
for signs in product([-1,1],repeat=3):
 d=dict(zip(edges,signs))
 assert any(all(d[tuple(sorted((p[i],p[j])))]==d[i,j] for i,j in edges) for p in permutations(range(3)) if sum(p[i]!=i for i in range(3))==2)
print('Exact Heron moment, global shape closure, two-anchor factor, universal root and moment symmetry PASS')
