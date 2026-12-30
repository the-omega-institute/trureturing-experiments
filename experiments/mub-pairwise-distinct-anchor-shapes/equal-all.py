import sympy as s
from itertools import product,permutations
a,b,c,d,m,v,u=s.symbols('a b c d m v u');ka=a+c-b-d;kb=b+c-a-d;kc=a+b-c-d
assert s.expand(kb**2-kc**2+4*(a-c)*(b-d))==0
assert s.expand((ka**2-kb**2).subs(c,a)-4*(a-b)*(a-d))==0
assert s.expand((ka**2-kb**2).subs(d,b)-4*(a-b)*(c-b))==0
A=m**4-m*m*v+4*m*u-v*v/12;B=(1-m)**4-(1-m)**2*v-4*(1-m)*u-v*v/12;k=2*m-1
assert s.expand(B-k*k-A-(k*(v-2*m*m)-4*u))==0
assert s.expand((A-B).subs(m,s.Rational(1,2)))==4*u
# Frequency classes mod overall conjugation; even flips act transitively.
F=[(1,-1,1),(1,-1,-1),(-1,-1,1),(-1,-1,-1)]
norm=lambda x:x if x[1]==-1 else tuple(-v for v in x)
flips=[x for x in product((-1,1),repeat=3) if x[0]*x[1]*x[2]==1]
assert all({norm(tuple(a*b for a,b in zip(f,p))) for f in flips}==set(F) for p in F)
# For any assignment of four skew signs, a transposition preserves all ε_i
# and thus every face sign-product and individual sign assignment.
for eps in product((-1,1),repeat=4):
 assert any(all(eps[p[i]]==eps[i] for i in range(4)) for p in permutations(range(4)) if sum(p[i]!=i for i in range(4))==2)
print('Exact modulus factor, Heron identity, four exceptional positions and skew-sign symmetry PASS')
