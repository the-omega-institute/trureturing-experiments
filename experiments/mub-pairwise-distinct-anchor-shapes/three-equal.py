import sympy as s
from itertools import product,permutations
m,v,mu,t,K,L=s.symbols('m v mu t K L');k=2*m-1
A=m**4-m*m*v+4*m*mu-v*v/12;B=(1-m)**4-(1-m)**2*v-4*(1-m)*mu-v*v/12
assert s.expand(B-k*k-A-(k*(v-2*m*m)-4*mu))==0
assert s.cancel(((B-k*k-A)/v).subs({v:m*m/t**2,mu:K*m**3/t**3})-(k*(1-2*t*t)-4*K*m/t))==0
assert s.expand((t**4-t*t+4*t*K-s.Rational(1,12)).subs(K,t*(1-2*t*t)/2)+3*(t*t-s.Rational(1,6))**2)==0
assert s.simplify(s.Rational(1,2)-27*(1/(3*s.sqrt(6)))**2)==0
# paired means, cube real sum symmetry under swap b,d (a=c).
a,b,c,d=s.symbols('a b c d');RA,RB,RC,RD=s.symbols('RA RB RC RD')
kb=b+c-a-d;kc=a+b-c-d
assert s.expand((kb-kc).subs(c,a))==0
assert s.expand((kb+kc).subs(d,b))==0
assert s.expand((RC+RB).subs({RB:RD,RD:RB},simultaneous=True).subs(RC,RA)-(RA+RD))==0
# Three nonminimal skew signs always have an equal pair.
for eps in product((-1,1),repeat=3):
 assert any(eps[i]==eps[j] for i in range(3) for j in range(i))
print('Exact two-equal-face scalar inverse and exceptional discriminant contradiction PASS')
