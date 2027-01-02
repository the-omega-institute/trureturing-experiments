# Exact cofactor/Bernstein certificate for every local >=7 angle mark pattern.
import sympy as s
from itertools import permutations,combinations
E=list(combinations(range(4),2));x,u=s.symbols('x u')
def maskmap(m,p):return sum(((m>>i)&1)<<E.index(tuple(sorted(p[j] for j in e))) for i,e in enumerate(E))
types=sorted({min(maskmap(m,p) for p in permutations(range(4))) for m in range(1,64)})
assert types==[1,3,7,11,12,13,15,30,31,63]
minimum=None;count=0;nc=0
for m in types:
 G=2*s.eye(4)
 for i,e in enumerate(E):
  a,b=[j for j in range(4) if j not in e];G[a,b]=G[b,a]=-x if m>>i&1 else -1
 H=G.adjugate()
 for k,(i,j) in enumerate(E):
  if not (m>>k&1):continue
  f=s.Poly(s.expand((H[i,j]**2-s.Rational(361,64)*H[i,i]*H[j,j]).subs(x,1+u/4)),u)
  n=f.degree();cs=list(reversed(f.all_coeffs()))
  b=[sum(cs[j]*s.binomial(k,j)/s.binomial(n,j) for j in range(k+1)) for k in range(n+1)]
  assert min(b)>0
  minimum=min(b) if minimum is None else min(minimum,min(b));count+=1;nc+=len(b)
assert minimum==s.Rational(83655,65536)
assert 8*s.Rational(5,8)**3+4*s.Rational(5,8)**2-4*s.Rational(5,8)-1==s.Rational(1,64)
assert (s.Rational(9,2)+s.Rational(2,9))/2<s.Rational(19,8)
print('PASS',len(types),'marked graph types,',count,'marked slots,',nc,'positive rational Bernstein coefficients, min',minimum)
