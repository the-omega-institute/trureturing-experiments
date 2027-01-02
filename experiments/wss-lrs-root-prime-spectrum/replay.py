from itertools import product
from math import gcd, lcm
from fractions import Fraction as Q
import sympy as S

# Euler derivative identities at torus points: compare directional derivatives
# in formal independent log symbols with ordinary mixed partial vanishing.
X,Y,Z,A,B=S.symbols('X Y Z A B')
polys=[(Y-1)*(Z-1),(Y+1)*(Z+1),
       (Y-1)**2+(Z-1)**3,(X-2)**2+(Y-1)*(Z-1),
       (Y-1)**2/Z,(X-2)+(Y-1)**2]
checks=0
for f in polys:
  deriv=[f]
  for k in range(3):
    u=deriv[-1]
    deriv.append(S.expand(S.diff(u,X)+A*Y*S.diff(u,Y)+B*Z*S.diff(u,Z)))
  for a,y,z in product(range(1,4),[-1,1,2],[-1,1,2]):
    sub={X:a,Y:y,Z:z}
    for m in range(1,5):
      directional=all(S.expand(deriv[i].subs(sub))==0 for i in range(m))
      partial=all(S.diff(f,X,i,Y,j,Z,k).subs(sub)==0
                  for i in range(m) for j in range(m-i) for k in range(m-i-j))
      assert directional==partial
      checks+=1

# Simultaneous phase systems versus independent equation roots.
primes=list(S.primerange(5,200))
phase=0; incompatible=0
for p in primes:
  for bases in product(range(2,min(p,7)),repeat=2):
    for signs in product([1,-1],repeat=2):
      good=[t for t in range(p-1)
             if all(pow(b,t,p)==sg%p for b,sg in zip(bases,signs))]
      separate=all(any(pow(b,t,p)==sg%p for t in range(p-1))
                   for b,sg in zip(bases,signs))
      if not good and separate: incompatible+=1
      # Same local equations as product polynomial with both binomial factors zero.
      assert all((pow(bases[0],t,p)-signs[0])%p==0 and
                 (pow(bases[1],t,p)-signs[1])%p==0 for t in good)
      phase+=1
assert incompatible>0
assert not any(pow(2,t,17)==16 and pow(3,t,17)==16 for t in range(16))
assert any(pow(2,t,5)==4 and pow(3,t,5)==4 for t in range(4))

# Primary component compatibility for multiple simultaneous derivative blocks.
sync=0
for n in range(2,41):
  for M in [2,3,4,6,10,12]:
    Sps=list(S.factorint(M)); a=[1,3]; c=M//2 if M%2==0 else 0
    # additive cyclic exponent form b_i^M=alpha_i^c
    bsets=[[b for b in range(n) if (M*b-c*x)%n==0] for x in a]
    for bs in product(*bsets):
      brute=any(all((x*t-b)%n==0 for x,b in zip(a,bs)) for t in range(n))
      local=True
      for q in Sps:
        qpow=1
        while n%(qpow*q)==0:qpow*=q
        local=local and any(all((x*t-b)%qpow==0 for x,b in zip(a,bs)) for t in range(qpow))
      assert brute==local
      sync+=1
print('PASS',checks,'directional/ordinary multiplicity',phase,'phase panels',incompatible,'separate false positives',sync,'synchronous primary constraints')
