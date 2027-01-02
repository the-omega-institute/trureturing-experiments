from fractions import Fraction as F

# Exact qutrit threshold comparisons and Haar maximum integral.
eta=F(21,50)
assert eta>F(5,12)
assert 3*(1-eta)**2>1
score=(1+2*eta)/3
lhs=3*F(1,3)-3*F(1,6)+F(1,9)
assert lhs==F(11,18) and score-lhs==F(1,450)

# Rational diagonal witness controls for the exact bias formulas.
# These special-case arithmetic checks are not the general operator proof.
from itertools import product
panels=0
for d,m in product(range(2,6),range(1,5)):
 for seed in range(1,31):
  H=[[F(((seed+3*y+5*j)%11)-5,7) for j in range(d)] for y in range(m)]
  if not any(any(h) for h in H):continue
  C=[F(((seed+2*j)%5)+2,3) for j in range(d)]
  # Both F0,F1 positive, with total sum per coordinate C'.
  F0=[[(F(2)+x)/2 for x in h] for h in H]
  F1=[[(F(2)-x)/2 for x in h] for h in H]
  C=[sum(F0[y][j]+F1[y][j] for y in range(m)) for j in range(d)]
  L=max(sum(max(F0[y][j],F1[y][j]) for y in range(m)) for j in range(d))
  H2=H+[C]
  D=[ [s*x for x in h] for h in H2 for s in (1,-1)]
  assert all(sum(row[j] for row in D)==0 for j in range(d))
  N=len(D);delta=F(1,N*(2*m+2))
  M0=[[F(1,N)+delta*x/2 for x in row] for row in D]
  M1=[[F(1,N)-delta*x/2 for x in row] for row in D]
  for M in [M0,M1]:
   assert all(x>=0 for row in M for x in row)
   assert all(sum(row[j] for row in M)==1 for j in range(d))
  den=max(sum(abs(row[j]) for row in H2) for j in range(d))
  assert den==2*L
  direct=max(sum(max(M0[i][j],M1[i][j]) for i in range(N))/2 for j in range(d))
  assert direct==F(1,2)+delta*L
  panels+=1
print('PASS exact qutrit visibility gap 1/450, binary diagonal probability panels',panels)
