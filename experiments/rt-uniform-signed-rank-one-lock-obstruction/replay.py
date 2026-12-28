"""Exact uniform signed rank-one geometric mean locking obstruction controls."""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import prod
rng=Random(2907)

# Exact t/r and integer cap contradiction.  For any rational 0<r<1,
# positive integers A0,B0 and integer C0>=0 satisfying the root equation,
# the actual lower cap bound must already exceed 1.
integer_panels=0;root_hits=0
for den in range(2,41):
 for num in range(1,den):
  r=F(num,den);eps=1-r;a=(1-r)/(1+r);t=2*r*r/(1+r)
  A_gain=(1-a)/t;B_gain=(1+a)/t
  assert A_gain==1/r and B_gain==A_gain*A_gain
  assert 1+a-t==2*eps
  assert (1-a)**2/t-t==2*eps
  assert (1+a)**2/t-t==2*eps*(1+r*r)/(r*r)>4*eps
  # Sweep A and C; derive B exactly when integer.
  for A in range(1,16):
   for C in range(0,16):
    B=(A*r*r+C)/r;integer_panels+=1
    if B.denominator!=1 or B<=0:continue
    B=int(B);root_hits+=1
    delta=A-B+C
    assert delta==eps*((1+r)*A-B)
    lowcap=2*eps*(A+B)+4*eps*C
    assert abs(delta)<lowcap
    if delta==0:
     assert A*r==C
     assert eps*A==A-C>=1
     assert 2*eps*A>=2
    else:assert abs(delta)>=1
    assert lowcap>1

# Any total order compatible with same-sign compulsory opposite-between
# co-support has alternating signs, count on all balanced/nonbalanced patterns.
order_panels=0;possible_orders=0
for m in range(3,13):
 for signs in product((-1,1),repeat=m):
  if len(set(signs))<2:continue
  order_panels+=1
  good=all(any(signs[l]!=signs[i]for l in range(i+1,j))
           for i in range(m)for j in range(i+1,m) if signs[i]==signs[j])
  alternate=all(signs[i]!=signs[i+1]for i in range(m-1))
  assert good==alternate
  possible_orders+=int(good)

# Exact actual all-active positive price locked families; signed balance
# guaranteed by choosing integer branches balancing both parts.
actual=0;routes=0;caps=0
for m in range(3,31):
 for plus in (1,m//2,m-1):
  if not 0<plus<m:continue
  minus=m-plus;k=1
  v=[1]*plus+[-1]*minus;n=[minus]*plus+[plus]*minus;pi=list(map(F,n))
  a=F(1,100*m*m);t=1-2*a
  M=[[1+a*v[i]*v[j]for j in range(m)]for i in range(m)]
  N=[[F(n[i]*n[j])for j in range(m)]for i in range(m)]
  assert sum(x*y for x,y in zip(v,n))==0
  gamma=[F(0)]*m
  for i in range(m):
   for j in range(m):
    assert M[i][j]>t and N[i][j]==n[i]*pi[j]
    gamma[j]+=n[i]*(M[i][j]-t);routes+=1
  assert all(0<g<1 for g in gamma);caps+=m
  assert sum(M[i][j]*N[i][j]for i in range(m)for j in range(m))==sum(map(sum,N))
  assert sum(map(sum,N))==t*sum(map(sum,N))+sum(x*y for x,y in zip(pi,gamma))
  # All normalized columns identical; full support rank1 product.
  assert all(N[i][j]*N[0][0]==N[i][0]*N[0][j]for i in range(m)for j in range(m))
  actual+=1

# Actual positive-price partial support (one opposite pair) in larger
# uniform signed row, absent dest→priced source routes floor.
m=4;k=1;n=[1]*m;pi=[F(1),F(1),F(0),F(0)];v=[1,-1,1,-1];z=[1,1,0,0]
a=F(1,1000);t=1-2*a
C=[[1+a*v[i]*v[j]for j in range(m)]for i in range(m)]
M=[row[:]for row in C]
for i in (2,3):
 for j in (0,1):M[i][j]=t;M[j][i]=C[i][j]**2/t
N=[[F(z[i]*z[j])for j in range(m)]for i in range(m)]
gamma=[sum(M[i][j]-t for i in range(m))for j in range(m)]
assert all(0<g<1 for g in gamma)
for i in range(m):
 for j in range(m):
  assert M[i][j]*M[j][i]==C[i][j]**2 and N[i][j]<=pi[j]
  if M[i][j]>t:assert N[i][j]==pi[j]
assert sum(M[i][j]*N[i][j]for i in range(m)for j in range(m))==sum(map(sum,N))
assert sum(map(sum,N))==t*sum(map(sum,N))+sum(x*y for x,y in zip(pi,gamma))

# One-floor strict price cycle contradiction exact rational products.
cycle_controls=0
for _ in range(1000):
 g=rng.randrange(3,11)
 gains=[1+F(rng.randrange(1,20),10)for i in range(g)]
 # Product of required ratio lower bounds is >1; any actual price
 # cyclic ratio product =1, so at least one route cannot be active.
 W=[F(rng.randrange(1,100),rng.randrange(1,10))for i in range(g)]
 assert prod(W[i]/W[(i+1)%g]for i in range(g))==1<prod(x*x for x in gains)
 assert not all(W[i]/W[(i+1)%g]>=gains[i]**2 for i in range(g))
 cycle_controls+=1
print('integer panels',integer_panels,'exact root hits',root_hits,'sign order panels',order_panels,'alternating',possible_orders)
print('actual full-positive locked networks',actual,'route checks',routes,'positive caps',caps,'partial support max cap',max(gamma))
print('strict price cycle controls',cycle_controls)
print('PASS')
