from fractions import Fraction as F
from itertools import product, permutations
from random import Random
from math import prod
rng=Random(281608)
checks=dict(profiles=0,pass_profiles=0,fail_profiles=0,cycle_gates=0,dense_gates=0,coeff_maps=0,gradient=0,dense_fail=0)
def gate(r,K,x):return sum(r[i]*x[i]/sum(K[i][j]*x[j] for j in range(len(r))) for i in range(len(r)))
def cycle(r,q):
 n=len(r);return [[1-q/r[i] if i==j else q/r[i] if j==(i+1)%n else F(0) for j in range(n)] for i in range(n)]
def uniform(r,q):
 n=len(r);return [[1-q/r[i] if i==j else q/((n-1)*r[i]) for j in range(n)]for i in range(n)]
def diag(r,q):
 a=[1-q/u for u in r];w=[u/v for u,v in zip(r,a)];return a,w
def mix(A,B,e):return [[(1-e)*a+e*b for a,b in zip(ra,rb)] for ra,rb in zip(A,B)]
for n in range(2,8):
 for _ in range(120):
  v=[rng.randrange(1,30) for j in range(n)];r=[F(a,sum(v)) for a in v];q=min(r)*F(rng.randrange(1,100),100)
  a,w=diag(r,q);test=sum(w)-min(w)<=1;C=cycle(r,q);U=uniform(r,q);checks['profiles']+=1
  # Exact coefficient sum and logarithmic directional gradient via all choices for n<=4
  if n<=4:
   z=list(range(n));P=mix(C,U,F(2,7));S=G=F(0)
   for f in product(range(n),repeat=n):
    c=prod(P[i][f[i]] for i in range(n))*(1-sum(w[i] for i in range(n) if f[i]==i))
    S+=c;G+=c*sum(z[f[i]]-z[i] for i in range(n))
    if test and any(f[i]!=i for i in range(n)):assert c>=0
    checks['coeff_maps']+=1
   assert S==G==0;checks['gradient']+=2
  if test:
   checks['pass_profiles']+=1
   for _ in range(20):
    x=[F(rng.randrange(1,30),rng.randrange(1,30)) for j in range(n)]
    assert gate(r,C,x)<=1;checks['cycle_gates']+=1
    P=mix(C,U,F(rng.randrange(1,100),100));assert gate(r,P,x)<=1;checks['dense_gates']+=1
  else:
   checks['fail_profiles']+=1
   k=w.index(min(w));e=F(1,2)
   # rational x_{k+1}= e^{-(n-1)} x_k, all other ratios e
   while True:
    x=[F(0)]*n;x[(k+1)%n]=F(1)
    for j in range(1,n):x[(k+1+j)%n]=e*x[(k+j)%n]
    if gate(r,C,x)>1:break
    e/=2
   checks['cycle_gates']+=1
   d=F(1,2)
   while gate(r,mix(C,U,d),x)<=1:d/=2
   P=mix(C,U,d);assert all(p>0 for row in P for p in row);assert gate(r,P,x)>1;checks['dense_fail']+=1
r=[F(i,10) for i in (1,2,3,4)]
for q,ok in [(F(29719825,10**9),True),(F(29719826,10**9),False)]:
 _,w=diag(r,q);assert (sum(w)-min(w)<=1)==ok
print(checks)
