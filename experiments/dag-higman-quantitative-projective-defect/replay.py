#!/usr/bin/env python3
"""Exact integer companion to the fixed-width literal Higman curvature estimate.

No approximate matrix optimization. The actual finite carrier table is copied from
HigmanLiteralCarrier.lean (SHA256 31c376d945c9f167887bd74f5959f82931165dc59224a3e6eea120a14f6706ea).
The proof's spectral, norm, and move-error inequalities are analytic.
"""
from math import gcd, lcm
from itertools import product
from functools import lru_cache

BASE = [
 [0,1,2,0,3,4,0,2,1,0,4,3,0,1,2],
 [0,1,2,0,5,6,0,2,1,0,6,5,0,6,5],
 [0,5,6,0,7,8,0,6,5,0,8,7,0,8,7],
 [0,7,8,0,9,10,0,8,7,0,10,9,0,10,9],
 [0,9,10,0,1,2,0,10,9,0,2,1,0,2,1],
 [0,3,4,0,11,12,0,4,3,0,12,11,0,12,11],
 [0,11,12,0,13,14,0,12,11,0,14,13,0,14,13],
 [0,13,14,0,15,16,0,14,13,0,16,15,0,16,15],
 [0,15,16,0,3,4,0,16,15,0,4,3,0,4,3],
]
LENGTH = [12] + [15]*8
LOC = [(0,0),(0,3),(1,3),(2,3),(3,3),(5,3),(6,3),(7,3)]
WORDS = [(0,1),(0,2),(2,3),(3,4),(4,0),(1,5),(5,6),(6,7),(7,1)]
def p(r,n): return BASE[r][n % LENGTH[r]]
def q(r,n): return 17+16*r+n%LENGTH[r]
def cap(r): return 32+16*r
def apex(r,n,k): return 200+(15*r+n)*3+k
def oriented_step(r,n): return (p(r,n),p(r,n+1))
def generator(g):
 r,n=LOC[g]
 return [oriented_step(r,n+i) for i in range(3)]
def reverse_word(w): return [(b,a) for a,b in w[::-1]]

def exponent(a,S,T):
 return int({a}=={0} and set(S)=={0,1} and set(T)=={0,1,17})
def local_exponent(a,b,c):
 T={a,b,c}
 return (exponent(a,{a,b},T)-exponent(b,{a,b},T)
        +exponent(b,{b,c},T)-exponent(c,{b,c},T)
        -exponent(a,{a,c},T)+exponent(c,{a,c},T))
def step_exponent(r,n):
 a,b,u,v,c=p(r,n),p(r,n+1),q(r,n),q(r,n+1),cap(r)
 return -local_exponent(a,u,b)-local_exponent(u,v,b)-local_exponent(u,c,v)

tetras=set()
for r,n in product(range(9),range(15)):
 a,b,u,v,c=p(r,n),p(r,n+1),q(r,n),q(r,n+1),cap(r)
 assert len({a,b,u,v,c})==5
 for k,T in enumerate([{a,u,b},{u,v,b},{u,c,v}]):
  assert len(T)==3 and all(x<200 for x in T)
  A=apex(r,n,k)
  assert A>=200 and A not in T and A<1024
  S=frozenset(T|{A});assert len(S)==4 and S not in tetras;tetras.add(S)
assert len(tetras)==405
exponents=[]
tri_costs=[]
for r,(a,b) in enumerate(WORDS):
 w=generator(a);v=generator(b)
 expected=w+v+reverse_word(w)+reverse_word(v)*(1 if r==0 else 2)
 assert [oriented_step(r,n) for n in range(LENGTH[r])]==expected
 local=[step_exponent(r,n) for n in range(LENGTH[r])]
 assert local==([1]+[0]*11 if r==0 else [0]*15)
 exponents.append(sum(local));tri_costs.append(3*6*LENGTH[r])
assert exponents==[1]+[0]*8 and tri_costs==[216]+[270]*8
print("PASS 405 actual tetra flaps; 9 relator words; exact phase exponents",exponents,"face-move upper counts",tri_costs)

@lru_cache(None)
def partitions(n,k=1):
 if n==0:return ((),)
 return tuple((a,)+t for a in range(k,n+1) for t in partitions(n-a,a))
def cycle_exponents(r):
 return {lcm(*(2**a-1 for a in P)) for P in partitions(r)}
def common_exponents(r):
 S=cycle_exponents(r)
 T={1}
 for _ in range(4):T={lcm(x,y) for x in T for y in S}
 return T

def divprimes(n):
 out=set();p=2
 while p*p<=n:
  if n%p==0:
   out.add(p)
   while n%p==0:n//=p
  p+=1
 if n>1:out.add(n)
 return out

def bounded_descent(r,Q,primes):
 assert Q%2==1 and Q<2**(4*r)
 K=r*Q;A=K;steps=0;small_steps=0;Q0=Q
 while Q>1:
  assert K>=Q and A>=Q
  e=pow(2,Q,Q)
  E=e-1
  assert 1<=E<Q
  p0=min(p for p in primes if Q%p==0)
  d=gcd(Q,E)
  assert E%p0!=0 and Q%d==0 and Q//p0>=d and d<Q
  v=pow(E//d,-1,Q//d);u=(d-v*E)//Q
  assert u*Q+v*E==d and abs(u)<=E//d and abs(v)<=Q//d
  B=Q*(Q-1)+(Q+2)*A
  newA=max(d,abs(u)*A+abs(v)*B)
  assert newA<=3*Q*Q*A
  if Q<=500:
   ee=1;err=0
   for t in range(Q):
    k,ee2=divmod(2*ee,Q)
    assert k in (0,1)
    err+=ee+k*A
    ee=ee2
    assert err<=(t+1)*(Q-1+A)
    small_steps+=1
   assert ee==e and err+2*A<=B
  K=3*Q*Q*K
  A=newA;Q=d;steps+=1
  assert A<=K
 assert 3**steps<=Q0
 # ceil(32*r^2/3) + 12*r, using integer arithmetic.
 Kstar=r*2**((32*r*r+2)//3+12*r)
 assert K<=Kstar
 return K,A,steps,small_steps

total=descents=small_steps=0
for r in range(1,17):
 S=cycle_exponents(r);T=common_exponents(r)
 primes=set().union(*(divprimes(2**m-1) for m in range(1,r+1)))
 maxK=maxA=maxSteps=0
 for Q in T:
  K,A,n,u=bounded_descent(r,Q,primes)
  maxK=max(maxK,K);maxA=max(maxA,A);maxSteps=max(maxSteps,n)
  total+=1;descents+=n;small_steps+=u
 print(f"r={r:2} individual={len(S):4} common={len(T):6} descent={maxSteps} worstKbits={maxK.bit_length()} adaptiveKbits={maxA.bit_length()}")
 if r==2:
  assert T=={1,3} and maxA==36
assert 3**2>2**3
# At r=2, z=-1, adaptive K<=36 gives sqrt(2)/19440 > 1/14000,
# and this is below c/432=1/216.
assert 2*14000**2>19440**2
assert 2*216**2<19440**2
# Thom finite projective subgroup branch, z=-1: min is 1/8640.
assert 216<8640 and 2*8640**2>2160**2
print("PASS common exponent cases",total,"gcd descents",descents,"modular induction steps",small_steps)
