#!/usr/bin/env python3
import sympy as S
from functools import lru_cache
from itertools import product,permutations
from collections import defaultdict
a,b,c,u,v=S.symbols('a b c u v',real=True)
# generator order A,C,B; pair scalar Gram a=AC,b=AB,c=CB
G=S.Matrix([[1,a,b],[a,1,c],[b,c,1]])
@lru_cache(None)
def red(w):
 for i in range(len(w)-1):
  x,y=w[i:i+2]
  if x==y:return red(w[:i]+w[i+2:])
  if x>y:
   A=red(w[:i]+(y,x)+w[i+2:]);B=red(w[:i]+w[i+2:])
   return add(scale(A,-1),scale(B,2*G[x,y]))
 return {w:S.Integer(1)}
def add(A,B,z=1):
 out=defaultdict(lambda:S.Integer(0),A)
 for w,x in B.items():out[w]+=z*x
 return {w:S.expand(x)for w,x in out.items()if S.expand(x)!=0}
def scale(A,z):return {w:S.expand(z*x)for w,x in A.items()if S.expand(z*x)!=0}
def mul(A,B):
 out={}
 for w,x in A.items():
  for z,y in B.items():out=add(out,scale(red(w+z),x*y))
 return out
def star(A):
 out={}
 for w,x in A.items():out=add(out,scale(red(w[::-1]),S.conjugate(x)))
 return out
def re(A):return scale(add(A,star(A)),S.Rational(1,2))
I={():S.Integer(1)};A={(0,):1};C={(1,):1};B={(2,):1}
omega=scale(add(mul(mul(A,C),B),mul(mul(B,C),A),-1),S.Rational(1,2))
assert omega==add(add(add(mul(mul(A,C),B),scale(B,-a)),scale(C,b)),scale(A,-c))
alt={}
for p in permutations(range(3)):
 sign=(-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3));alt=add(alt,scale(red(p),S.Rational(sign,6)))
assert alt==omega
assert mul(omega,omega)==scale(I,-G.det())
print('exact alternating exterior product and determinant square PASS')
J=lambda X: add(scale(I,u),scale(X,S.I*v))
U,V,W=J(A),J(B),J(C)
cyc=add(add(re(mul(U,W)),re(mul(V,star(W)))),re(mul(star(U),V)))
assert cyc==scale(I,3*u*u+v*v*(b+c-a))
tri=re(mul(mul(U,W),star(V)))
assert tri==add(scale(I,u**3+u*v*v*(b+c-a)),scale(omega,S.I*v**3))
print('literal grouped fourth and remaining triangle normalization PASS')
# Exact phase gauge in mod 97 exponent representation, all distinct settings.
checks=0
for k in range(4,8):
 for n in range(2,7):
  V=[(i,j)for i in range(k)for j in range(n)]
  # every flat triangular U(1) cocycle on the complete multipartite complex
  # has this edge realization; test the algorithm independently on literal data.
  phase={p:(p[0]**3+23*p[1]+7*p[0]*p[1])%97 for p in V}
  E={(p,q):(phase[q]-phase[p])%97 for p,q in product(V,repeat=2)if p[0]!=q[0]}
  def gauge(p,g):
   for q in V:
    if q[0]==p[0]:continue
    E[p,q]=(E[p,q]-g)%97;E[q,p]=(E[q,p]+g)%97
  P0=(0,0);Q0=(1,0)
  for q in V:
   if q[0]!=0:gauge(q,-E[P0,q])
  for p in V:
   if p[0]==0 and p!=P0:gauge(p,E[p,Q0])
  assert all(z==0 for z in E.values());checks+=len(E)
print('explicit multipartite phase normalization exact controls',checks)
