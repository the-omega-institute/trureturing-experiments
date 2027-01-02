from itertools import product
from math import gcd
from random import Random
R=Random(20270102)
def vp(n,p):
 assert n
 k=0
 while n%p==0:n//=p;k+=1
 return k
def angular(n,p,K):return n//p**vp(n,p)%p**K
def cells(p,N,m,A):
 q=p**K
 av=vp(A,p)
 au=angular(A,p,K)
 us={au*pow(u,m,q)%q for u in range(q) if u%p}
 return {(v,u) for v in range(av,N,m) for u in us}
def realize(p,N,cs):
 mod=p**N; q=p**K; o={0}
 for v,u in cs:
  if v>=N:continue
  h=p**min(K,N-v)
  o.update(p**v*x for x in range(u%h,p**(N-v),h))
 return o
def addtable(p,N,L,M):
 q=p**K
 t=set(L)|set(M)
 for (v,u),(w,z) in product(L,M):
  if v<w:
   t.add((v,u if w-v>=K else (u+p**(w-v)*z)%q))
  elif w<v:
   t.add((w,z if v-w>=K else (z+p**(v-w)*u)%q))
  elif (u+z)%q==0:
   t.update((r,y) for r in range(v+K,N) for y in range(q) if y%p)
  else:
   ell=vp((u+z)%q,p); h=p**(K-ell)
   t.update((v+ell,y) for y in range((u+z)//p**ell%h,q,h))
 return t
tab=pair=roots=0
for p,N,d in [(2,8,4),(3,5,3),(5,3,4),(7,3,4)]:
 K=1+2*max(vp(m,p) for m in range(1,d+1))
 mod=p**N
 for m,n in product(range(1,d+1),repeat=2):
  P={pow(x,m,mod) for x in range(mod)}
  Q={pow(x,n,mod) for x in range(mod)}
  for A,B in [(1,1),(p,2*p),(p**2,1),(1,-p),(3,5)]:
   L,M=cells(p,N,m,A),cells(p,N,n,B)
   assert realize(p,N,L)=={A*x%mod for x in P}
   assert realize(p,N,M)=={B*x%mod for x in Q}
   pred=realize(p,N,addtable(p,N,L,M))
   actual={(A*x+B*y)%mod for x in P for y in Q}
   assert actual==pred,(p,m,n,A,B)
   tab+=1
  a,b=p**K,2*p**K
  X={a*x%mod for x in P};Y={b*y%mod for y in Q}
  actual={(1+x)*pow(1+y,-1,mod)%mod for x in X for y in Y}
  pred={(1+x-y)%mod for x in X for y in Y}
  assert actual==pred
  actual={x*pow(1+y,-1,mod)%mod for x in P for y in Y}
  assert actual==P
  pair+=2
  # Exact unit power subgroup and valuation arithmetic for both zero centers.
  q=p**K; g=gcd(m,n)
  U=[u for u in range(q) if u%p]
  Um={pow(u,m,q) for u in U};Un={pow(u,n,q) for u in U}
  Ug={pow(u,g,q) for u in U}
  assert {x*pow(y,-1,q)%q for x in Um for y in Un}==Ug
  V={m*j-n*k for j in range(80) for k in range(80)}
  assert V.intersection(range(-20,21))=={v for v in range(-20,21) if v%g==0}
  pair+=1
 for m in range(1,d+1):
  # Model critical branch x^m (1+p^K H(x)) has exact same image mod p^N.
  # H random integral polynomial with coefficients of bounded size.
  P={pow(x,m,mod) for x in range(mod)}
  for trial in range(5):
   a,b,c=[R.randrange(-20,20) for _ in range(3)]
   actual={pow(x,m,mod)*(1+p**K*(a+b*x+c*x*x))%mod for x in range(mod)}
   assert actual==P,(p,m,trial)
   roots+=1
print('PASS',tab,'exact additive cone finite-ring panels;',pair,'pair quotient formula/group panels;',roots,'critical Taylor image panels')
