import sympy as s
from itertools import product
from collections import Counter
from functools import lru_cache
a=s.Rational(1,3)
r,m,L,t=s.symbols('r m L t')
def falling(x,j):return s.prod(x-i for i in range(j))
def norm(w):
 d={};return tuple(d.setdefault(x,len(d))for x in w)
def red(w):
 z=[]
 for i in w:
  if not z or z[-1]!=i:z.append(i)
 while len(z)>1 and z[0]==z[-1]:z.pop()
 return tuple(z)
def can(w):
 return min(norm(v[i:]+v[:i])for v in [w,w[::-1]]for i in range(len(v)))
@lru_cache(None)
def tr(w):
 w=red(w);c=s.S(1)
 while len(w)>1 and 1 in Counter(w).values():
  j=next(i for i in w if w.count(i)==1);c*=a;w=red(tuple(i for i in w if i!=j))
 if not w:return c
 if len(w)==1:return c*a
 return c*s.Symbol('T'+''.join(map(str,can(w))))
M=[s.S(1)]; count=1
for d in range(1,6):
 c=0
 for w in product(range(d),repeat=d):
  if norm(w)!=w:continue
  count+=1
  c+=falling(r,len(set(w)))*tr(w)
 M.append(s.expand(c))
q=t**3-r*t*t+r*(r-1)*t/3-r*(r-1)*(r-2)/27
ql=q.subs(t,L)
h=s.div(ql-q,L-t,t)[0]
assert s.expand((L-t)*h-(ql-q))==0
avg=lambda p:s.expand(sum(s.Poly(p,t).nth(i)*M[i] for i in range(s.degree(p,t)+1)))
assert s.expand(ql-avg(h)-(ql-a*s.diff(q,t).subs(t,L)))==0
T4=s.Symbol('T0101')
assert s.expand(avg(h*q)-r*(r-1)*(L+(5-r)/3)*(T4-a**3))==0
# q_r under pair compression = c0 I + c1 U1 + c2 U2 + U3.
coeff=[-r*(r-1)*(r-2)/27,1-r+(r*r-1)/3,2-r,s.S(1)]
# Conditional average retaining m labels maps Uj to expanded distinct words.
for j in range(4):
 got=sum(coeff[k]*s.binomial(k,j)*falling(r-m,k-j)*a**(k-j)for k in range(j,4))
 assert s.expand(got-coeff[j].subs(r,m))==0
print(f'PASS: {count} canonical set partitions, exact cubic root/correction, all four conditional coefficients')
