import sympy as s
from collections import Counter
from functools import lru_cache
a=s.Rational(1,4)
r,m,L,t,x,y=s.symbols('r m L t x y')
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
def parts(d,w=()):
 if len(w)==d:yield w;return
 for i in range(1+(max(w)+1 if w else 0)):yield from parts(d,w+(i,))
M=[s.S(1)];count=1
for d in range(1,8):
 c=0
 for w in parts(d):
  count+=1
  c+=falling(r,len(set(w)))*tr(w)
 M.append(s.expand(c))
q=sum((-1)**j*s.binomial(4,j)*falling(r,j)*a**j*t**(4-j) for j in range(5))
ql=q.subs(t,L)
h=s.div(ql-q,L-t,t)[0]
assert s.expand((L-t)*h-(ql-q))==0
avg=lambda p:s.expand(sum(s.Poly(p,t).nth(i)*M[i] for i in range(s.degree(p,t)+1)))
assert s.expand(ql-avg(h)-(ql-a*s.diff(q,t).subs(t,L)))==0
T4,T6,Tp,Tc,T71,T72=map(s.Symbol,['T0101','T010101','T010212','T012012','T0101202','T0102012'])
D4=T4-a**3;D6=T6-a**4;Dp=Tp-a**4;Dc=Tc-(2*a**5-a**4);D7=T71+T72-2*a**5
AA=x**3+s.Rational(5,2)*x*x+s.Rational(21,8)*x+s.Rational(7,2)-s.Rational(3,16)*r*x-s.Rational(27,16)*r
BB=x+s.Rational(7,2);CC=(r-2)*(x+s.Rational(7,4));DD=7*(r-2)
F=avg(h*q).subs(L,r/4+x)
assert s.expand(F-r*(r-1)*(AA*D4+BB*D6+CC*(3*Dp+Dc)+DD*D7))==0
# Anchor decompositions: X=ABA, Y=ACA, Z=ABCA
assert tr((0,1,0,0,1,2,0,0,2,0))==T71
assert tr((0,1,0,0,2,0,0,1,2,0))==T72
assert s.expand(sum(tr((0,)+p+(0,)+q_+(0,)) for p in [(1,2),(2,1)] for q_ in [(1,2),(2,1)])-2*Tp-2*Tc)==0
assert s.expand(sum(tr((0,)+p+(0,)) for p in [(1,2),(2,1)])-2*a**3)==0
# Complete square lower D4 coefficient and root comparison
v=a*(1-a)
u=AA+2*a*BB-2*a*CC/(r-2)+4*a*a*(CC+DD)-DD**2*v/(2*CC)
num=r*(4*x*x+39*x-238)+64*x**4+272*x**3+416*x*x+238*x+588
assert s.factor(u-num/(16*(4*x+7)))==0
root=s.expand(256*q.subs(r,r+1).subs(t,r/4+x))
assert s.expand(root-(3*r*r-96*r*x*x+16*r*x+2*r+256*x**4-256*x**3))==0
assert s.expand(root.subs(x,s.sqrt(r)/2)-(-5*r*r-24*r*s.sqrt(r)+2*r))==0
worst=80*x**4+428*x**3-536*x*x+238*x+588
assert s.expand(worst-(num.subs(r,4*x*x)))==0
assert s.expand(worst.subs(x,1+y)-(80*y**4+748*y**3+1228*y*y+770*y+798))==0
# Conditional polynomial coefficients after pair and triple collapses
mat=[[1,0,0,0,0],[0,1,0,0,0],[0,1,1,0,0],[0,1+(r-1)*a,2,1,0],
     [0,1+3*(r-1)*a+(r-1)*(r-2)*a*a,3+(2*r-3)*a,3,1]]
coeff=[s.expand(sum(s.Poly(q,t).nth(k)*mat[k][j] for k in range(5))) for j in range(5)]
for j in range(5):
 got=sum(coeff[k]*s.binomial(k,j)*falling(r-m,k-j)*a**(k-j)for k in range(j,5))
 assert s.expand(got-coeff[j].subs(r,m))==0
print(f'PASS: {count} canonical set partitions; all six word types, anchor decompositions, positive root/energy coefficient, five conditional coefficients')
