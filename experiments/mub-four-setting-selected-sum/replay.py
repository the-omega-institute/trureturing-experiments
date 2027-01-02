import sympy as s
from itertools import product
from collections import Counter,defaultdict
n=s.symbols('n',positive=True)
def red(w):
 z=[]
 for i in w:
  if not z or z[-1]!=i:z.append(i)
 while len(z)>1 and z[0]==z[-1]:z.pop()
 return tuple(z)
def norm(w):
 d={};return tuple(d.setdefault(x,len(d))for x in w)
def can(w):
 if not w:return ()
 return min(norm(v[i:]+v[:i])for v in [w,w[::-1]]for i in range(len(v)))
def tr(w):
 w=red(w);a=s.S(1)
 while len(w)>1 and 1 in Counter(w).values():
  j=next(i for i in w if w.count(i)==1);a/=n;w=red(tuple(i for i in w if i!=j))
 if not w:return a
 if len(w)==1:return a/n
 return a*s.Symbol('T'+''.join(map(str,can(w))))
M=[s.expand(sum(tr(w)for w in product(range(3),repeat=d)))for d in range(7)]
for d,x in enumerate(M):print('M',d,x)
alpha=1/n;b=3*(1-alpha);c=1-3*alpha+2*alpha**2
Q=[]
for j in [1,2,3]:Q.append(s.expand(M[j+3]-3*M[j+2]+b*M[j+1]-c*M[j]))
print('q',Q)
l,t=s.symbols('lambda t', positive=True)
T4,T6,Tp,Tc=map(s.Symbol,['T0101','T010101','T010212','T012012'])
D4=T4-alpha**3;D6=T6-alpha**4;Dp=Tp-alpha**4;Dc=Tc-(2*alpha**5-alpha**4)
expected=[6*D4,(12+30*alpha)*D4,(18+108*alpha)*D4+6*D6+18*Dp+6*Dc]
for A,B in zip(Q,expected):assert s.expand(A-B)==0
assert s.expand(Q[2]+(l-3)*Q[1]+(l*l-3*l+b)*Q[0]-(6*l*(l-1+5*alpha)*D4+6*D6+18*Dp+6*Dc))==0
q=t**3-3*t**2+b*t-c;w=t*q
wl=w.subs(t,l)
hnum=t**3+(l-3)*t**2+(l*l-3*l+b)*t+q.subs(t,l)
assert s.expand((l-t)*hnum-(wl-w))==0
assert s.expand(hnum-q-l*(t*t+(l-3)*t+l*l-3*l+b))==0
avg=sum(s.Poly(hnum,t).nth(i)*M[i] for i in range(4))
F=(l-1+3*alpha)*q.subs(t,l)-alpha*l*s.diff(q,t).subs(t,l)
assert s.expand(wl-avg-F)==0
assert s.expand(t**3-alpha**3-3*alpha**2*(t-alpha)-(t-alpha)**2*(t+2*alpha))==0
assert s.expand(tr((0,1,0,2,1,2))-Tp)==0
# Four terms in tr[(A(BC+CB)A)^2].
assert s.expand(sum(tr((0,)+p+(0,)+q_+(0,)) for p in [(1,2),(2,1)] for q_ in [(1,2),(2,1)])-2*Tp-2*Tc)==0
assert s.expand(sum(tr((0,)+p+(0,)) for p in [(1,2),(2,1)])-2*alpha**3)==0
assert s.expand(tr((0,1,0,1,0))-T4)==0
assert s.expand(tr((0,1,0,1,0,1,0))-T6)==0
print('PASS: 1093 words, root relation, q deviations, trace-square identities and cubic Jensen identity')
