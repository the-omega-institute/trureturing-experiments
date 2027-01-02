from itertools import combinations
from collections import Counter,defaultdict
from fractions import Fraction
E=list(combinations(range(4),2));ei={e:i for i,e in enumerate(E)}
# Degree-six axis 01, six-fan around it. External faces listed directly.
P=[(i,2,(i+1)%6,3,(0,1,3,2)) for i in range(6)]+[
(0,0,7,1,(1,2,0,3)),(0,1,6,2,(0,2,3,1)),(1,0,1,1,(1,2,3,0)),
(2,0,6,3,(3,2,1,0)),(2,1,6,0,(3,0,2,1)),(3,0,3,1,(1,2,3,0)),
(4,0,7,2,(2,3,0,1)),(4,1,7,3,(1,3,2,0)),(5,0,5,1,(1,2,3,0)),
(6,1,7,0,(1,0,2,3))]
class DS:
 def __init__(self,n):self.a=list(range(n))
 def f(self,i):
  while self.a[i]!=i:self.a[i]=self.a[self.a[i]];i=self.a[i]
  return i
 def u(self,i,j):
  i,j=self.f(i),self.f(j)
  if i!=j:self.a[j]=i
def sign(p):return (-1)**sum(p[i]>p[j] for i,j in combinations(range(4),2))
def verify(N,P,base):
 F=set();T=DS(N);V=DS(4*N);G=DS(6*N);O=DS(12*N);adj=defaultdict(list)
 cir=[0]*12*N
 for t,f,u,g,p in P:
  assert sorted(p)==list(range(4)) and p[f]==g and (t,f)!=(u,g) and (t,f) not in F and (u,g) not in F
  F.update([(t,f),(u,g)]);T.u(t,u);adj[t].append((u,-sign(p)));adj[u].append((t,-sign(p)))
  for i in range(4):
   if i!=f:V.u(4*t+i,4*u+p[i])
  for i,(a,b) in enumerate(E):
   if f in (a,b):continue
   aa,bb=p[a],p[b];j=ei[tuple(sorted((aa,bb)))];G.u(6*t+i,6*u+j)
   for h in (0,1):
    x,y=12*t+2*i+h,12*u+2*j+(h^(aa>bb));O.u(x,y);cir[x]+=1;cir[y]+=1
 assert len(F)==4*N and len({T.f(t) for t in range(N)})==1
 assert all(O.f(2*j)!=O.f(2*j+1) for j in range(6*N))
 assert all(d==2 for d in cir)
 ori=True;S={0:1};todo=[0]
 while todo:
  t=todo.pop()
  for u,r in adj[t]:
   if u not in S:S[u]=r*S[t];todo.append(u)
   elif S[u]!=r*S[t]:ori=False
 es=defaultdict(list);vs=defaultdict(list);ends=defaultdict(set)
 for t in range(N):
  for i in range(4):vs[V.f(4*t+i)].append((t,i))
  for j,(a,b) in enumerate(E):
   es[G.f(6*t+j)].append((t,j));ends[V.f(4*t+a)].add(O.f(12*t+2*j));ends[V.f(4*t+b)].add(O.f(12*t+2*j+1))
 rolehist=Counter()
 for occ in es.values():
  R=Counter('all7' if base(t)>=6 else 'six' if j==0 else 'opposite' if j==5 else 'adjacent' for t,j in occ)
  assert R==Counter(six=6) or R==Counter(opposite=1,adjacent=4,all7=2)
  rolehist[tuple(sorted(R.items()))]+=1
 links=sorted((len(v),len(ends[k]),Fraction(len(ends[k]))-Fraction(len(v),2)) for k,v in vs.items())
 assert all(c<0 for _,_,c in links)
 print('PASS N',N,'orientable',ori,'rolehist',rolehist,'links',links)
 return ori,rolehist,links
o,r,l=verify(8,P,lambda t:t)
if not o:
 R=[]
 for s in (0,1):
  for t,f,u,g,p in P:R.append((2*t+s,f,2*u+(s^(sign(p)==1)),g,p))
 o,r,l=verify(16,R,lambda t:t//2)
 assert o
# Exact scalar geometry (SymPy rational polynomial operations, no floats).
import sympy as s
B=s.symbols('B',positive=True)
A=1+2*B**2/(2*B+1)
def fact(x):return s.factor(s.cancel(x))
Rreg=(B+1)**2*(2*B-1)
R6=(A+1)*(A-1+2*B**2)
assert fact((2*(A+1)*B**2-(A**2-1)*B)/R6)==s.Rational(1,2)
O=(2*B**2+1)/(4*B**2-1)
J2=(B+1)/(2*(2*B-1))
R=B/(2*B-1)
assert fact((2*(B+1)*B**2-(B**2-1)*A)/Rreg-O)==0
assert fact((B*(B+1)*(A+1))**2/(Rreg*R6)-J2)==0
assert fact(s.diff(O,B)+12*B/(4*B**2-1)**2)==0
assert fact(s.diff(J2,B)+3/(2*(2*B-1)**2))==0
assert fact(s.diff(R,B)+1/(2*B-1)**2)==0
assert fact(R-O-(B-1)/((2*B-1)*(2*B+1)))==0
assert fact(R**2-J2+(B-1)/(2*(2*B-1)**2))==0
assert O.subs(B,2)==s.Rational(3,5) and J2.subs(B,2)==s.Rational(1,2) and R.subs(B,2)==s.Rational(2,3)
assert R.subs(B,2)**2>(1-O.subs(B,2))/2
I=s.I;U=s.symbols('U',real=True)
z=s.expand((19+12*I*U)*(-23-4*I*U)*(-7+24*I))
z=s.rem(z,U**2-6,U)
assert s.expand(s.im(z))==2464*U-3576 and 2464*2-3576>0
assert O.subs(B,3)==s.Rational(19,35) and J2.subs(B,3)==s.Rational(2,5) and R.subs(B,3)==s.Rational(3,5)
z=s.rem(s.expand((2*B**2+1+2*B*I*U)*((2-B)+I*U)**2),U**2-3*(B**2-1),U)
P0=8*B**4-32*B**3+20*B+7;Q0=-4*(B+1)*(2*B**2-2*B-1)
assert s.expand(z-(P0+I*U*Q0))==0
a=2*B*P0;c=(-2*B**2+4*B-1)*Q0
poly=8*B**3-16*B**2-15*B-3;other=8*B**3+B**2-8*B-4
assert s.factor(a**2*(3*B-1)*(B-1)-c**2*3*(B**2-1)+4*(B-1)*(2*B-1)**4*poly*other)==0
assert poly.subs(B,s.Rational(27,10))<0 and poly.subs(B,3)>0 and s.Rational(27,10)>s.Rational(13,5)
print('PASS exact angle cosines, monotonicity, 2/3 bracket, cubic determinant elimination and log5 margin')
