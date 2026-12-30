import sympy as s
from itertools import product
a1,a2,b1,b2,c1,c2=s.symbols('a1 a2 b1 b2 c1 c2',real=True)
R=s.sqrt(3); zero=(0,0,0,0); one=(1,0,0,0); i=(0,1,0,0)
A=(0,a1,a2,0); B=(0,b1,b2,0); C=(0,c1,c2,0)
def add(p,q):return tuple(s.expand(x+y) for x,y in zip(p,q))
def scale(t,p):return tuple(s.expand(t*x) for x in p)
def conj(p):return (p[0],-p[1],-p[2],-p[3])
def mul(p,q):
 w,x,y,z=p; W,X,Y,Z=q
 return tuple(s.expand(t) for t in (w*W-x*X-y*Y-z*Z,w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W))
gb=s.groebner([a1*a1+a2*a2-1,b1*b1+b2*b2-1,c1*c1+c2*c2-1],a1,a2,b1,b2,c1,c2,extension=[s.sqrt(2),s.sqrt(3)])
def eq(p,q):
 for v,w in zip(p,q): assert gb.reduce(s.expand(v-w))[1]==0
def inner(p,q):
 out=zero
 for v,w in zip(p,q):out=add(out,mul(conj(v),w))
 return out
b=add(scale(-s.Rational(1,2),one),scale(R/2,B))
eq(mul(conj(b),conj(b)),b)
g=[(one,zero),(scale(1/R,i),scale(-s.sqrt(6)/3,i)),(scale(1/R,A),scale(-s.sqrt(6)/3,mul(b,A))),(scale(1/R,C),scale(-s.sqrt(6)/3,mul(conj(b),C)))]
H=[[zero for _ in range(4)] for _ in range(4)]
upper={(0,1):i,(0,2):A,(0,3):C,(1,2):scale(-1,mul(mul(i,B),A)),(1,3):mul(mul(i,B),C),(2,3):scale(-1,mul(mul(A,B),C))}
for (r,t),v in upper.items():H[r][t]=v;H[t][r]=conj(v)
for r,t in product(range(4),repeat=2):
 eq(inner(g[r],g[t]),one if r==t else scale(1/R,H[r][t]))
 out=zero
 for u in range(4):out=add(out,mul(H[r][u],H[u][t]))
 eq(out,scale(3,one) if r==t else zero)
w=-s.Rational(1,2)+s.I*R/2; beta=(1-w)/R
assert s.simplify((1+w)*s.conjugate(beta)-s.I)==0
assert s.simplify(w*w*s.conjugate(beta)+s.I)==0
print('PASS all16 exact Gram entries, all16 squared-normalized Gram entries, cubic root identity and Fourier phase factors')
