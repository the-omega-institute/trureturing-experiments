import sympy as s
from itertools import product
from fractions import Fraction as Q
x=s.symbols('x',positive=True)
G=s.ones(4)*(-x)+s.eye(4)*(1+x)
assert s.factor(G.det())==(1+x)**3*(1-3*x) or s.simplify(G.det()-(1+x)**3*(1-3*x))==0
# Exact normalized regular triangle/normal strip inequality
coshh=x/(x-1)
norm2=1+s.Rational(2,3)*(coshh-1)
ratio=s.factor((x*x/(x*x-1)/norm2)/((x-1)/(x+1)))
assert s.simplify(ratio-3*x*x/((3*x-1)*(x-1)))==0
assert s.expand(3*x*x-(3*x-1)*(x-1))==4*x-1
# Literal unit Lorentz normals: determinant equals negative orientation square;
# test generic 4-column coordinates (no need Gram sign assumption for identity)
J=s.diag(1,1,1,-1)
for N in [s.eye(4),s.Matrix([[1,2,0,1],[0,1,0,1],[1,0,0,1],[0,2,3,2]]),
          s.Matrix([[0,1,2,0],[1,0,2,1],[3,2,1,0],[0,1,1,2]])]:
 assert (N.T*J*N).det()==-N.det()**2
# Bounded exact budget algebra independently checks all sign assignments and fractional caps.
nchecks=0
for n in range(1,5):
 for signs in product((-1,0,1),repeat=n):
  for v in product((Q(1,3),Q(2,3)),repeat=n):
   v=[a if e else 0 for a,e in zip(v,signs)]
   U=sum(v);V=sum(a*e for a,e in zip(v,signs))
   assert U-V==2*sum(a for a,e in zip(v,signs) if e==-1)
   B=[Q(1) for _ in v]
   bad=sum(b for b,e in zip(B,signs) if e!=1)
   assert bad+sum(a for a,e in zip(v,signs) if e==-1)<=sum(B)-V
   nchecks+=1
# Threshold arithmetic at integer E,N, with normalized alpha=3theta/pi.
tc=0
for N in range(2,101):
 for E in range(1,N):
  a=Q(E-1,N-1)
  assert N-Q(N-E)/(1-a)==1
  if a<Q(1,2):
   ap=(a+Q(1,2))/2
   assert N-Q(N-E)/(1-ap)<1
  tc+=1
# Actual six flat slots with possible quotient repetitions: exclusive owner of >=6
# means monochromatic all 6; any face ordinary forces at least 3 slots nonexclusive.
occ=0
faces=((0,1,2),(0,3,4),(1,3,5),(2,4,5))
for row in product(range(3),repeat=6):
 for face in faces:
  shared={row[j] for j in face}
  for e in range(3):
   if e not in shared: assert row.count(e)<6
   occ+=1
print('PASS exact regular Gram and collar strip margin, signed budget',nchecks,'threshold',tc,'six-slot occurrence controls',occ)

