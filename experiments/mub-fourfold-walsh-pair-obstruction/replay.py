"""Independent exact arithmetic controls for the Walsh-pair 4-UM obstruction.
These are checks of the identities used in the proof, not a finite-rank search.
"""
import sympy as s
from itertools import product,permutations
from fractions import Fraction
R=s.sqrt(3)
def simp(x): return s.expand(x)
def add(a,b): return tuple(simp(x+y) for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def scale(a,t): return tuple(simp(t*x) for x in a)
def conj(a): return (a[0],-a[1],-a[2],-a[3])
def mul(a,b):
    x,y,z,w=a; p,q,r,t=b
    return tuple(map(simp,(x*p-y*q-z*r-w*t,x*q+y*p+z*t-w*r,
                         x*r-y*t+z*p+w*q,x*t+y*r-z*q+w*p)))
def sumq(xs):
    out=zero
    for x in xs: out=add(out,x)
    return out
def prodq(xs):
    out=one
    for x in xs: out=mul(out,x)
    return out
def H(a):return add(a,conj(a))
def anti(a,b):return add(mul(a,b),mul(b,a))
def comm(a,b):return add(mul(a,b),neg(mul(b,a)))
zero=(s.S(0),)*4
one=(s.S(1),s.S(0),s.S(0),s.S(0))
E=[one,(0,1,0,0),(0,0,1,0),(0,0,0,1)]
def char(a,b):return (-1)**((a&b).bit_count())
def gauge(E,a):return [mul(E[a^b],conj(E[a])) for b in range(4)]
def eps(u,v,w):return (-1)**sum(a>b for j,a in enumerate((u,v,w)) for b in (u,v,w)[j+1:])
def L(x,C,D,e):
    return add(scale(sumq([neg(mul(C,x)),neg(mul(conj(x),C)),mul(D,conj(x)),mul(x,D)]),e),neg(H(x)))
def overlap(X,Y):return scale(sumq(mul(conj(a),b) for a,b in zip(X,Y)),s.Rational(1,4))
def P(a):return [scale(one,2) if b==a else zero for b in range(4)]
def Q(b):return [scale(one,char(a,b)) for a in range(4)]
def cycle(Xs,anchor):
    others=[i for i in range(len(Xs)) if i!=anchor]
    return sumq(prodq(overlap(Xs[i],Xs[j]) for i,j in zip((anchor,)+p,p+(anchor,))) for p in permutations(others))
def check_eq(a,b):assert tuple(map(simp,a))==tuple(map(simp,b)),(a,b)
count=0
# Relative chirality C,D for various orientations and literal axes controls.
# F is arbitrary quaternionic rotated Clifford frame; include non-coordinate control.
frames=[]
for axis in [E[1],E[2],E[3],scale(sumq(E[1:]),1/R)]:
 for sign in (1,-1):
    A=scale(axis,sign*R); W=add(one,A)
    F=[scale(prodq([W,x,conj(W)]),s.Rational(1,4)) for x in E]
    frames.append(F)
for F in frames:
    C=prodq(E[1:]);D=prodq(F[1:])
    for u,v,w in permutations(range(1,4)):
      e=eps(u,v,w)
      X=mul(E[v],F[w]);Y=mul(E[w],F[v])
      base=add(L(X,C,D,e),L(Y,C,D,-e))
      # P anchor Walsh coefficient multiplied by 4^3.
      for a in range(4):
        E0,F0=gauge(E,a),gauge(F,a)
        check_eq(prodq(E0[1:]),C);check_eq(prodq(F0[1:]),D)
        Z=sumq(scale(cycle([P(a),Q(q),E,F],0),16*char(u,q)) for q in range(4))
        X0=mul(E0[v],F0[w]);Y0=mul(E0[w],F0[v])
        check_eq(Z,add(L(X0,C,D,e),L(Y0,C,D,-e)))
        if a==0: expected=base
        elif a==v: expected=scale(add(L(mul(X,D),C,D,e),L(mul(C,Y),C,D,-e)),-e)
        elif a==w: expected=scale(add(L(mul(C,X),C,D,e),L(mul(Y,D),C,D,-e)),e)
        else: expected=neg(add(L(prodq([C,X,D]),C,D,e),L(prodq([C,Y,D]),C,D,-e)))
        check_eq(Z,expected);count+=1
    A=sumq(mul(E[i],F[i]) for i in range(1,4)); Z=add(one,neg(A))
    for q in range(4):
      e=sumq(scale(E[i],char(i,q)) for i in range(1,4));f=sumq(scale(F[i],char(i,q)) for i in range(1,4))
      K=sumq([anti(A,f),neg(anti(e,A)),neg(anti(e,f))])
      check_eq(scale(cycle([P(0),Q(q),E,F],1),64),add(scale(one,6),K))
      check_eq(scale(cycle([Q(q),E,F],0),64),sumq([scale(one,2),K,prodq([e,A,f]),neg(prodq([f,A,e]))]));count+=2
    # rotation expansion at exact selected A; K_i scalar components in quaternion basis.
    check_eq(mul(A,A),scale(one,-3))
    K=A[1:]
    for i in range(1,4):
      formula=sumq([scale(E[i],-s.Rational(1,2)+K[i-1]**2/2)] +
          [scale(E[j],K[i-1]*K[j-1]/2) for j in range(1,4) if j!=i] +
          [scale(mul(E[j],E[i]),K[j-1]/2) for j in range(1,4) if j!=i])
      check_eq(F[i],formula);count+=1
    for i,j in [(1,2),(1,3),(2,3)]:
      check_eq(add(anti(E[i],F[j]),anti(E[j],F[i])),scale(one,-2*K[i-1]*K[j-1]));count+=1
# algebraic sign combinations of projection decomposition are all nonzero.
for e,c,d in product((-1,1),repeat=3):
    assert e*(d-c)-1 in (-3,-1,1)
    count+=1
print('exact quaternion control rows',count,'PASS')
# Independent Fourier support replay for all six orientations, m=2..5:
# each fixed pair of Q/R frequencies uniquely determines the intermediate rows.
supports=0
for n in (4,8,16,32):
 for path in permutations('QRS'):
  bins={}
  for b,c in product(range(n),repeat=2):
   diff=(b,b^c,c)
   key=(diff[path.index('Q')],diff[path.index('R')])
   bins.setdefault(key,[]).append((b,c))
  assert len(bins)==n*n and all(len(x)==1 for x in bins.values())
  supports+=len(bins)
# The complex scalar order-four curve proof: exact linear combination of
# actual coefficient rows. Test symbolic coefficient extraction on all anchors.
z,zb=s.symbols('z zb')
Hmat=s.Matrix([[1,1,1,1],[1,1,-1,-1],[1,-1,z,-z],[1,-1,-z,z]])
Hbar=Hmat.subs(z,zb)
def rows(a):
 return [[s.expand(Hmat[a,b]*Hbar[j,b]) for j in range(4)] for b in range(4)]
for a in (0,1):
 B=rows(a)
 # coefficients excluding the constant j=a; the first two and last two
 # column sums isolate same-parity rows. Their differences isolate j2,j3.
 assert (B[0][2]-B[1][2],B[0][3]-B[1][3])==(2,2)
 expect=(2*zb,-2*zb) if a==0 else (-2*zb,2*zb)
 assert (B[2][2]-B[3][2],B[2][3]-B[3][3])==expect
assert tuple(rows(2)[0][j]+rows(2)[1][j] for j in (0,1,3))==(0,0,2)
print('independent Walsh frequency bins',supports,'complex scalar coefficient controls PASS')
