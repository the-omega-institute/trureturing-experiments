"""Exact recurrence and actual projection regression for full all-order bound."""
import sympy as s
from itertools import combinations, permutations, product
from functools import lru_cache

x,t=s.symbols('x t')
def fall(a,j): return s.prod(a-i for i in range(j))
@lru_cache(None)
def p(m,n):
 a=s.Rational(1,n)
 return s.expand(sum((-1)**j*s.binomial(m,j)*fall(n,j)*a**j*(x+1)**(m-j)
                     for j in range(min(n,m)+1)))
checks=0
for n in range(2,11):
 a=s.Rational(1,n)
 for m in range(1,16):
  assert s.expand(s.diff(p(m,n),x)-m*p(m-1,n))==0
  assert s.expand(p(m,n)-x*p(m-1,n)+sum(fall(m-1,j)*a**j*p(m-j-1,n)for j in range(1,m)))==0
  recurrence=(x+(m-1)*a)*p(m-1,n)
  if m>=2:recurrence-=(x+1)*(m-1)*a*p(m-2,n)
  assert s.expand(p(m,n)-recurrence)==0
  # Check the zero-padding identity, including m>n and m<n.
  mu=s.expand(sum((-1)**j*s.binomial(m,j)*fall(n,j)*a**j*t**(n-j)for j in range(min(n,m)+1)))
  assert s.cancel(p(m,n)-(x+1)**(m-n)*mu.subs(t,x+1))==0
  checks+=4
print('formal exact recurrence / derivative / zero-padding checks:',checks)

def refl(v):
 v=s.Matrix(v)
 return s.eye(len(v))-2*v*v.T/(v.T*v)[0]

def make_panel(d,n,k):
 # Distinct rational orthogonal frames, deliberately unequal rank and zero outcomes.
 rank_patterns={3:[[2,1,0],[0,1,2],[1,1,1],[1,2,0]],
                4:[[2,2,0],[0,1,3],[1,1,2],[3,0,1]]}
 V=[]
 for i in range(k):
  O=s.eye(d) if i==0 else refl([i+j+1 for j in range(d)])*refl([(-1)**j*(i+2*j+1)for j in range(d)])
  assert O.T*O==s.eye(d)
  ranks=rank_patterns[d][i]
  v=[];p0=0
  for a in range(n):
   v.append(O[:,p0:p0+ranks[a]])
   p0+=ranks[a]
  assert sum((w*w.T for w in v),s.zeros(d))==s.eye(d)
  V.append(v)
 return V

def panel_test(V,n,z):
 k=len(V);d=V[0][0].rows;alpha=s.Rational(1,n)
 def vs(i,a):return V[i][a]
 @lru_cache(None)
 def data(T,st):
  sizes=[vs(i,a).cols for i,a in zip(T,st)]
  offsets={i:(sum(sizes[:j]),sum(sizes[:j+1])) for j,i in enumerate(T)}
  J=s.Matrix.hstack(*(vs(i,a)for i,a in zip(T,st))) if T else s.zeros(d,0)
  G=J.T*J
  N=G.rows
  R=((z+1)*s.eye(N)-G).inv() if N else s.zeros(0,0)
  return J,G,R,offsets
 def diag(T,st,i):
  R=data(T,st)[2];lo,hi=data(T,st)[3][i]
  return R[lo:hi,lo:hi]
 def substate(T,st,U):
  return tuple(st[T.index(i)]for i in U)
 def B(i,j,T,st):
  return vs(i,st[T.index(i)]).T*vs(j,st[T.index(j)])
 F=[s.S(0)];triples=0;cycles=0
 for m in range(1,k+1):
  totR=s.S(0);totD=s.S(0);totDiag=s.S(0);totDim=s.S(0)
  Ts=list(combinations(range(k),m))
  for T in Ts:
   for st in product(range(n),repeat=m):
    J,G,R,off=data(T,st)
    totR+=s.trace(R)/d if R.rows else 0
    for i in T:
     Vi=vs(i,st[T.index(i)])
     U=tuple(j for j in T if j!=i);ut=substate(T,st,U)
     W,GU,RU,_=data(U,ut)
     D=z*s.eye(Vi.cols)-Vi.T*W*RU*W.T*Vi
     Ri=diag(T,st,i)
     if Vi.cols:
      assert D*Ri==s.eye(Vi.cols)
      # General path expansion, no scalar diagonal hypothesis, all proper blocks.
      pathsum=s.zeros(Vi.cols)
      for ell in range(1,m):
       for path in permutations(U,ell):
        if any(vs(j,st[T.index(j)]).cols==0 for j in path):continue
        rem=U;last=i;term=s.eye(Vi.cols)
        for j in path:
         rs=substate(T,st,rem)
         term=term*B(last,j,T,st)*diag(rem,rs,j)
         rem=tuple(h for h in rem if h!=j);last=j
        pathsum+=term*B(last,i,T,st)
        cycles+=1
      assert D==z*s.eye(Vi.cols)-pathsum
     totD+=s.trace(D)/d if D.rows else 0
     totDiag+=s.trace(Ri)/d if Ri.rows else 0
     totDim+=s.Rational(Vi.cols,d)
     triples+=1
  N=len(Ts)*n**m
  F.append(totR/N)
  A=totD/(N*m);Bavg=totDiag/(N*m);Davg=totDim/(N*m)
  assert Bavg==F[m]/m
  assert Davg==alpha
  assert A==alpha*(z+(m-1)*alpha-(z+1)*F[m-1])
  assert A>0 and A*Bavg>=alpha**2
  assert F[m]>=m*alpha/(z+(m-1)*alpha-(z+1)*F[m-1])
 print('actual rational ranks:', [[M.cols for M in row]for row in V],
       'anchors:',triples,'path terms:',cycles,'all checks PASS')
panel_test(make_panel(3,3,3),3,s.Rational(7,2))
panel_test(make_panel(4,3,4),3,s.Rational(9,2))

# Exact nontrivial equality control: three binary Pauli bases.
I=s.I;h=s.sqrt(2)
V=[[s.Matrix([1,1])/h,s.Matrix([1,-1])/h],
   [s.Matrix([1,I])/h,s.Matrix([1,-I])/h],
   [s.Matrix([1,0]),s.Matrix([0,1])]]
n=2;k=3;z=(1+s.sqrt(3))/2
simp=lambda M:M.applyfunc(s.simplify)
assert s.simplify(p(k,n).subs(x,z))==0
ncheck=0
for st in product(range(n),repeat=k):
 for m in range(1,k+1):
  for T in combinations(range(k),m):
   J=s.Matrix.hstack(*(V[i][st[i]]for i in T))
   G=simp(J.conjugate().T*J)
   for i in T:
    U=tuple(j for j in T if j!=i)
    vi=V[i][st[i]]
    W=s.Matrix.hstack(*(V[j][st[j]]for j in U))if U else s.zeros(2,0)
    R=((z+1)*s.eye(len(U))-W.conjugate().T*W).inv() if U else s.zeros(0,0)
    D=simp(z*s.eye(1)-vi.conjugate().T*W*R*W.conjugate().T*vi)
    expect=s.simplify(p(m,n).subs(x,z)/p(m-1,n).subs(x,z))
    assert s.simplify(D[0]-expect)==0
    if m>=2:
     C=s.zeros(1)
     for path in permutations(U):
      cur=i;term=s.eye(1)
      for j in path+(i,):
       term=term*V[cur][st[cur]].conjugate().T*V[j][st[j]];cur=j
      C+=term
     assert s.simplify(C[0]-s.factorial(m-1)*s.Rational(1,2)**(m-1))==0
    ncheck+=1
print('binary Pauli exact equality and cycle controls:',ncheck,'PASS')
print('ALL exact all-order selected-sum structural regressions PASS')
