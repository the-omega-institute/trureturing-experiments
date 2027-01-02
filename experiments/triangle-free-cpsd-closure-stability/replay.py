import sympy as S
from itertools import combinations,product
from random import Random
Q=S.Rational
R=Random(20270102)
def simp(A): return A.applyfunc(S.simplify)
def tr(A): return S.simplify(A.trace())
def nr2(A): return tr(A.H*A)
def pos(A):
 A=simp(A)
 assert A==A.H
 return all(S.simplify(A.extract(I,I).det()).is_nonnegative for k in range(1,A.rows+1) for I in combinations(range(A.rows),k))
# All chosen states have exact rational squared coordinates; 2-row v+- and axis.
def states(cplx):
 phase=S.I if cplx else 1
 vs=[S.Matrix([Q(3,5),Q(4,5)*phase]),S.Matrix([Q(3,5),-Q(4,5)*phase]),S.Matrix([1,0]),S.Matrix([0,1])]
 return vs,[simp(v*v.H) for v in vs]
def pinv_sqrt_diag(A):
 assert A==S.diag(*[A[i,i] for i in range(A.rows)])
 return S.diag(*[(S.sqrt(A[i,i])**-1 if A[i,i]!=0 else 0) for i in range(A.rows)])
# Exact block-row/PGM identities, with 2,3,4 PSD states of mixed ranks.
pgm_checks=0
for comp in (False,True):
 vs,Ps=states(comp)
 for ids in ((0,1),(0,1,2),(0,1,2,3),(0,1,0,1),(2,3,2,3)):
  mats=[Ps[j] for j in ids];s=len(mats)
  T=sum((A*A for A in mats),S.zeros(2))
  W=pinv_sqrt_diag(T)
  E=[simp(W*A*A*W) for A in mats]
  assert pos(S.eye(2)-sum(E,S.zeros(2))) and all(pos(P) for P in E)
  row=S.Matrix.hstack(*mats);G=simp(row.H*row)
  root=simp(row.H*W*row)
  assert simp(root-root.H)==S.zeros(root.rows) and simp(root*root-G)==S.zeros(root.rows),(comp,ids,root,root.H,simp(root*root-G))
  assert all(simp(root[2*j:2*j+2,2*j:2*j+2])==simp(mats[j]*W*mats[j]) for j in range(s))
  err=sum((tr(mats[j]*mats[j]*(S.eye(2)-E[j])) for j in range(s)),0)
  off=sum((nr2(root[2*j:2*j+2,2*k:2*k+2]) for j,k in product(range(s),repeat=2) if j!=k),0)
  assert S.simplify(err-off)==0
  fidelity=sum((S.Abs((vs[ids[j]].H*vs[ids[k]])[0]) for j,k in product(range(s),repeat=2) if j!=k),0)
  assert S.simplify(fidelity-err).is_nonnegative
  pgm_checks+=1
# Triangle-free cycles with genuine noncommuting contamination. Base edge columns
# make neighbor supports orthogonal; shared 2-row block has overlap epsilon.
panels=edges_checked=0
for comp in (False,True):
 vs,Ps=states(comp)
 for n in (5,7,9):
  edges=[(i,(i+1)%n) for i in range(n)]
  adj={i:[(i-1)%n,(i+1)%n] for i in range(n)}
  for trial in range(3):
   t=Q(1,2+trial);typ=[R.randrange(2) for _ in range(n)]
   base=[S.diag(*[R.randrange(1,4) if i in e else 0 for e in edges]) for i in range(n)]
   A=[S.diag(base[i],t*Ps[typ[i]]) for i in range(n)]
   Y=S.Matrix(n,n,lambda i,j:tr(A[i]*A[j]))
   M=max(Y[i,i] for i in range(n))
   eps=max(Y[i,j] for i,j in product(range(n),repeat=2) if i!=j and j not in adj[i])
   d={};err={}
   for i in range(n):
    j,k=adj[i]; assert j not in adj[k]
    a,b=typ[j],typ[k]
    # Base supports disjoint for independent neighbors; exact PGM on 2x2 contamination.
    if a==b: Es=[Ps[a]/2,Ps[b]/2]
    else:
     W=pinv_sqrt_diag(Ps[a]+Ps[b])
     Es=[simp(W*Ps[a]*W),simp(W*Ps[b]*W)]
    E=[]
    for w,F in zip((j,k),Es):
     P=S.diag(*[int(bool(base[w][l,l]>0)) for l in range(n)])
     E.append(S.diag(P,F))
    assert all(pos(F[-2:,-2:]) for F in E)
    assert pos((S.eye(n+2)-sum(E,S.zeros(n+2)))[-2:,-2:])
    assert all((S.eye(n+2)-sum(E,S.zeros(n+2)))[l,l]>=0 for l in range(n))
    for w,F in zip((j,k),E):
     d[i,w]=tr(F*A[i]*A[i]);err[i,w]=tr((S.eye(n+2)-F)*A[w]*A[w])
     assert d[i,w]>=0 and err[i,w]>=0
    assert d[i,j]+d[i,k]<=Y[i,i]
    fidelity=2*t*t*S.Abs((vs[a].H*vs[b])[0])
    assert err[i,j]+err[i,k]<=fidelity
   Z=S.diag(*[Y[i,i] for i in range(n)])
   for i,j in edges:
    a,b=d[i,j],d[j,i]
    z=Y[i,j] if Y[i,j]**2<=a*b else S.sqrt(a*b)
    Z[i,j]=Z[j,i]=z
    assert a>=0 and b>=0 and S.simplify(a*b-z*z)>=0
    delta=S.simplify(Y[i,j]-z)
    # Exact dimension-free fourth-power edge error bound: 16*(2*1)^2*M^3*eps.
    assert S.simplify(64*M**3*eps-delta**4).is_nonnegative
    edges_checked+=1
   assert all(Y[i,i]-sum(d[i,j] for j in adj[i])>=0 for i in range(n))
   assert all(Z[i,j]==0 for i,j in product(range(n),repeat=2) if i!=j and j not in adj[i])
   panels+=1
print('PASS',pgm_checks,'exact PGM block-square/trace panels;',panels,'actual near-triangle-free real/complex Grams;',edges_checked,'edge CP allocation and fourth-power bounds')
