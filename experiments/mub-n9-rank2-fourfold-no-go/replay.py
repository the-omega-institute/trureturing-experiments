from itertools import combinations
import sympy as s
X,Y,Z=s.symbols('X Y Z')
a,b,c,d,e,f=s.symbols('a b c d e f')
E=[X*(e-f)-Y*(d-b), X*(e-f)-Z*(a-c),
   X*(a-b)-Y*(e-c), X*(a-b)-Z*(d-f),
   X*(d-c)-Y*(a-f), X*(d-c)-Z*(e-b)]
M,_=s.linear_eq_to_matrix(E,(a,b,c,d,e,f)); N=M[:,1:]
D=X*Y+X*Z+Y*Z
for rows,i in zip(combinations(range(6),5),range(6)):
 assert s.expand(N[list(rows),:].det()-((X-Y) if i%2==0 else (X-Z))*D**2)==0
Me=M.subs({X:1,Y:1,Z:1})
assert Me.nullspace()==[s.Matrix([1,0,0,1,1,0]),s.Matrix([0,1,1,0,0,1])]
w,x,y,z=s.symbols('w x y z')
def rot(w,x,y,z):
 return s.Matrix([[w*w+x*x-y*y-z*z,2*(x*y-w*z),2*(x*z+w*y)],[2*(x*y+w*z),w*w-x*x+y*y-z*z,2*(y*z-w*x)],[2*(x*z-w*y),2*(y*z+w*x),w*w-x*x-y*y+z*z]])
R=rot(w,x,y,z)
assert s.expand(R[0,1]**2-R[1,0]**2+16*w*x*y*z)==0
T=s.symbols('T'); t0=s.Rational(1,2)-T
assert s.factor(T**3*(1-3*T)-t0**3*(1-3*t0))==-(4*T-1)**3/16
for i,j in [(0,1),(0,2),(1,2)]:
 assert s.expand((R[i,j]**2+R[j,i]**2)/8).is_polynomial(w,x,y,z)
# midpoint formula literal rotations with all three n_i signs
n1,n2,n3=s.symbols('n1 n2 n3',nonzero=True,real=True)
n=s.Matrix([n1,n2,n3]);l=s.Matrix([n2*n3/n1-n1*n3/n2-n1*n2/n3,n1*n3/n2-n1*n2/n3-n2*n3/n1,n1*n2/n3-n1*n3/n2-n2*n3/n1])
S0=[n1*n1*n2*n2,n1*n1*n3*n3,n2*n2*n3*n3]
assert s.simplify((l.dot(l)-n.dot(n))*n1*n1*n2*n2*n3*n3-s.Rational(3,2)*sum((u-v)**2 for u,v in combinations(S0,2)))==0
Q=s.Matrix([[0,0,1],[1,0,0],[0,1,0]])
r=s.symbols('r:9');R=s.Matrix(3,3,r);A=Q;B=Q.T*R;C=R.T
eq=[B[0,1]+C[2,0]+A[1,2],B[1,0]+A[0,2]+C[2,1],C[1,0]+B[0,2]+A[2,1],C[0,1]+A[2,0]+B[1,2],A[0,1]+B[2,0]+C[1,2],A[1,0]+C[0,2]+B[2,1]]
assert list(s.linsolve(eq,r))[0]==(-r[7],-s.Rational(1,2),-r[4],-r[8],r[4],-s.Rational(1,2),-s.Rational(1,2),r[7],r[8])
u,v,w=s.symbols('u v w');R=s.Matrix([[-u,-s.Rational(1,2),-v],[-w,v,-s.Rational(1,2)],[-s.Rational(1,2),u,w]])
assert s.expand(R.row(0).dot(R.row(1)))==u*w
# quaternion sign flip comparisons in normalized scalar exceptional gauge
def mul(q,r):
 a,b,c,d=q;t,u,v,w=r
 return s.Matrix([a*t-b*u-c*v-d*w,a*u+b*t+c*w-d*v,a*v-b*w+c*t+d*u,a*w+b*v-c*u+d*t])
def conj(q):return [q[0],*(-a for a in q[1:])]
w,x=s.symbols('w x',positive=True)
q=[w,x,x,x]
assert list(mul(conj(q),[w,-x,x,x]))==[w*w+x*x,-2*w*x,2*x*x,-2*x*x]
assert list(mul(conj(q),[w,-x,-x,x]))==[w*w-x*x,-2*w*x-2*x*x,-2*w*x+2*x*x,0]
assert list(mul(conj(q),[w,-x,-x,-x]))==[w*w-3*x*x,-2*w*x,-2*w*x,-2*w*x]
# explicit p^2 Frobenius count
p=s.symbols('p',positive=True);n=p*p
assert s.factor((p**3*n-3*p*p*n+3*p*n*n/p-n*n)/n**3)==(p-1)/p**2
print('PASS six determinant minors; two-dimensional equal nullspace; quaternion offdiag/three sign patterns; norm identity; literal cyclic linear solution; p-square Frobenius count')
# Complete n9 final exact elimination with kernel vectors
from itertools import permutations,product
entries=list(permutations(range(4),2)); idx={ij:t for t,ij in enumerate(entries)}; xx=s.symbols('x:36')
X,Y,Z=[s.Matrix(4,4,lambda i,j:0 if i==j else xx[k*12+idx[i,j]])for k in range(3)]
ks=[s.Matrix(k)for k in [(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)]]
B1=s.Matrix([[0,1,1,0],[-1,0,0,-1],[-1,0,0,-1],[0,1,1,0]])
B2=s.Matrix([[0,-1,0,-1],[1,0,1,0],[0,-1,0,-1],[1,0,1,0]])
for ib,ic in product(range(3),repeat=2):
 if ib==ic==0:continue
 ka,kb,kc=ks[0],ks[ib],ks[ic]
 eq=[X[j,k]+Y[i,k]+Z[i,j]for i,j,k in permutations(range(4),3)]
 eq+=list(ka.T*X)+list(X*kb)+list(ka.T*Y)+list(Y*kc)+list(kb.T*Z)+list(Z*kc)
 M,_=s.linear_eq_to_matrix(eq,xx);ns=M.nullspace()
 if (ib,ic) in [(1,2),(2,1)]:assert len(ns)==0
 else:
  assert len(ns)==1
  xx0=X.subs(dict(zip(xx,ns[0])));yy=Y.subs(dict(zip(xx,ns[0])));zz=Z.subs(dict(zip(xx,ns[0])))
  assert xx0==(B1 if 1 in (ib,ic) else B2)
  assert yy==-xx0 and zz==xx0 and xx0.rank()==2
# triple signs mod2 and exact character relations
J=s.ones(4)-s.eye(4);assert (J*J-s.eye(4)).applyfunc(lambda t:int(t)%2)==s.zeros(4)
V=[(1,0),(0,1),(1,1),(1,-1)]
for tr in combinations(range(4),3):
 hits=[e for e in product((-1,1),repeat=3)if all(sum(e[j]*V[tr[j]][k]for j in range(3))%3==0 for k in range(2))]
 assert len(hits)==2 and hits[0]==tuple(-t for t in hits[1])
print('PASS n9 eight exact pairing nullspaces; rank≤2; triple sign incidence; F3 triple character supports')
