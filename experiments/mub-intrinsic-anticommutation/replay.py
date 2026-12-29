import sympy as s
from itertools import permutations,product
I=s.I; w=(-1+s.sqrt(3)*I)/2
N=lambda x:s.simplify(s.expand_complex(s.expand(x)))
wp=lambda j:[s.Integer(1),w,s.conjugate(w)][j%3]
F=s.Matrix(3,3,lambda i,j:wp(i*j)/s.sqrt(3))
assert (F.H*F-s.eye(3)).applyfunc(N)==s.zeros(3)
x,y,a,b=s.symbols('x y a b',real=True)
D=s.diag(x,y,-x-y)
z=a+I*b
Z=s.Matrix([[0,z,s.conjugate(z)],[s.conjugate(z),0,z],[z,s.conjugate(z),0]])
assert s.expand((D+Z).det()-(-x*y*(x+y)+2*a*(a*a-3*b*b)))==0
# Six graph lines, each realized by a symmetric unitary anti-conjugation.
graphs=[]
for eps,k in product([-1,1],range(3)):
    pi=[(eps*j+k)%3 for j in range(3)]
    M=s.Matrix(3,3,lambda i,j:wp(i*pi[j]+k*j)/s.sqrt(3))
    assert (M-M.T).applyfunc(N)==s.zeros(3)
    assert (M*M.conjugate()-s.eye(3)).applyfunc(N)==s.zeros(3)
    # Avoid symbolic simplification of trigonometric expressions by basis matrices.
    H=[]
    for d in [s.diag(1,-1,0),s.diag(0,1,-1)]:
      C=(M*d*M.H).applyfunc(N)
      assert C[0,0]==C[1,1]==C[2,2]==0
      assert C[0,1]==C[1,2]==C[2,0]
      h=(d-C).applyfunc(N)
      assert (M*h.conjugate()*M.H+h).applyfunc(N)==s.zeros(3)
      H.append(h)
    assert s.Matrix.vstack(*H).rank()==3
    graphs.append(tuple(h[0,1] for h in H))
assert len(set(graphs))==6
# Nine product-zero planes: three diagonal roots and three circulant roots.
count=0
for d in [s.diag(0,1,-1),s.diag(1,0,-1),s.diag(1,-1,0)]:
  for zz in [I,s.sqrt(3)+I,-s.sqrt(3)+I]:
    C=Z.subs({a:s.re(zz),b:s.im(zz)})
    assert N(s.det(x*d+y*C))==0
    count+=1
# Pure-imaginary conjugation beta formula, actual component multiplication.
u,v,r,t=s.symbols('u v r t',real=True)
alpha=u+I*v;beta=r+I*t
def qm(p,q):
    A,B=p;C,D=q
    return N(A*C-B*s.conjugate(D)),N(A*D+B*s.conjugate(C))
q=(alpha,beta);qc=(s.conjugate(alpha),-beta)
res=qm(qm(qc,(I,0)),q)
assert N(res[0]-I*(u*u+v*v-r*r-t*t))==0
assert N(res[1]-2*I*s.conjugate(alpha)*beta)==0
# Orthogonal zero-mean row leverage identity: canonical nonzero orthogonal pair.
L=s.Matrix([1,0,-1]); M=s.Matrix([1,-2,1])
assert (L.H*M)[0]==0 and sum(L)==sum(M)==0
for j in range(3): assert (L[j]**2/(L.H*L)[0]+M[j]**2/(M.H*M)[0])==s.Rational(2,3)
print('PASS 6 actual symmetric anti-conjugations, 9 product-zero lines, singular determinant, graph kernels, quaternion beta transport and zero-mean leverage identity')
