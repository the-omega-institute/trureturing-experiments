import sympy as S
a,b,c=S.symbols('a b c',real=True)
x,y,z=S.symbols('x y z',positive=True)
assert S.expand((a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c)-2*(a*a*b*b+a*a*c*c+b*b*c*c)+(a**4+b**4+c**4))==0
B=S.diag(x,y,z);M=B-S.eye(3)/2
I=S.eye(3)
adj=M**2-S.trace(M)*M+(S.trace(M)**2-S.trace(M*M))*I/2
assert (adj-M.adjugate()).applyfunc(S.simplify)==S.zeros(3)
# Reduce adj(B-I/2)-(B²-B/2) modulo trace and square moment.
gb=S.groebner([x+y+z-1,x*x+y*y+z*z-S.Rational(1,2)],x,y,z)
assert all(gb.reduce(S.expand(v))[1]==0 for v in adj-(B*B-B/2))
# Standard actual normalized diagonal and circulant Cartan bases
A1=S.diag(1,-1,0)/S.sqrt(2);A2=S.diag(1,1,-2)/S.sqrt(6)
def cyc(u):return S.Matrix([[0,u,S.conjugate(u)],[S.conjugate(u),0,u],[u,S.conjugate(u),0]])/S.sqrt(6)
A=[A1,A2,cyc(1),cyc(S.I)]
assert S.Matrix(4,4,lambda i,j:S.trace(A[i]*A[j]))==S.eye(4)
pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
comm=[A[i]*A[j]-A[j]*A[i] for i,j in pairs]
# real-linear map (stack real/imag, preserving dependence)
L=S.Matrix(18,6,lambda i,j:S.re(comm[j][i]) if i<9 else S.im(comm[j][i-9]))
K=L.nullspace()
assert K==[S.eye(6)[:,0],S.eye(6)[:,5]]
star=S.zeros(6)
for i,(a,b) in enumerate(pairs):
 c,d=next((c,d) for c,d in pairs if len({a,b,c,d})==4)
 sign=(-1)**sum(p>q for j,p in enumerate([a,b,c,d]) for q in [a,b,c,d][j+1:])
 star[pairs.index((c,d)),i]=sign
assert star**2==S.eye(6)
assert star*K[0]==K[1] and star*K[1]==K[0]
assert S.simplify(sum((H**2 for H in A),S.zeros(3)))==4*S.eye(3)/3
print('PASS: Heron factor, adjugate on exact spectral constraints, literal Cartan orthonormality, real commutator kernel rank4, star exchange, square moment')
