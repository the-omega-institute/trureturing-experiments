import sympy as s
r,x,y,z,u,v=s.symbols('r x y z u v',real=True)
I=s.I
M=s.Matrix([[x,y+I*z],[y-I*z,-r-x]])
R=s.diag(r,M)
w=s.Matrix([u+I*v,s.symbols('q',real=True)])
J=s.zeros(3);J[:1,1:]=w.H;J[1:,:1]=w
# Norm identity holds under Tr R²=Tr J²=1, traceless R.
D=R**2-J**2;A=R*J+J*R
expr=s.expand(s.trace(D**2)-s.trace(A**2))
# universal identity via trace-free 3x3 and cross form, reduce constraints symbolically
# compute direct difference; use Groebner for the norm constraints.
q=w[1]
G=s.groebner([s.expand(s.trace(R*R)-1),s.expand(s.trace(J*J)-1)],x,y,z,r,u,v,q)
assert G.reduce(expr)[1]==0
# E expectation for full cross orthonormal basis.
E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[:,j].T
Cb=[]
for k in [1,2]:
 Cb += [(E(0,k)+E(k,0))/s.sqrt(2),I*(E(0,k)-E(k,0))/s.sqrt(2)]
assert sum((H*H for H in Cb),s.zeros(3))==s.eye(3)+E(0,0)
# normalized block split basis, E coefficient square sum =2/3
B=[s.diag(2,-1,-1)/s.sqrt(6),s.diag(0,1,-1)/s.sqrt(2),(E(1,2)+E(2,1))/s.sqrt(2),I*(E(1,2)-E(2,1))/s.sqrt(2)]
assert sum(H[0,0]**2 for H in B)==s.Rational(2,3)
# exact weighted dominance arithmetic.
a,b,c=s.symbols('a b c',real=True)
assert s.expand(b*(c*c-a*a)-a*(c*c-b*b)-c*(b*b-a*a)-(b-a)*(c-b)*(c-a))==0
print('PASS block-cross norm identity modulo exact unit equations, cross square sum, E coordinate sum and strict triangle factor')
