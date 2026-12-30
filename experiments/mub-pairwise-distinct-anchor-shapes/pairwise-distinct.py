import sympy as s
C,S,p,t,u,k,r,z,e=s.symbols('C S p t u k r z e',real=True);R=s.sqrt(2)
Z=s.diag(2,-1,-1)
P=s.Matrix([[0,1,0],[1,-C/R,-S/R],[0,-S/R,C/R]])
Q=s.Matrix([[0,0,1],[0,-S/R,C/R],[1,C/R,S/R]])
comm=lambda A,B:A*B-B*A
sk=lambda a,b,c:s.Matrix([[0,a,b],[-a,0,c],[-b,-c,0]])
red=lambda a:s.expand(a.subs(C**2,1-S**2))
def check(A,B):assert all(red(s.simplify(x))==0 for x in A-B)
check(comm(Z,P),sk(3,0,0));check(comm(Z,Q),sk(0,3,0));check(comm(P,Q),s.zeros(3))
def invn(M):
 N=M.copy()
 for i in (0,1):
  N[i,2]/=p;N[2,i]/=p
 return N
PP,QQ=invn(P),invn(Q)
check(comm(Z,PP),sk(3,0,0));check(comm(Z,QQ),sk(0,3/p,0));check(comm(PP,QQ),sk(S*(1-p*p)/(R*p*p),0,0))
# Endpoint Cartan commutator.
a,b,c,d=s.symbols('a b c d')
H=Z+s.Matrix([[0,0,a],[0,0,b],[a,b,0]])
K=P.subs({S:0,C:e})+s.Matrix([[0,0,c],[0,0,d],[c,d,0]])
assert s.simplify(comm(H,K)-sk(a*d-b*c+3,a*e/R-b+3*c,-a+R*b*e))==s.zeros(3)
# Triple rotation of graph lower spin representation, using complex unit rotation.
I=s.I;w=C+I*S;co,si=s.symbols('co si',real=True)
lower=-(w)*(co-I*si)
assert s.expand(lower*(co-I*si)**2+w*(co-I*si)**3)==0
# P/Q trace norms and cross real/imaginary axial coefficients at aligned frame.
assert red(s.trace(P*P)-3)==0 and red(s.trace(Q*Q)-3)==0 and red(s.trace(P*Q))==0
assert s.trace(Z*P)==0 and s.trace(Z*Q)==0 and s.trace(Z*Z)==6
lam=S*t*t/(3*R);lam2=S*u*u/(3*R)
assert s.simplify((3+6*lam*lam2+k*t*u*(2+C*C)).subs({C:0,S:1})-(3+t*t*u*u/3+2*k*t*u))==0
assert s.simplify((3+t*t*u*u/3+2*k*t*u).subs(u,-3/(k*t))-(3/k**2-3))==0
print('Exact real complement commutators, inverse scaling, endpoint and aligned cross contradiction PASS')
