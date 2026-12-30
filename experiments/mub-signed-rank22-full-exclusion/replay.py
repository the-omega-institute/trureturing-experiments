import sympy as S
t=1/S.sqrt(2)
R=S.Matrix([[0,t,0],[t,0,1],[0,1,0]])
W=S.Matrix([[0,0,t],[0,1,0],[t,0,-1]])
V=S.Matrix([[1,0,-t],[0,0,0],[-t,0,-1]])
F=S.Matrix([[0,1,0],[1,0,-t],[0,-t,0]])
G=S.Matrix([[1,0,t],[0,-1,0],[t,0,0]])
for i,P in enumerate([R,W,V,F,G]):
 for j,Q in enumerate([R,W,V,F,G]):
  assert S.trace(P*Q)==(3 if i==j else 0)
assert F*G-G*F==S.Matrix([[0,-S.Rational(3,2),0],[S.Rational(3,2),0,0],[0,0,0]])
c,z,s,u,w=S.symbols('c z s u w',real=True)
a=1+S.I*u
HC=S.Matrix([[0,a*t,0],[S.conjugate(a)*t,0,1],[0,1,0]])
K=S.Matrix([[0,0,S.I*t],[0,0,0],[-S.I*t,0,0]])
H=S.Matrix([[0,S.I*t,0],[-S.I*t,0,0],[0,0,0]])
V0=V+W
h=(1+u*u)/2
assert S.simplify(HC-R-u*H)==S.zeros(3)
assert S.simplify(HC**2-S.trace(HC**2)*S.eye(3)/3-(W+(h-2)*V0/3+u*K))==S.zeros(3)
assert S.simplify((w*(1+u*u)-u*(1+w*w))/(2*(w-u))-(1-u*w)/2)==0
O=S.Matrix([[c,-z,0],[z,c,0],[0,0,1]])
def T(P):
 P=O*P*O.T
 for i,j in [(0,1),(1,0),(0,2),(2,0)]:P[i,j]*=s
 return P
C=T(R)*T(W)-T(W)*T(R)
target=[-c*(3*s*s+4*(1-s*s)*c*c)/2,-3*s*z/2,0]
for i,j,y in zip([1,2,0],[2,0,1],target):
 assert S.rem(S.expand(C[i,j]-y),z*z+c*c-1,z)==0
assert S.simplify(HC*S.Matrix([1,0,-S.conjugate(a)*t]))==S.zeros(3,1)
print('PASS: 25 Frobenius controls, nonzero complement commutator, exact centered square, phase-cancel formula, 3 weighted commutator slots, zero ray')
