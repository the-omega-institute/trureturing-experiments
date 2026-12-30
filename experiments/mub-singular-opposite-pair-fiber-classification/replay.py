import sympy as S
a,b=S.symbols('a b',positive=True);c=a+b
assert S.simplify(-(a/b+b/a)+(b/c+c/b)+(c/a+a/c))==3
a,b,c=S.symbols('a b c',positive=True)
assert S.det(S.Matrix([[b,0,c],[a,c,0],[0,b,a]]))==2*a*b*c
I=S.I
def cyc(u,v,w):return S.Matrix([[0,u,S.conjugate(w)],[S.conjugate(u),0,v],[w,S.conjugate(v),0]])
D1=S.diag(1,-1,0)/S.sqrt(2);D2=S.diag(1,1,-2)/S.sqrt(6)
A=[D1,D2,cyc(1,1,1)/S.sqrt(6),cyc(I,I,I)/S.sqrt(6)]
B=[cyc(1,-1,0)/2,cyc(1,1,-2)/S.sqrt(12),cyc(I,-I,0)/2,cyc(I,I,-2*I)/S.sqrt(12)]
q=S.Matrix([[-1,S.Rational(1,2),S.Rational(1,2)],[S.Rational(1,2),S.Rational(1,2),S.Rational(1,2)],[S.Rational(1,2),S.Rational(1,2),S.Rational(1,2)]])/S.sqrt(3)
h=I*S.Matrix([[0,1,1],[-1,0,0],[-1,0,0]])/2
r=S.Matrix([0,1,-1])/S.sqrt(2)
R=(I*(q*h-h*q)/S.sqrt(2)).applyfunc(S.simplify)
for X in [q,h,R]:
 assert X*r==S.zeros(3,1)
 assert S.trace(X*X)==1 and S.trace(X)==0
assert S.trace(q*h)==0
assert (I*(R*q-q*R)-S.sqrt(2)*h).applyfunc(S.simplify)==S.zeros(3)
assert (I*(R*h-h*R)+S.sqrt(2)*q).applyfunc(S.simplify)==S.zeros(3)
for X in A:
 Y=X-S.trace(X*q)*q
 K=(I*(R*Y-Y*R)).applyfunc(S.simplify)
 for Z in B+[q]:assert S.simplify(S.trace(Z*K))==0
print('PASS: signed triangle trace identity, full-support linear determinant, 3 Pauli unit directions, literal rotations, 20 hyperplane invariance contractions')
