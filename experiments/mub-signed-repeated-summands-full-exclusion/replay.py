import sympy as S
a,b=S.symbols('a b',real=True)
# Centered rank-one spectrum 2/3,-1/3,-1/3
v=[S.Rational(2,3),-S.Rational(1,3),-S.Rational(1,3)]
assert sum(v)==0 and sum(x*x for x in v)==S.Rational(2,3) and sum(x**3 for x in v)==S.Rational(2,9)
n=S.symbols('n',positive=True)
assert S.factor(S.Rational(4,3)-1/(3*n)-1)==(n-1)/(3*n)
# literal repeated-projector R on two-plane, n eigenvalue fixed
A=S.sqrt((1+1/S.sqrt(3))/2);B=S.sqrt((1-1/S.sqrt(3))/2)
x=S.Matrix([A,S.I*B,0]);y=S.conjugate(x)
R=(S.sqrt(3)/2)*(x*x.conjugate().T+y*y.conjugate().T-2*S.eye(3)/3)
R=R.applyfunc(S.simplify)
assert S.simplify(S.trace(R*R)-1)==0 and S.simplify(R[2,2]+1/S.sqrt(3))==0
assert R[0,0]-R[1,1]!=0
print('PASS: centered cubic and norm, literal repeated-projector sum, inverse positivity gap')
