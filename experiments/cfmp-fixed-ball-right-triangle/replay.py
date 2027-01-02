# Exact symbolic angle inverse, normalized area vector fixture, and cap areas.
import sympy as S
A,B,a,b,t,x,y=S.symbols('A B a b t x y', positive=True)
D=A+B-1
aa=D/A;bb=D/B
s=[(1-a)/2,(1-b)/2,(a+b)/4,(a+b)/4]
assert S.simplify(sum(s)-1)==0
assert S.simplify(1-2*s[0]-a)==0 and S.simplify(1-2*s[1]-b)==0
Q=S.diag(1,-a,-b); Qi=Q.inv()
u,v,w=[S.Matrix(z) for z in [(0,1,0),(0,0,1),(1,-1,-1)]]
d=lambda p,q:(p.T*Qi*q)[0]
assert d(u,v)==0
for p, target in [(u,A),(v,B)]:
    expr=d(p,w)**2/(d(p,p)*d(w,w)); assert S.cancel(expr.subs({a:aa,b:bb})-target)==0
assert S.simplify((t*t-(1-2*s[0])*x*x-(1-2*s[1])*y*y)-(t*t-a*x*x-b*y*y))==0
assert (aa.subs({A:S.Rational(1,2),B:S.Rational(3,4)}),bb.subs({A:S.Rational(1,2),B:S.Rational(3,4)}))==(S.Rational(1,2),S.Rational(1,3))
vv=[S.Matrix(z) for z in [(3*S.sqrt(55)/4,0,S.Rational(9,4)),(-3*S.sqrt(55)/4,0,S.Rational(23,4)),(0,3,-4),(0,-3,-4)]]
assert sum(vv,S.zeros(3,1))==S.zeros(3,1)
assert [S.sqrt(p.dot(p)) for p in vv]==[6,8,5,5]
assert S.Matrix.hstack(*vv).rank()==3
assert [i.subs({a:S.Rational(1,2),b:S.Rational(1,3)}) for i in s]==[S.Rational(j,24) for j in [6,8,5,5]]
print('PASS exact normalized face coefficients, dual angle inversion, balanced spanning area-vector (2,4,6) fixture')
