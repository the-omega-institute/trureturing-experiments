import sympy as s
I=s.I
N=lambda x:s.simplify(s.expand_complex(s.expand(x)))
def qm(p,q):
    a,b=p;c,d=q
    return N(a*c-b*s.conjugate(d)),N(a*d+b*s.conjugate(c))
c,h,C,H,x,y=s.symbols('c h C H x y',real=True)
z=qm(qm((c,I*h),(x+I*y,0)),(C,-I*H))[0]
assert N(z-((c*C+h*H)*x+I*(c*C-h*H)*y))==0
# exact theta and pi-theta half-angle interchange
assert N(z.subs({C:h,H:c})-2*c*h*x)==0
assert N(z.subs({C:c,H:h})-((c*c+h*h)*x+I*(c*c-h*h)*y))==0
# rank six exact coefficient diagonal, two mixed imaginary zeros
for cc,hh in [(s.Rational(3,5),s.Rational(4,5)),(s.Rational(5,13),s.Rational(12,13)),(s.Rational(12,13),s.Rational(5,13))]:
    lam=cc*cc-hh*hh;ss=2*cc*hh
    T=s.diag(1,1,ss,ss,1,0,0,-lam)
    assert cc*cc+hh*hh==1 and T.rank()==6
# actual cross skew kernel real L direction
u,v=s.symbols('u v',real=True)
M=s.Matrix([[0,u,v],[-u,0,0],[-v,0,0]])
assert M*s.Matrix([0,-v,u])==s.zeros(3,1)
# graph rank-one relative phase complex unitary entry and uniform product
a,b,r=s.symbols('a b r',real=True)
z=(r-1)*a*b+I*r*a*b
assert N(z*s.conjugate(z)-a*a*b*b*((r-1)**2+r*r))==0
# exact constant compression from orthogonal components, J0 norm² fixed 1/3
l,p,q=s.symbols('l p q',real=True)
assert s.expand(((-l/s.Integer(3))**2+p*p+q*q)-(l*l/9+p*p+q*q))==0
print('PASS exact quaternionic cross pairing, rank-six signed chart, cross-skew kernel and constant compression arithmetic')
