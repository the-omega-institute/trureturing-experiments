import sympy as s
a,b=s.symbols('a b',real=True)
H=s.diag(a,b,-a-b)
p2=s.trace(H**2);p3=s.trace(H**3)
assert s.expand(s.trace(H**4)-p2*p2/2)==0
assert s.expand(s.trace(H**6)-(p2**3/4+p3**2/3))==0
W=H**2-p2*s.eye(3)/3
assert s.expand(s.trace(W**2)-p2*p2/6)==0
assert s.expand(s.trace(W**3)-(p3*p3/3-p2**3/36))==0 # p2=.5 gives -1/288
# Discriminant exact inequality and equality repeated.
assert s.expand(p2**3/2-3*p3**2-(a-b)**2*(2*a+b)**2*(a+2*b)**2)==0
# Actual H cross, V fixed diagonal. Allow any complex phase with squared modulus 1/2.
r,v,z=s.symbols('r v z',real=True)
X=s.Matrix([[0,r+s.I*v,0],[r-s.I*v,0,0],[0,0,0]])
V=s.diag(-s.Rational(1,6)+1/(2*s.sqrt(3)),-s.Rational(1,6)-1/(2*s.sqrt(3)),s.Rational(1,3))
assert s.simplify(s.trace(V))==0 and s.simplify(s.trace(V*V))==s.Rational(1,3)
assert s.simplify(s.trace(V**3))==-s.Rational(1,18)
assert s.simplify(s.expand(s.trace((X+z*V)**3)+z*(r*r+v*v)+z**3/18))==0
k=s.symbols('k',real=True)
split=s.expand(-8*2*(-s.Rational(1,288)+k*k/3))
assert s.solve(split+s.Rational(1,18),k)==[-s.sqrt(3)/12,s.sqrt(3)/12]
print('PASS exact traceless fourth/sixth moments, centered-square cube, discriminant, actual mixed-endpoint cubic and repeated-spectrum equality')
