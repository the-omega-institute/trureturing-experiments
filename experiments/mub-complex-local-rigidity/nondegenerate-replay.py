import sympy as s
x,y,k,l=s.symbols('x y k l',real=True);R=s.sqrt(3);I=s.I;w=(-1+I*R)/2
B=s.Integer(1);D=x+I*y;A=s.conjugate(w)*(-s.Rational(1,2)+I*k);C=w*D*(-s.Rational(1,2)+I*l)
P=w*A-B;Q=s.conjugate(w)*C-D;E=C-A-D+B;F=B+w*D
f=s.expand_complex(2*s.re((C-A)*s.conjugate(D-B))+(D-B)*s.conjugate(D-B)).expand()
g=s.expand_complex((A+w*C)*s.conjugate(A+w*C)-F*s.conjugate(F)).expand()
qa=4*(x*x-x+y*y+R*y+1);qb=-4*R*(x*x-2*x+y*y);qc=3*(x*x-3*x+y*y-R*y+3)
assert s.expand(s.resultant(f,g,k)-y*y*(qa*l*l+qb*l+qc))==0
assert s.expand(qb*qb-4*qa*qc+48*(R*(x-1)-y)**2)==0
assert qc.subs({x:s.Rational(1,2),y:-R/2})==12
lv=R*(2*x-3)/(2*(2*x-1));gv=((2*k*(2*x-1)-R)**2+36*(x-1)**2)/(4*(2*x-1)**2)
assert s.cancel(g.subs({y:R*(x-1),l:lv})-gv)==0
assert s.expand(f.subs(y,0)+(x-1)*(2*R*k+2*R*l*x-3*x+3)/2)==0
assert s.expand(g.subs(y,0)-((k+l*x)**2-3*(x-1)**2/4))==0
mat=s.Matrix([[-s.im(E*s.conjugate(P)),s.im(E*s.conjugate(Q))],[s.re(F*s.conjugate(P)),s.re(F*s.conjugate(w*Q))]])
aa=4*R*(x*x-x+1);bb=-12*x*x+24*x;cc=3*R*(x*x-3*x+3)
assert s.expand(mat.det().subs({y:0,k:R*(x-1)/2-l*x})-3*x*x*(aa*l*l+bb*l+cc)/8)==0
assert s.expand(bb*bb-4*aa*cc+432*(x-1)**2)==0
assert s.expand((aa*l*l+bb*l+cc).subs(x,1)-R*(2*l+R)**2)==0
assert s.simplify(A.subs(k,R/2)-1)==0
assert s.simplify(C.subs({x:1,y:0,l:-R/2})-1)==0
print('Exact even resultant, exceptional square, odd Jacobian determinant and sole degeneracy PASS')
