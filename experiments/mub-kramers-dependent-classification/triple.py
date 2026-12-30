import sympy as s
u=s.symbols('u0:3',real=True);v=s.symbols('v0:3',real=True);w=s.symbols('w0:3',real=True)
U,V,W=map(s.Matrix,(u,v,w))
# Pure-quaternion product uv = (-dot, cross), residual X/sqrt3 + uv/3.
scalar=-U.dot(V)/3
imag=W/s.sqrt(3)+U.cross(V)/3
norm=s.expand(scalar**2+imag.dot(imag))
expected=W.dot(W)/3+U.dot(U)*V.dot(V)/9+2*W.dot(U.cross(V))/(3*s.sqrt(3))
assert s.expand(norm-expected)==0
# Re(conj w * uv) equals w dot (u cross v).
assert s.expand(W.dot(U.cross(V)))==s.expand(s.Matrix.hstack(U,V,W).det())
print('PASS exact residual norm and scalar triple product')
