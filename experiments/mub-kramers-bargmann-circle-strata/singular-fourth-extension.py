import sympy as S
I=S.I
ar,ai,br,bi,t,u,v=S.symbols('ar ai br bi t u v',real=True)
a=ar+I*ai;b=br+I*bi;w=u+I*v
left=a*I*t-b*S.conjugate(w)
right=a*w+b*S.conjugate(I*t)
qr,qx,qy,qz=ar,ai,br,bi
# Quaternion product (ar,ai,br,bi)*(0,t,u,v)
scalar=-qx*t-qy*u-qz*v
x=qr*t+qy*v-qz*u
y=qr*u-qx*v+qz*t
z=qr*v+qx*u-qy*t
assert S.expand(left-(scalar+I*x))==0
assert S.expand(right-(y+I*z))==0
s,x0,x1=S.symbols('s x0 x1',real=True)
f=(1-s)*x0+s/2; g=(1-s)*x1+s/2
assert S.simplify(S.diff(f/g,s)-(x1-x0)/(2*g*g))==0
r0,r1,i0,i1=S.symbols('r0 r1 i0 i1',real=True)
X=r0+I*i0;Y=r1+I*i1
for sign in [1,-1]:
    assert S.expand(sign*I*X*S.conjugate(Y)+X*S.conjugate(sign*I*Y))==0
print('PASS exact actual quaternion tangent and phase-gauge differential identities')
