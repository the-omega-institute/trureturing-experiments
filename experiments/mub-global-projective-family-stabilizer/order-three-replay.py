import sympy as s
x,y,z=s.symbols('x y z');R,P,Q=s.symbols('R P Q');r=s.Matrix([x,y,z]);e=s.ones(3,1)
G=s.Matrix([[1-x*x,x*y-z,x*z-y],[x*y-z,1-y*y,y*z-x],[x*z-y,y*z-x,1-z*z]])
J=G.adjugate()
A=-2*R**3-3*R**2+4*R*P+4*R*Q+2*R+6*P+6*Q+3
B=-R**3-2*R**2*P+2*R*P+2*R*Q+R+4*P**2+4*P*Q+2*P
C=-R**4+4*R**2*P-4*R**2*Q+R**2-4*P**2+8*P*Q-2*P+12*Q**2+6*Q
Delta=(1+2*Q-R*R+2*P)**2
replace={R:x+y+z,P:x*y+y*z+z*x,Q:x*y*z}
for actual,want in [((e.T*J*e)[0],A),((r.T*J*e)[0],B),((r.T*J*r)[0],C),(G.det(),Delta)]:
 assert s.expand(actual-want.subs(replace))==0
f=P*A*(A*C-B*B)+Delta*(A*A*P-2*A*B*R+3*B*B)
fact=R*(2*Q-R**2+R+1)**3*(96*Q*R+72*Q+16*R**4-24*R**3-24*R**2+12*R+9)/2
assert s.expand(f.subs(P,R/2)-fact)==0
q=-(16*R**4-24*R**3-24*R**2+12*R+9)/(24*(4*R+3))
t=s.symbols('t')
assert s.cancel(s.discriminant(t**3-R*t**2+R*t/2-q,t)+(2*R-3)**2*(8*R**3-18*R-9)**2/(192*(4*R+3)**2))==0
assert s.cancel(1+2*q-R**2+R+(2*R+3)*(8*R**3-18*R-9)/(12*(4*R+3)))==0
# Exact mod3 frequency mapping is bijective.
assert len({((j-i)%3,(-j-i)%3) for i in range(3) for j in range(3)})==9
print('Exact adjugate, symmetric elimination, discriminant, and Fourier frequency controls PASS')
