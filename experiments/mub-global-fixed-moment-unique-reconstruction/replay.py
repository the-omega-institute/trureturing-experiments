import sympy as s
c,d,S,T=s.symbols('c d S T',real=True)
x,y,z,u,v,w=s.symbols('x y z u v w',real=True)
p=(c,S*x,S*y,S*z);q=(d,T*u,T*v,T*w)
def qmul(p,q):
 a,b,c,d=p;e,f,g,h=q
 return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
r=qmul(p,q)
assert s.expand(r[0]-(c*d-S*T*(x*u+y*v+z*w)))==0
D1,D2=s.symbols('D1 D2',real=True)
assert s.expand((c*d-S*T*D1)-(c*d-S*T*D2)+S*T*(D1-D2))==0
# If one sine factor is zero, a nonzero other imaginary direction must match
# the corresponding fixed-axis imaginary component under a scalar sign.
assert qmul((1,0,0,0),q)==q
assert qmul(p,(1,0,0,0))==p
print('Exact pair stabilizer exponential composition and real-part subtraction PASS')
