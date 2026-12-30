from fractions import Fraction as Q
import sympy as s
r,t,u=s.symbols('r t u',real=True)
x,y,z=s.symbols('x y z',real=True)
G=s.Matrix([[1,-x*y,-x*z],[-x*y,1,-y*z],[-x*z,-y*z,1]])
v=s.Matrix([1,1,0])
assert s.expand((v.T*G*v)[0]-(2-2*x*y))==0
assert s.expand(G.det()-(1-x*x*y*y-x*x*z*z-y*y*z*z-2*x*x*y*y*z*z))==0
assert Q(1,4)*Q(399,100)>=Q(199,200) and Q(1,4)*Q(399,100)<1
assert Q(1,200)/(3+Q(199,100))==Q(1,998)<Q(1,900)
assert Q(7,4)**2>3 and Q(5,3)**2<3
A=3+Q(7,2)*(Q(1,3)+Q(1,900))+Q(1,900)
assert A==Q(2503,600)
d=Q(9,16)
assert d**4+2*A*d*d-3*(1-Q(1,2700))**2==Q(-2565781021,9953280000)<0
assert Q(3,26)<Q(7,20)**2
assert (Q(9,16)-Q(7,20))**2==Q(289,6400)>Q(3,100)==6*(1-Q(199,200))
print('Exact actual Gram shape comparison and asymmetric near-saturation triple nonextension rational chamber PASS')
