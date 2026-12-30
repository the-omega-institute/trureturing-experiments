import sympy as s
from itertools import product
k,v,m,u,c,a,b,R,W,U=s.symbols('k v m u c a b R W U',real=True)
m=(1+k)/2
A=m**4-m*m*v+4*m*u-v*v/12;B=(1-m)**4-(1-m)**2*v-4*(1-m)*u-v*v/12
D=-k*(1+k*k-2*v)/2-4*u
assert s.expand(B-A-D)==0
assert s.expand(D.subs({k:-k,u:-u})+D)==0
H=(72*W*R-96*U)/(128+27*R**3)
assert s.factor(W/H-3*R**2/8-(128*W+36*U*R**2)/(72*W*R-96*U))==0
F=36*(U-2*W*c)*R**2+96*(W*c*c+U*c)*R+128*(W-U*c*c)
assert s.expand((4*c*c/3-R*c)*(72*W*R-96*U)+128*W+36*U*R**2-F)==0
subs={W:a+b+c,U:a*b+a*c+b*c}
assert s.expand((U-2*W*c).subs(subs)-((a-c)*(b-c)-3*c*c))==0
assert s.rem(s.expand((U*c*c-W).subs(subs)-(a*b*c*c+a+b-c)),c**3-2,c)==0
assert s.rem(s.expand(F.subs(subs).subs(R,8*b/3)-128*(2*b**3*(a-c)+3*a*b*c*c-a+3*b+c)),c**3-2,c)==0
for e in product([-1,1],repeat=4):
 f=[s.prod(e[j] for j in range(4) if j!=i) for i in range(4)]
 assert tuple(s.prod(f)*f[i] for i in range(4))==e
for e in product([-1,1],repeat=3):
 assert (-e[0]*e[1])*(-e[0]*e[2])*(-e[1]*e[2])==-1
for p in [-1,1]:
 assert sum(s.prod(e)==p for e in product([-1,1],repeat=3))==4
print('Exact Heron difference, minimal-face quadratic and threshold, shape pair and sign inversion PASS')
