import sympy as s
from fractions import Fraction as Q
r,z=s.symbols('r z', positive=True)
B=s.log(s.cosh(r)*s.cosh(z)+s.sinh(r))
D=1/(s.sinh(r)*(s.cosh(r)*s.cosh(z)+s.sinh(r)))
assert s.simplify((s.coth(r)*s.diff(B,r)-1-D).rewrite(s.exp))==0
assert s.simplify(D*s.sinh(r)*s.cosh(r)-1/(s.cosh(z)+s.tanh(r)))==0
# Lorentz y + sinh r * u lies on axis, z' formula.
X=s.Matrix([s.cosh(r)*s.cosh(z),s.cosh(r)*s.sinh(z),s.sinh(r)])
u=s.Matrix([1,0,-1]); Y=X+s.sinh(r)*u
assert Y[2]==0
assert s.simplify(Y[1]/Y[0]-s.sinh(z)/(s.cosh(z)+s.tanh(r)))==0
w=s.symbols('w', positive=True)
c=1-2*w
m=(1+c)/2; ez2=(1+c+c*c)/3
assert s.factor(w*(ez2-m*m)-w**3/3)==0
assert s.factor(w*(1-ez2)/2-(w*w-2*w**3/3))==0
# Exact rational eigenvalue box majorization determinant.
panels=0
for n in range(2,21):
    for b in range(0,n):
        for a in range(b,n+1):
            for l1 in range(b,a+1):
                for l2 in range(b,a+1):
                    l3=2*a+b-l1-l2
                    if not b<=l3<=a: continue
                    assert (n-l1)*(n-l2)*(n-l3)>=(n-a)**2*(n-b)
                    panels+=1
print('PASS shadow Hessian, Lorentz crossing, exact covariance identities;',panels,'eigenvalue-box panels')
