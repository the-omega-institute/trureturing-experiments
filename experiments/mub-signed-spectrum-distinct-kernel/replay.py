import sympy as s
r,d,z,a,b=s.symbols('r d z a b',real=True);I=s.I
H=I*s.Matrix([[0,-1,0],[1,0,0],[0,0,0]])/s.sqrt(2)
Hp=I*s.Matrix([[0,0,-1],[0,0,0],[1,0,0]])/s.sqrt(2)
V=s.Matrix([[r,0,0],[0,-s.Rational(1,3)-r,z],[0,z,s.Rational(1,3)]])
assert (H*V/2+V*H/2+H/6-z*Hp/2).applyfunc(s.simplify)==s.zeros(3)
x,y,k=s.symbols('x y k',real=True)
h=s.diag(x,y,-x-y);p2=s.trace(h*h);p3=s.trace(h**3);W=h*h-p2*s.eye(3)/3
assert (h*W-p2*h/6-p3*s.eye(3)/3).applyfunc(s.expand)==s.zeros(3)
# exact m,E,n row-phase matrix square entries (phases represented by formal variables)
p,q,w,l,C,S,Cp,Sp=s.symbols('p q w l C S Cp Sp',real=True)
A=s.Matrix([[r,w*(C+I*S),0],[w*(C-I*S),p,q],[0,q,d]])
B=-s.Matrix([[r,l*w*(Cp+I*Sp),0],[l*w*(Cp-I*Sp),p,q],[0,q,d]])
M=A*A+B*B
assert s.expand(M[0,1]-(r+p)*w*(C+I*S+l*(Cp+I*Sp)))==0
assert s.expand(M[0,2]-w*q*(C+I*S+l*(Cp+I*Sp)))==0
assert s.expand(M[1,2]-2*q*(p+d))==0
# star zero ray lies in L (m,n), for nonzero w,q.
R=s.Matrix([[0,w,0],[w,0,q],[0,q,0]])
assert R*s.Matrix([q,0,-w])==s.zeros(3,1)
print('PASS exact Jordan projection, cross phase moments, and actual zero-eigenline support')
