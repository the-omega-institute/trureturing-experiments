# Exact support and graph trace identities for the full anti-both single-swap obstruction.
import sympy as s
a,b,c=s.symbols('a b c',real=True)
d=s.symbols('d1:4',real=True)
u=s.Matrix([d[i]*s.cos(t) for i,t in enumerate((a,b,c))])
v=s.Matrix([d[i]*s.sin(t) for i,t in enumerate((a,b,c))])
g=s.Matrix([d[0]*s.cos(b+c),d[1]*s.cos(c+a),d[2]*s.cos(a+b)])
assert all(s.trigsimp(t)==0 for t in g-s.cos(a+b+c)*u-s.sin(a+b+c)*v)
C,S,A,B,D=s.symbols('C S A B D',real=True)
N=s.Matrix([[A,B,0],[B,D,0],[0,0,0]])
R1=s.Matrix([[0,C/s.sqrt(2),S/s.sqrt(2)],[C/s.sqrt(2),1,0],[S/s.sqrt(2),0,-1]])
R2=s.Matrix([[0,S/s.sqrt(2),-C/s.sqrt(2)],[S/s.sqrt(2),0,1],[-C/s.sqrt(2),1,0]])
assert s.trace(N*R1)==D+s.sqrt(2)*C*B
assert s.trace(N*R2)==s.sqrt(2)*S*B
print('Exact support identity (all angles) and both graph trace identities PASS')
