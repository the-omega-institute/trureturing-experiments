import sympy as S
r,c,m,u,w,x,k,f,b,d,h = S.symbols('r c m u w x k f b d h', real=True)
p,q,z = S.symbols('p q z', real=True)
a=1+S.I*u
A=1+S.I*w
M=S.Matrix([[p,q],[q,-r-p]])
v=S.Matrix([c,z])
HC=S.Matrix([[r,a*c,a*z],[S.conjugate(a)*c,p,q],[S.conjugate(a)*z,q,-r-p]])
HD=S.Matrix([[r,A*c,A*z],[S.conjugate(A)*c,p,q],[S.conjugate(A)*z,q,-r-p]])
B=r*(v.dot(v))+(v.T*M*v)[0]
for H,K,E,F in [(HC,HD,a,A),(HD,HC,A,a)]:
 assert S.expand(S.trace(H*K)-r*r-S.trace(M*M)-2*S.re(E*S.conjugate(F))*v.dot(v))==0
 assert S.expand(S.trace(H*K*K)-r**3-S.trace(M**3)-(F*S.conjugate(F)+2*S.re(E*S.conjugate(F)))*B)==0
assert S.expand(r**3+S.trace(M**3)-3*r*M.det())==0
P=x*(1+u*u);Q=x*(1+w*w)
orig=2*P*Q-P-Q-4
reduced=S.expand(orig).subs(u*u*w*w,(1+1/x)**2)
assert S.factor(reduced-(2*x-1)*(2*x+2+x*(u*u+w*w)))==0
T=S.Matrix([[0,a/S.sqrt(2),0],[S.conjugate(a)/S.sqrt(2),0,1],[0,1,0]])
W=S.diag(h,h+1,1)-2*(h+1)*S.eye(3)/3
W[0,2]=W[2,0]=1/S.sqrt(2)
assert S.simplify(S.re(T*T)-S.trace(T*T)*S.eye(3)/3-W.subs(h,(1+u*u)/2))==S.zeros(3)
R=S.re(T)
V=S.diag(1,1,-2)
Py=S.Matrix([[2*k,0,1],[0,-2*k,0],[1,0,0]])
Pz=S.Matrix([[0,1,0],[1,0,-k],[0,-k,0]])
for P in [Py,Pz]:
 Wt=P.copy()
 for i,j in [(0,1),(0,2),(1,0),(2,0)]:Wt[i,j]*=S.sqrt(2)*k
 for N in [R,V,W]:assert S.simplify(S.trace(Wt*N))==0
g=S.Matrix([f,b,d])
assert S.expand((g.T*Py*g)[0]-2*(k*(f*f-b*b)+f*d))==0
assert S.expand((g.T*Pz*g)[0]-2*b*(f-k*d))==0
norm=S.expand((Pz*g).dot(Pz*g))
assert S.expand(norm-((1+k*k)*b*b+(f-k*d)**2))==0
assert S.expand(S.trace(Pz*Pz)-2*(1+k*k))==0
print('PASS: trace2/trace3 orthogonality, factor, centered squares, weighted nullspace, graph-axis branch equations')
