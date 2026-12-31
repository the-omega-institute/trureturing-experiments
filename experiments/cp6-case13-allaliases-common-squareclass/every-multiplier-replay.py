import sympy as s
I=s.I;F=s.Rational
unit=lambda t:s.expand((1-t*t+2*t*I)/(1+t*t))
angles=[unit(F(1,5)),unit(F(1,6)),unit(F(1,7))]*2
cm=lambda xs:s.expand(s.prod(xs))
eta=cm(angles[:3]);zeta=cm(angles)
assert s.im(zeta)!=0 and s.simplify(eta**2-zeta)==0
assert all(s.re(x)>0 and s.im(x)>0 for x in angles)
# first half total <pi/2: exact positive real and imaginary, each small angle from half tangent
assert s.re(eta)>0 and s.im(eta)>0
D=s.diag(1,2,3,2,6,12);d=s.Matrix(D.diagonal()).T
r=[D[j+3,j+3]/D[j,j]for j in range(3)]
Z=s.symbols('z',nonzero=True);V=s.zeros(6)
for j in range(6):
 for delta,t in [(-1,s.im(angles[j])),(0,s.im(cm([angles[(j-1)%6],angles[j]]))),(1,s.im(angles[(j-1)%6]))]:
  i=(j+delta)%6;V[i,j]=t/D[i,i]*Z**((i-j-delta)//6)
V0=V.subs(Z,1)
S0=s.eye(6)
for i in range(6):
 S0[i,(i+1)%6]=S0[(i+1)%6,i]=-s.re(angles[i])
 S0[i,(i+2)%6]=S0[(i+2)%6,i]=s.re(cm([angles[i],angles[(i+1)%6]]))
 S0[i,(i+3)%6]=S0[(i+3)%6,i]=-s.re(eta)
S=D*S0*D
w=s.Matrix([d[i]*(-1)**i*cm(angles[:i])for i in range(6)])
assert (V.subs(Z,1/zeta).T*w).applyfunc(s.simplify)==s.zeros(6,1)
cols=[];B=[]
for j in range(6):
 v=V0[:,j]*(j+1)+V0[:,(j+1)%6]*(j+2)
 b=V[:,j]*(j+1)+V[:,(j+1)%6]*(j+2)*(1/Z if j==5 else 1)
 assert (v.T*S*v)[0]==0 and all(x>=0 for x in S*v)
 cols.append(v);B.append(b)
A=sum((v*v.T for v in cols),s.zeros(6))
M=sum((b*b.subs(Z,1/Z).T for b in B),s.zeros(6)).applyfunc(s.expand)
for i in range(3):
 terms=[s.expand(b[i]*b[i+3].subs(Z,1/Z))for b in B]
 assert {int(t.as_powers_dict().get(Z,0))for t in terms if t!=0}=={0,-1}
Q=s.zeros(6)
for i in range(3):Q[i+3,i]=1/r[i];Q[i,i+3]=r[i]/Z
Me=((M+Q*M*Q.subs(Z,1/Z).T)/2).applyfunc(s.expand)
for i in range(3):assert s.expand(Me[i,i+3]-A[i,i+3]*(1+1/Z)/2)==0
assert (Me.subs(Z,1/Z)-Me.T).applyfunc(s.expand)==s.zeros(6)
# rational coefficients and exact Laurent degree via interpolation of determinant.
assert all(v.is_Rational for v in Me.subs(Z,1))
# determinant via multiplied polynomial matrix, compute Laurent polynomial exactly.
f=s.cancel(Me.det(method='domain-ge'));terms=s.Add.make_args(s.expand(f))
assert all(x.as_coeff_exponent(Z)[0].is_Rational for x in terms)
assert all(abs(x.as_coeff_exponent(Z)[1])<=3 for x in terms)
assert s.simplify(f.subs(Z,1/zeta))==0
assert s.simplify(f.subs(Z,1))!=0
Mz=M.subs(Z,zeta).applyfunc(s.simplify);Ez=Me.subs(Z,zeta).applyfunc(s.simplify)
assert (Mz*w).applyfunc(s.simplify)==s.zeros(6,1)
assert (Ez*w).applyfunc(s.simplify)==s.zeros(6,1)
assert Mz.rank()==5 and Ez.rank()==5
assert all(s.simplify(w[i+3]/w[i]+eta*r[i])==0 for i in range(3))
assert all(s.simplify(abs(w[i+3]/w[i])**2-r[i]**2)==0 for i in range(3))
assert (zeta+1/zeta).simplify().is_Rational
print("PASS genuine nonreal all-three aliases, Laurent symmetrization opposite sums, reciprocal determinant degree",max(abs(x.as_coeff_exponent(Z)[1])for x in terms),"rank generic6 at z=1, rank at zeta",Mz.rank(),"cosTheta rational")
