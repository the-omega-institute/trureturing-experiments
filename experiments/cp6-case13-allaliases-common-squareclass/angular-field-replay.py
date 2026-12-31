import sympy as s
I=s.I;F=s.Rational
def unit(t):return s.expand((1-t*t+2*t*I)/(1+t*t))
a,b=unit(F(1,5)),unit(F(1,6))
c=s.simplify(I/(a*b)).expand(complex=True)
angles=[a,b,c,a,b,c]
assert all(s.re(x)>0 and s.im(x)>0 for x in angles)
assert s.expand(s.prod(angles))==-1
assert all(s.expand(s.prod(angles[(i+j)%6]for j in range(3)))==I for i in range(6))
S0=s.eye(6)
for i in range(6):
 S0[i,(i+1)%6]=S0[(i+1)%6,i]=-s.re(angles[i])
 S0[i,(i+2)%6]=S0[(i+2)%6,i]=s.re(s.expand(angles[i]*angles[(i+1)%6]))
D=s.diag(1,2,3,4,5,7);d=s.Matrix(D.diagonal()).T
S=D*S0*D
R=s.zeros(6)
for j in range(6):
 R[(j-1)%6,j]=s.im(angles[j])/D[(j-1)%6,(j-1)%6]
 R[j,j]=s.im(s.expand(angles[(j-1)%6]*angles[j]))/D[j,j]
 R[(j+1)%6,j]=s.im(angles[(j-1)%6])/D[(j+1)%6,(j+1)%6]
cols=[];Csum=s.zeros(6)
for j in range(6):
 a,b=j+1,j+2
 col=a*R[:,j]+b*R[:,(j+1)%6]
 assert (col.T*S*col)[0]==0 and all(x>=0 for x in S*col)
 supp=[(j-1)%6,j,(j+1)%6,(j+2)%6]
 assert S.extract(supp,supp).rank()==2 and S.extract(supp,supp).is_positive_semidefinite
 # exact convex weights, with each strictly positive and adding to one
 for k in (j,(j+1)%6):
  weights=(a*R[k,j]/col[k],b*R[k,(j+1)%6]/col[k])
  assert all(0<x<1 for x in weights) and sum(weights)==1
 B=s.diag(*col)
 C=B*S*B
 assert C.is_positive_semidefinite and C*s.ones(6,1)==s.zeros(6,1)
 Csum+=C;cols.append(col)
A=sum((c*c.T for c in cols),s.zeros(6))
assert A.rank()==6 and A.multiply_elementwise(S)==Csum
L=A.multiply_elementwise(S0)
assert L.is_positive_semidefinite and L*d==s.zeros(6,1) and L.rank()==5
assert Csum.rank()==5 and Csum.nullspace()==[s.ones(6,1)]
assert s.Matrix.hstack(*L.nullspace()).rank()==1
assert all(x.is_Rational for x in L)
print("PASS actual six mixed arcs; local support PSD rank2, positive two-endpoint weights, max-principle kernel rank5, recovered rational scales")
