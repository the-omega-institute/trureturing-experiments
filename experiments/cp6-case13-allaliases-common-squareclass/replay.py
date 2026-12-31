import sympy as s
t=s.sqrt(2);I=s.I;F=s.Rational
# w = rational real + i sqrt2 times rational imaginary, all ties with ratio sqrt2.
w0=s.Matrix([1, -2-I*t, 1+I*t])
w=w0.col_join((-I*t*w0).applyfunc(s.expand))
U=w.applyfunc(s.re);V=(w.applyfunc(s.im)/t).applyfunc(s.simplify)
Z=s.symbols('z',nonzero=True)
U0=s.zeros(6);Vm=s.zeros(6);Vl=s.zeros(6)
for j in range(6):
 ids=[j-1,j,j+1]
 rows=[s.Matrix([[U[k%6],V[k%6]]])*(-1 if k<0 or k>=6 else 1) for k in ids]
 co=[rows[1].col_join(rows[2]).det(),rows[2].col_join(rows[0]).det(),rows[0].col_join(rows[1]).det()]
 if co[0]<0:co=[-c for c in co]
 assert all(x>0 for x in co)
 for k,c in zip(ids,co):
  i=k%6;U0[i,j]=c;Vm[i,j]=(-1 if k<0 or k>=6 else 1)*c;Vl[i,j]=Z**((i-k)//6)*c
assert U0.det()!=0
assert s.expand((w.conjugate().T*Vm)[0,0])==0
assert (w.conjugate().T*Vm).applyfunc(s.expand)==s.zeros(1,6)
# Real scale diag lengths d_i=|w_i|, opposite ratio sqrt2 and actual increasing phase dirs.
for i in range(3):
 assert s.simplify(abs(w[i+3])**2-2*abs(w[i])**2)==0
# copositive source S is local normalized planar phase:
# after d diagonal congruence the diagonal is |w_i|² and short arcs use seam correction.
S=s.zeros(6)
for i in range(6):
 S[i,i]=s.simplify(abs(w[i])**2)
 for h in (1,2):
  j=(i+h)%6;z=w[j]*(-1 if i+h>=6 else 1)
  S[i,j]=S[j,i]=s.expand(s.re(s.conjugate(w[i])*z))
# opposite entries exactly zero (tied 3-angle arcs), exactly positive angle increments:
assert all(S[i,(i+1)%6]<0 and S[i,(i+2)%6]>0 for i in range(6))
# all six mixed factors, all aliases; lifted seam alignment of center 0 when j=5.
cols=[];bt=[];bm=[]
for j in range(6):
 c=U0[:,j]*(j+1)+U0[:,(j+1)%6]*(j+2)
 q=Vl[:,j]*(j+1)+Vl[:,(j+1)%6]*(j+2)*(1/Z if j==5 else 1)
 assert (c.T*S*c)[0]==0 and all(x>=0 for x in S*c)
 cols.append(c);bt.append(q);bm.append(q.subs(Z,-1))
A=sum((c*c.T for c in cols),s.zeros(6))
M=sum((b*b.T for b in bm),s.zeros(6))
for i in range(3):
 terms=[s.expand(q[i]*q[i+3].subs(Z,1/Z)) for q in bt]
 exps={int(x.as_powers_dict().get(Z,0)) for x in terms if x!=0}
 assert len(exps)==2
assert (M*w).applyfunc(s.expand)==s.zeros(6,1)
Q=s.zeros(6)
for i in range(3):Q[i+3,i]=1/t;Q[i,i+3]=-t
assert Q**2==-s.eye(6)
assert (Q.T*w+I*w).applyfunc(s.expand)==s.zeros(6,1)
M2=(Q*M*Q.T).applyfunc(s.simplify)
Me=((M+M2)/2).applyfunc(s.simplify)
assert all(x.is_Rational for x in Me)
assert all(Me[i,i+3]==0 for i in range(3))
assert (Me*w).applyfunc(s.expand)==s.zeros(6,1)
ker=Me.nullspace()
assert all((M*k).applyfunc(s.simplify)==s.zeros(6,1) for k in ker)
for i in range(3):
 j=i+3;k=next(k for k in ker if k[j]!=0)
 recovered=-sum(M[i,l]*k[l] for l in range(6) if l!=j)/k[j]
 assert recovered==M[i,j] and recovered.is_Rational
# cycle rank dependence not a problem for outer products
G=s.Matrix.hstack(*[U0[:,i]+U0[:,(i+1)%6] for i in range(6)])
assert G.rank()==5
Qout=s.Matrix.hstack(*[(G[:,i]*G[:,i].T).reshape(36,1) for i in range(6)])
assert Qout.rank()==6
print("PASS sqrt2 opposite ratios, all three genuine aliases; A rank",A.rank(),"M rank",M.rank(),"Me rank",Me.rank(),"cycle generators rank5 / outer rank6")

# Converse certificate: all six mixed center columns give signed invertible matrix.
C=s.zeros(6)
for j in range(6):C[j,j]=j+1;C[(j+1)%6,j]=-(j+2) if j==5 else j+2
assert C.det()==s.prod(j+1 for j in range(6))+s.prod(j+2 for j in range(6))
assert Vm.rank()==4 and M.rank()==4
P=s.Matrix.hstack(*M.nullspace());assert P.cols==2
forms=[]
for i in range(3):
 p=P[i,:];q=P[i+3,:];forms.append([p[0]*q[0],p[0]*q[1]+p[1]*q[0],p[1]*q[1]])
F=s.Matrix(forms);assert F.rank()==2
h=F.nullspace()[0];H=s.Matrix([[h[0],h[1]],[h[1],h[2]]])
if H[0,0]<0:H=-H
assert H[0,0]>0 and H.det()>0 and all(x.is_Rational for x in H)
J=s.Matrix([[0,-1],[1,0]])
for i in range(3):
 p=P[i,:].T;q=P[i+3,:].T;b=J*H*p
 j=next(k for k in (0,1) if b[k]!=0);lam=q[j]/b[j]
 assert lam.is_Rational and q==lam*b
 assert s.simplify((q.T*H*q)[0]/(p.T*H*p)[0])==lam**2*H.det()==2
# Totally-real Galois stress trace via sqrt2 conjugation.
W=s.re(w*w.conjugate().T).applyfunc(s.simplify)
Wc=W.xreplace({t:-t});Wbar=(W+Wc).applyfunc(s.simplify)
assert W.is_positive_semidefinite and Wc.is_positive_semidefinite and all(x.is_Rational for x in Wbar)
assert all(Wbar[i,i]>0 for i in range(6)) and M*Wbar==s.zeros(6)
print("PASS converse signed cycle determinant, rational 2D kernel metric rank2 constraints, all ratios squareclass, totally-real trace stress")
