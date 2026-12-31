import sympy as s
t=s.sqrt(5)
J=s.diag(*[s.Matrix([[0,1],[1,0]])]*3)
B0=s.Matrix([[1744,53,160,-140,-1092,120],[53,76,68,-13,-120,51],[160,68,224,-165,232,106],[-140,-13,-165,32,200,8],[-1092,-120,232,200,1312,-167],[120,51,106,8,-167,64]])
V=s.Matrix([[0,1],[5-t,0],[t,-1-t],[-10-2*t,-2*t],[t,2],[-10+2*t,5-t]])
Vp=V.xreplace({t:-t})
L=s.Matrix([[10,2],[-34,-14],[-1,1],[-4,-2],[6,0],[0,6]])
P=V.row_join(Vp).row_join(L)
simpl=lambda M:M.applyfunc(s.simplify)
assert simpl(B0*V+93*t*J*V)==s.zeros(6,2)
assert simpl(B0*Vp-93*t*J*Vp)==s.zeros(6,2)
assert B0*L+279*J*L==s.zeros(6,2)
assert simpl(V.T*J*Vp)==s.zeros(2)
assert simpl(V.T*J*L)==s.zeros(2)
assert simpl(Vp.T*J*L)==s.zeros(2)
Q=simpl(V.T*J*V);Qp=simpl(Vp.T*J*Vp);R=L.T*J*L
assert Q==s.Matrix([[-40*t,-10+20*t],[-10+20*t,40]])
assert Qp==s.Matrix([[40*t,-10-20*t],[-10-20*t,40]])
assert R==s.Matrix([[-672,-174],[-174,-60]])
assert s.simplify(Q.det())==-1200*t-2100
assert s.simplify(Qp.det())==1200*t-2100
assert R.det()==10044
assert Q.det()<0 and Qp[0,0]>0 and Qp.det()>0 and R[0,0]<0 and R.det()>0
assert 0<t<3
G=B0+93*t*J
assert simpl(P.T*J*P)==s.diag(Q,Qp,R)
assert simpl(P.T*G*P)==simpl(s.diag(s.zeros(2),186*t*Qp,93*(t-3)*R))
W=simpl(V*s.diag(1,t)*V.T)
miss={(0,1),(2,3),(4,5)}
assert all(W[i,j]==0 for i,j in miss)
assert simpl(G*V)==s.zeros(6,2)
assert simpl(G*W)==s.zeros(6)
assert s.simplify(s.trace(G*W))==0
assert all(any(x!=0 for x in V.row(i)) for i in range(6))
assert all((G[i,j].is_rational is False) if (i,j) in miss else G[i,j].is_Integer for i in range(6) for j in range(i,6))
assert [G[i,i+1] for i in (0,2,4)]==[53+93*t,-165+93*t,-167+93*t]
neg=[sum(int(s.sign(s.simplify(W[i,j]*G[i,j]))==-1) for j in range(6) if j!=i and j!=(i^1)) for i in range(6)]
assert neg==[2,2,3,1,4,2]
print("PASS integer order 6/rank4 PSD congruence; three irrational entries; masked rank2 stress; exact Case13 sign-degree obstruction",neg)
