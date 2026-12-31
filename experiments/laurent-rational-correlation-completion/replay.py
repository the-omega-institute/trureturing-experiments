import sympy as s
from itertools import combinations
R=s.sqrt(5)
rows=["1 ? 0 0 0 0 1 ? ?","? 5 0 0 0 0 ? 5 5","0 0 3 ? 1 1 4 ? -1","0 0 ? 3 1 1 ? -3 -1","0 0 1 1 3 ? 4 -1 ?","0 0 1 1 ? 3 ? -1 -3","1 ? 4 ? 4 ? 9 1 3","? 5 ? -3 -1 -1 1 8 6","? 5 -1 -1 ? -3 3 6 8"]
P=[r.split() for r in rows]
assert all(P[i][j]==P[j][i] for i in range(9) for j in range(9))
known={(i,j):int(P[i][j]) for i in range(9) for j in range(i,9) if P[i][j]!='?'}
free=[(i,j) for i in range(9) for j in range(i,9) if P[i][j]=='?']
assert len(known)==35 and len(free)==10 and all((i,i) in known for i in range(9))
B=s.Matrix([[1,R,0,0,0,0],[R,5,0,0,0,0],[0,0,3,R-2,1,1],[0,0,R-2,3,1,1],[0,0,1,1,3,R-4],[0,0,1,1,R-4,3]])
C=s.Matrix([[1,0,0,0,0,0,1,0,0],[0,1,0,0,0,0,0,1,1],[0,0,1,0,0,0,1,0,0],[0,0,0,1,0,0,0,-1,0],[0,0,0,0,1,0,1,0,0],[0,0,0,0,0,1,0,0,-1]])
G=(C.T*B*C).applyfunc(s.expand)
assert all(G[i,j]==v for (i,j),v in known.items())
assert all(not G[i,j].is_Rational for i,j in free)
# Congruence on lower four coordinates, integer plus/minus instead of normalized.
U=s.Matrix([[1,0,1,0],[1,0,-1,0],[0,1,0,1],[0,1,0,-1]])
assert U.det()!=0
D=s.diag(s.Matrix([[R+1,2],[2,R-1]]),5-R,7-R)
assert s.simplify(U.T*B[2:,2:]*U-2*D)==s.zeros(4)
assert s.expand((R+1)*(R-1)-4)==0 and R-1>0 and 5-R>0 and 7-R>0
assert B[:2,:2]==s.Matrix([1,R])*s.Matrix([[1,R]])
assert C[:,:6]==s.eye(6) and B.rank()==4 and G.rank()==4
assert B.is_positive_semidefinite and G.is_positive_semidefinite
# All possible completion entries treated as independent formal variables.
X=s.zeros(9)
vars=s.symbols('v:'+str(len(free)))
for (i,j),v in list(known.items())+list(zip(free,vars)):X[i,j]=X[j,i]=v
rels=[s.Matrix([-1,0,-1,0,-1,0,1,0,0]),s.Matrix([0,-1,0,1,0,0,0,1,0]),s.Matrix([0,-1,0,0,0,1,0,0,1])]
# For any PSD completion these zero-norm vectors must lie in the kernel.
assert all((k.T*X*k)[0]==0 for k in rels)
eqs=[v for k in rels for v in X*k]
sol=s.linsolve(eqs,vars)
assert len(sol)==1
gparam=s.symbols('x')
param=(C.T*B.subs(R,gparam)*C).applyfunc(s.expand)
expected=tuple(param[i,j] for i,j in free)
assert sol==s.FiniteSet(tuple(s.expand(t.subs(gparam,vars[0])) for t in expected)) or all(s.expand(v.subs(dict(zip(vars,expected))))==0 for v in eqs)
# Direct exact linear elimination: the kernel equations have rank 9 in 10 unknowns,
# hence the displayed one-parameter line is the entire set of candidate completions.
L,rhs=s.linear_eq_to_matrix(eqs,vars)
assert L.rank()==9
assert all(s.expand(v.subs(dict(zip(vars,expected))))==0 for v in eqs)
assert expected[0]==gparam
upper=param[:2,:2];lower=(U.T*param[2:6,2:6]*U/2)[:2,:2]
assert upper.det()==5-gparam**2
assert lower==s.Matrix([[gparam+1,2],[2,gparam-1]]) and lower.det()==gparam**2-5
assert lower[1,1]==gparam-1
print('PASS 35 literal specified integers, 10 free entries, zero-norm kernel identities 3, linear equation rank',L.rank(), 'unique parameter x, exact PSD completion rank',G.rank())
print('All admissible PSD completions force x=sqrt(5); all 10 free entries irrational.')

# Same counterexample with unit diagonal and one shared rational anchor.
dd=[known[i,i] for i in range(9)]
kk=[s.Rational(2,1+d) for d in dd];cc=[s.Rational(1-d,1+d) for d in dd]
assert all(k*k*d+c*c==1 for k,c,d in zip(kk,cc,dd))
K=s.diag(*kk);cv=s.Matrix(cc)
H=K*G*K+cv*cv.T
H=H.row_join(cv).col_join(cv.T.row_join(s.Matrix([[1]])))
assert H.is_positive_semidefinite and H.rank()==5
assert all(H[i,i]==1 for i in range(10))
assert all(H[i,j]==kk[i]*kk[j]*a+cc[i]*cc[j] for (i,j),a in known.items())
assert all(H[i,9]==cc[i] for i in range(9))
assert ((K.inv()*(H[:9,:9]-cv*cv.T)*K.inv())-G).applyfunc(s.simplify)==s.zeros(9)
print('PASS unit-diagonal 10x10 rational partial correlation mask; 10 free irrational entries; exact rank',H.rank())
