"""Exact 12-class model of the four-point radial graph (sympy).  README section 2.
Rays: the 12 native rays with integer representatives 2e_i and (1,+-1,+-1,+-1) (squared norm 4).
Relation of two rays: 0 = same ray (|<a,b>| = 4), 1 = different cosets (|<a,b>| = 2),
2 = same coset, different rays (<a,b> = 0).  A terminal triple t = (t1,t2,t3) has the relation class
r = (r12, r13, r23).  Arm a joins the hidden point h to terminal t_a with weights (x_a, 1, z_a) on the three
relations.  The class sum s_r = sum_h prod_a arm_a(rel(h, t_a)) depends only on r (asserted below).
Output gmodel.pkl: {'CL': sorted classes, 'n': class counts n_r, 's': class sums s_r (sympy expressions)}.
Exact checks: the class counts, sum_r n_r s_r = 12 prod_a (x_a + 3 z_a + 8), s_r = 12 for constant arms,
rank [1, phi] = 7, and the five rows CK of the log-multipliers L (orthogonal to 1 and to the six indicators,
CK[k][r_j] = delta_kj on the classes r_1..r_5)."""
import itertools, sympy as sp, pickle
R=[tuple(2 if j==i else 0 for j in range(4)) for i in range(4)]+[(1,)+s for s in itertools.product([1,-1],repeat=3)]
def rel(a,b): return {4:0,2:1,0:2}[abs(sum(p*q for p,q in zip(R[a],R[b])))]
xs=sp.symbols('x1:4'); zs=sp.symbols('z1:4')
Wt=[[xs[a],1,zs[a]] for a in range(3)]
S={}; cnt={}
for t in itertools.product(range(12),repeat=3):
    r=(rel(t[0],t[1]),rel(t[0],t[2]),rel(t[1],t[2]))
    s=sp.expand(sum(Wt[0][rel(h,t[0])]*Wt[1][rel(h,t[1])]*Wt[2][rel(h,t[2])] for h in range(12)))
    if r in S: assert sp.expand(S[r]-s)==0
    else: S[r]=s
    cnt[r]=cnt.get(r,0)+1
CL=sorted(S)
print(len(CL))
for r in CL: print(r,cnt[r],sp.factor(S[r]))
tot=sp.expand(sum(cnt[r]*S[r] for r in CL))
print('total',sp.factor(tot))
# exact checks used in README section 2
assert cnt=={(0,0,0):12,(0,1,1):96,(1,0,1):96,(1,1,0):96,(0,2,2):36,(2,0,2):36,(2,2,0):36,
             (1,1,1):384,(1,1,2):288,(1,2,1):288,(2,1,1):288,(2,2,2):72}
assert sp.expand(tot-12*sp.prod([xs[a]+3*zs[a]+8 for a in range(3)]))==0
ONE={**{x:1 for x in xs},**{z:1 for z in zs}}
assert all(S[r].subs(ONE)==12 for r in CL)
PHI1=sp.Matrix([[1]+[int(r[p]==0) for p in range(3)]+[int(r[p]==2) for p in range(3)] for r in CL])
assert PHI1.rank()==7
ix=CL.index; D=ix((1,1,1))
sdd=[ix(r) for r in [(0,1,1),(1,0,1),(1,1,0)]]; cdd=[ix(r) for r in [(2,1,1),(1,2,1),(1,1,2)]]
spcc=[ix(r) for r in [(0,2,2),(2,0,2),(2,2,0)]]
def row(num,den):
    c=[0]*12
    for r in num: c[r]+=1
    for r in den: c[r]-=1
    return c
CK=[row([ix((0,0,0)),D,D],sdd)]
for p in range(3):
    q=[0,1,2]; q.remove(p); CK.append(row([spcc[p],D,D],[sdd[p],cdd[q[0]],cdd[q[1]]]))
CK.append(row([ix((2,2,2)),D,D],cdd))
RK=[ix(r) for r in [(0,0,0),(0,2,2),(2,0,2),(2,2,0),(2,2,2)]]
for k in range(5):
    assert all(sum(CK[k][i]*PHI1[i,j] for i in range(12))==0 for j in range(7))
    assert [CK[k][i] for i in RK]==[int(j==k) for j in range(5)]
print('model checks: counts, total, constant arms, rank 7, CK rows: ok')
pickle.dump({'CL':CL,'n':[cnt[r] for r in CL],'s':[S[r] for r in CL]},open('gmodel.pkl','wb'))
