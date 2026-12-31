import sympy as s
I=s.I
F=s.Rational
Z=s.symbols('z', nonzero=True)
def unit(t): return (1-t*t+2*t*I)/(1+t*t)
a=[s.expand(unit(F(1,6))),s.expand(unit(F(6,5))),s.expand(unit(F(1,2))),s.expand(unit(F(6,5))),s.expand(unit(F(1,6))),s.expand(unit(F(1,6)))]
def cmul(ls):return s.expand(s.prod(ls))
# Each angle is in (0,pi); adjacent sums <pi, selected 3-arcs by strict cosine comparison.
assert all(s.im(t)>0 for t in a)
assert all(s.im(cmul([a[i],a[(i+1)%6]]))>0 for i in range(6))
for i in range(3):
 assert s.re(cmul(a[i:i+3]))<s.re(cmul([a[(i+3+j)%6] for j in range(3)]))
zeta=cmul(a)
# Two large angles are each π/2+2 atan(1/11); medium <1 and three small angles total <1.
# Hence π<Θ<π+4/11+2<2π by exact elementary arctangent bounds.
assert s.im(zeta)<0
phase=[cmul(a[:i]) for i in range(6)]
V=s.zeros(6);Vtw=s.zeros(6)
for j in range(6):
 for delta,v in [(-1,s.im(a[j])),(0,s.im(cmul([a[(j-1)%6],a[j]]))),(1,s.im(a[(j-1)%6]))]:
  i=(j+delta)%6;V[i,j]=v; Vtw[i,j]=v*Z**((i-j-delta)//6)
assert V.det()!=0
w=s.Matrix([(-1)**i*phase[i] for i in range(6)])
h=[s.im(a[i-1])*s.im(a[i]) for i in range(6)]
right=s.Matrix([w[i]/h[i] for i in range(6)])
assert (Vtw.subs(Z,zeta)*right).applyfunc(s.expand)==s.zeros(6,1)
assert (Vtw.subs(Z,1/zeta).T*w).applyfunc(s.simplify)==s.zeros(6,1)
# Positive rational null-vector weights of the phase span of centers 1,2,3,4.
M=s.Matrix([[s.re(phase[2]),s.re(phase[3])],[s.im(phase[2]),s.im(phase[3])]])
for l in range(1,10):
 for r in range(1,10):
  t2,t3=M.inv()*s.Matrix([-s.re(l*phase[1]+r*phase[4]),-s.im(l*phase[1]+r*phase[4])])
  if min(t2,t3)>0:break
 else:continue
 break
else:raise AssertionError
t=[0,F(l),t2,t3,F(r),0]
k=s.Matrix([(-1)**i*h[i]*t[i] for i in range(6)])
assert s.expand((k.T*right)[0])==0
cols=[]
for j in (1,2,3):
 c=s.zeros(6,1);c[j]=abs(k[j+1]);c[j+1]=abs(k[j]);cols.append(c)
for j in (0,5):
 c=s.zeros(6,1);c[j]=1;cols.append(c)
C=s.Matrix.hstack(*cols);assert C.rank()==5 and C.T*k==s.zeros(5,1)
T=C*C.T
M=Vtw*T*Vtw.subs(Z,1/Z).T
A=M.subs(Z,1)
assert A.rank()==5
Mz=M.subs(Z,zeta).applyfunc(s.simplify)
assert Mz.rank()==4
assert Mz*w==s.zeros(6,1) or (Mz*w).applyfunc(s.simplify)==s.zeros(6,1)
print('actual strict arc rank drop',A.rank(),Mz.rank(),'positive weights',t[1:5])
for J in __import__('itertools').combinations(range(6),5):
 if A.extract(J,J).det()!=0:
  f=s.factor(M.extract(J,J).det(method='domain-ge')); break
assert s.simplify(f.subs(Z,zeta))==0
p=s.Poly(s.cancel(f*Z**2),Z);assert p.degree()<=4
q=s.symbols('q')
g=s.expand(p.nth(2)+p.nth(3)*q+p.nth(4)*(q*q-2))
assert p.nth(0)==p.nth(4) and p.nth(1)==p.nth(3)
root=s.expand(zeta+s.conjugate(zeta)); assert s.simplify(g.subs(q,root))==0
assert s.simplify(s.diff(g,q).subs(q,root))==0 and s.Poly(g,q).degree()==2
print('rank-drop minor degree',s.Poly(g,q).degree(),'double-root exact',root)

# Exact local rational equation spaces on the actual rank-drop panel.
def eqspace(K,supp,monoms,zz):
 rows=[]
 for u in K:
  coeff=[s.expand(zz**(-monoms[i])*u[i]) for i in supp]
  rows.extend([[s.re(t) for t in coeff],[s.im(t) for t in coeff]])
 return s.Matrix(rows)
def support_exp(cols,j):
 # Each actual twisted column is Vtw*c, with center edges 1..4 no seam;
 # nonzero Laurent entries are a single monomial each.
 b=Vtw*cols[:,j];supp=[i for i in range(6) if b[i]!=0]
 bs=[s.expand(b[i]).subs(Z,1) for i in supp]
 es={i:int(s.expand(b[i]).as_powers_dict().get(Z,0)) for i in supp}
 assert all(s.expand(b[i]-bs[k]*Z**es[i])==0 for k,i in enumerate(supp))
 return supp,bs,es,b
checks=0
K=Mz.nullspace()
for j in range(C.cols):
 supp,bs,es,b=support_exp(C,j);eq=eqspace(K,supp,es,zeta)
 assert eq.rank()>=2 and eq*s.Matrix(bs)==s.zeros(eq.rows,1)
 assert all(t.is_Rational for t in eq);checks+=1
print('rank-drop local rational spaces',checks)

# Rank-stable Laurent kernel coefficient equations on smaller actual subsets.
stable=0;coeffchecks=0
for subset in [(0,), (0,1), (0,2,3)]:
 Cs=C[:,list(subset)];Ts=Cs*Cs.T;Ms=Vtw*Ts*Vtw.subs(Z,1/Z).T
 rz=Ms.subs(Z,zeta).applyfunc(s.simplify);r=Cs.rank()
 assert rz.rank()==r
 from itertools import combinations
 J=next(j for j in combinations(range(6),r) if rz.extract(j,j).det()!=0)
 B=Ms.extract(J,J);D=s.cancel(B.det());Adj=B.adjugate()
 U=[]
 for l in range(6):
  if l in J:continue
  u=s.zeros(6,1);u[l]=D;v=-Adj*Ms.extract(J,[l])
  for jj,i in enumerate(J):u[i]=s.cancel(v[jj])
  assert (Ms*u).applyfunc(s.cancel)==s.zeros(6,1)
  U.append(u)
 for j in range(Cs.cols):
  supp,bs,es,b=support_exp(Cs,j);rows=[]
  for u in U:
   vals=[s.expand(s.cancel(Z**(-es[i])*u[i])) for i in supp]
   assert s.cancel(sum(bs[i]*v for i,v in enumerate(vals)))==0
   allp=set()
   for v in vals:
    allp.update(int(a.as_powers_dict().get(Z,0)) for a in s.Add.make_args(v))
   for p in allp:rows.append([s.expand(v).coeff(Z,p) for v in vals])
  eq=s.Matrix(rows)
  assert all(t.is_Rational for t in eq) and eq*s.Matrix(bs)==s.zeros(eq.rows,1)
  assert eq.rank()>=2
  coeffchecks+=1
 stable+=1
print('rank-stable Laurent panels',stable,'local coefficient equation controls',coeffchecks)

# Real multiplier, actual all-tied Case13 chart, a noalias singular mixed decomposition.
a0=s.expand(unit(F(1,5)));a1=s.expand(unit(F(1,6)));a2=s.simplify(I/(a0*a1)).expand(complex=True)
aa=[a0,a1,a2,a0,a1,a2]
assert all(s.re(t)>0 and s.im(t)>0 for t in aa)
assert cmul(aa)==-1
assert all(cmul([aa[(i+j)%6] for j in range(3)])==I for i in range(6))
Vr=s.zeros(6)
for j in range(6):
 for delta,v in [(-1,s.im(aa[j])),(0,s.im(cmul([aa[(j-1)%6],aa[j]]))),(1,s.im(aa[(j-1)%6]))]:
  i=(j+delta)%6;Vr[i,j]=v*Z**((i-j-delta)//6)
Cr=s.zeros(6,3);Cr[1,0]=Cr[2,0]=1;Cr[2,1]=2;Cr[3,1]=1;Cr[4,2]=1
Ar=Vr.subs(Z,1)*Cr*Cr.T*Vr.subs(Z,1).T
Mr=Vr.subs(Z,-1)*Cr*Cr.T*Vr.subs(Z,-1).T
assert Ar.rank()==3 and Mr.rank()<=3
Kr=Mr.nullspace();wr=s.Matrix([(-1)**i*cmul(aa[:i]) for i in range(6)])
assert (Mr*wr).applyfunc(s.expand)==s.zeros(6,1)
for j in range(Cr.cols):
 b=Vr*Cr[:,j];supp=[i for i in range(6) if b[i]!=0];bs=[b[i].subs(Z,1) for i in supp]
 es={i:int(s.expand(b[i]).as_powers_dict().get(Z,0)) for i in supp}
 eq=eqspace(Kr,supp,es,F(-1))
 assert eq.rank()>=2 and eq*s.Matrix(bs)==s.zeros(eq.rows,1)
print('real multiplier local spaces',Cr.cols)

def exposed_check(angles,V,C):
 S=s.eye(6)
 for i in range(6):
  j=(i+1)%6;S[i,j]=S[j,i]=-s.re(angles[i])
  j=(i+2)%6;S[i,j]=S[j,i]=s.re(cmul([angles[i],angles[(i+1)%6]]))
 for i in range(3):
  S[i,i+3]=S[i+3,i]=max(-s.re(cmul(angles[i:i+3])),-s.re(cmul([angles[(i+3+j)%6] for j in range(3)])))
 controls=0
 for j in range(V.cols):
  v=V[:,j];sv=S*v;assert all(x>=0 for x in sv) and (v.T*sv)[0]==0;controls+=1
 for j in range(C.cols):
  b=V*C[:,j];sb=S*b;assert all(x>=0 for x in sb) and (b.T*sb)[0]==0;controls+=1
 return controls
print('actual source ray and mixed zero controls',exposed_check(a,V,C)+exposed_check(aa,Vr.subs(Z,1),Cr))
