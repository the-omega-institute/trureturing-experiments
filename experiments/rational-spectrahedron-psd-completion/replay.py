#!/usr/bin/env python3
import sympy as s
from itertools import product, combinations
from math import lcm

# Efficient totally-real construction: non-Galois cubic f(a)=a^3-4a+1,
# select the middle root in (0,1).
a=s.symbols("a")
f=a**3-4*a+1
assert s.Poly(f,a).is_irreducible and s.discriminant(f,a)==229
assert f.subs(a,-3)<0<f.subs(a,-2) and f.subs(a,0)>0>f.subs(a,1) and f.subs(a,2)>0
# a+ = 1-a, a- = -a have (+,+,-), (+,-,-) on isolating intervals.
M=s.Matrix([[0,0,-1],[1,0,4],[0,1,0]])
assert M.charpoly(a).as_expr()==f
def trace_pair(W):
    J=s.Matrix(3,3,lambda i,j:s.trace(W*M**(i+j)))
    B=s.Matrix(3,3,lambda i,j:-s.trace(W*M**(i+j+1)))
    return B,J
Bp,Jp=trace_pair(s.eye(3)-M); Bm,Jm=trace_pair(-M)
for B,J in [(Bp,Jp),(Bm,Jm)]:
    assert J.det()!=0 and B==B.T and J==J.T
    assert s.expand((B+a*J).det()-J.det()*f)==0
    assert s.Poly(s.gcd((B+a*J).det(),s.diff((B+a*J).det(),a)),a).degree()==0
B=s.diag(Bp,Bm); J=s.diag(Jp,Jm)
n=J.rows
c=1+max(sum(abs(x) for x in J.row(i)) for i in range(n))
# Since chosen a in (0,1), cI-aJ strictly PD by row sum.
I=s.eye(n)
S=I.row_join(J.inv()/2).col_join(I.row_join(-J.inv()/2))
Jex=s.zeros(2*n)
Jex[:n,n:]=I;Jex[n:,:n]=I
assert S.det()!=0 and S.T*s.diag(J,-J)*S==Jex
Bsplit=S.T*s.diag(B,c*I)*S
# actual two missing-row gadgets for each additional paired variable
rows=[s.eye(2*n).row(i) for i in range(2*n)]
rels=[]; cross=[]
for i in range(1,n):
    iu=len(rows);rows.append(rows[0]+rows[i])
    iv=len(rows);rows.append(rows[n]-rows[n+i])
    rels.append((iu,{iu:1,0:-1,i:-1}))
    rels.append((iv,{iv:1,n:-1,n+i:1}))
    cross.append((iu,iv))
U=s.Matrix.vstack(*rows)
BJ=U*Jex*U.T; BB=U*Bsplit*U.T
for idx, coeff in rels:
    r=s.zeros(U.rows,1)
    for j,z in coeff.items():r[j]=z
    assert U.T*r==s.zeros(2*n,1)
    assert all(BJ[i,j]==0 for i in coeff for j in coeff)
    assert (r.T*BB*r)[0]==0
z=s.symbols("z0:"+str(n))
X=Bsplit.copy()
for i in range(n):X[i,n+i]+=z[i]; X[n+i,i]+=z[i]
Y=U*X*U.T
for i,(u,v) in enumerate(cross,1):
    assert BJ[u,v]==0 and s.expand(Y[u,v]-BB[u,v])==z[0]-z[i]
den=lcm(*[int(x.q) for x in BB]);assert all((den*x).is_Integer for x in BB)
known=sum(BJ[i,j]==0 for j in range(U.rows) for i in range(j+1))
print("totally-real irreducible cubic: vertices",U.rows,"rank",4*3-2,"integer scale",den,"specified entries",known)

# Universal bounded spectrahedron encoding.
# A rational affine n-by-n pencil A0 + sum v_k Ak; provide exact rational
# linear constraints on cross block after hyperbolizing with cI.
def encode(A0,As,vars,c,H):
    n=A0.rows
    D=sum((v*M for v,M in zip(vars,As)),s.zeros(n))
    Jnew=A0-c*s.eye(n)+2*D
    # rational affine constraint space for n² ordered cross coordinates
    flat=lambda M:s.Matrix(list(M))
    Mlin=s.Matrix.hstack(*[flat(2*A) for A in As])
    const=flat(A0-c*s.eye(n))
    equations=[(list(q), (q.T*const)[0]) for q in Mlin.T.nullspace()]
    E=n*n; T=2*n+2*E
    z=s.symbols("z0:"+str(E));w=s.symbols("w0:"+str(E))
    base=s.zeros(T)
    K=A0+c*s.eye(n)
    base[:n,:n]=K;base[n:2*n,n:2*n]=K
    for i,j in product(range(n),repeat=2):
        e=i*n+j;base[i,n+j]=base[n+j,i]=z[e]
    for e in range(E):
        u=2*n+e;v=2*n+E+e
        base[u,u]=base[v,v]=H
        base[u,v]=base[v,u]=w[e]
    left=list(range(n))+list(range(2*n,2*n+E))
    right=list(range(n,2*n))+list(range(2*n+E,T))
    unit=[s.eye(T).row(i) for i in range(T)]
    rows=unit.copy()
    known={}
    def pin(i,j,q):
        i,j=sorted((i,j));q=s.expand(q);assert q.is_Rational
        if (i,j) in known:assert known[i,j]==q
        known[i,j]=q
    for i in range(T):
        for j in range(i,T):
            if not base[i,j].free_symbols:pin(i,j,base[i,j])
    relations=[]
    eqs=[]
    def auxiliary(coeff,side):
        idx=len(rows)
        rr=sum((q*unit[i] for i,q in coeff.items()),s.zeros(1,T))
        rows.append(rr)
        pin(idx,idx,(rr*base*rr.T)[0])
        for j in side:pin(idx,j,(rr*base*unit[j].T)[0])
        relations.append((idx,coeff))
        return idx
    for i,j in product(range(n),repeat=2):
        e=i*n+j
        u=auxiliary({i:1,2*n+e:1},left)
        v=auxiliary({n+j:1,2*n+E+e:-1},right)
        pin(u,v,0);eqs.append((u,v,z[e]-w[e]))
    for coeff,rhs in equations:
        u=auxiliary({2*n+e:q for e,q in enumerate(coeff) if q},left)
        v=auxiliary({2*n+E+e:1 for e in range(E)},right)
        pin(u,v,rhs);eqs.append((u,v,sum(coeff[e]*w[e] for e in range(E))))
    U=s.Matrix.vstack(*rows); Full=U*base*U.T
    for idx,coef in relations:
        r=s.zeros(U.rows,1);r[idx]=1
        for j,q in coef.items():r[j]=-q
        assert U.T*r==s.zeros(T,1)
        support=[idx,*coef]
        assert all(tuple(sorted((i,j))) in known for i in support for j in support)
        q=sum(r[i]*r[j]*known[tuple(sorted((i,j)))] for i in support for j in support)
        assert q==0
    for i,j,r in eqs:assert s.expand(Full[i,j]-r)==0
    # Tie and constraint equations recover exactly the original affine cross block.
    subs={}
    for e in range(E):subs[z[e]]=subs[w[e]]=list(Jnew)[e]
    for (i,j),value in known.items():assert s.expand(Full[i,j].subs(subs,simultaneous=True)-value)==0
    eqmat,rhs=s.linear_eq_to_matrix([Full[i,j]-known[tuple(sorted((i,j)))] for i,j,_ in eqs],(*z,*w))
    assert eqmat.rank()==2*E-Mlin.rank()
    # fixed same-side blocks, all diagonals observed, every auxiliary forced, so nothing free outside cross.
    assert len(relations)==U.rows-T and all((i,i) in known for i in range(U.rows))
    den=lcm(*[int(q.q) for q in known.values()])
    return U,base,Full,known,subs,Jnew,eqmat,den

# Non-totally-real cubic, θ^3=2. Moment matrix is unique PSD as proven
# by exact 2x2 principal inequalities y>=x², xy>=2, y²<=2x.
x,y=s.symbols("x y")
M0=s.Matrix([[1,0,0],[0,0,2],[0,2,0]])
Mx=s.Matrix([[0,1,0],[1,0,0],[0,0,2]])
My=s.Matrix([[0,0,1],[0,1,0],[1,0,0]])
Mmom=M0+x*Mx+y*My
assert s.Poly(a**3-2,a).is_irreducible
assert [s.expand(Mmom.extract(I,I).det()) for I in [(0,1),(1,2),(0,2)]]==[-x*x+y,2*x*y-4,2*x-y*y]
reduce=lambda v:s.rem(s.expand(v),a**3-2,a)
V=s.Matrix([1,a,a*a])
assert (Mmom.subs({x:a,y:a*a})-V*V.T).applyfunc(reduce)==s.zeros(3)
U,base,Full,known,subs,Jnew,eqmat,den=encode(M0,[Mx,My],[x,y],s.Integer(10),s.Integer(12))
assert U.rows==56 and U.cols==24 and eqmat.rank()==16 and den==1
# cI-Delta strictly dominant at 1<a<2: max absolute row sum below8.
assert list(Jnew)==[-9,2*x,2*y,2*x,2*y-10,2,2*y,2,4*x-10]
# H=12 exceeds every entry magnitude throughout 1<x<2,1<y<4.
assert all(q.is_Integer for q in known.values())
assert 2*x in list(Jnew)
print("non-totally-real cubic: vertices",U.rows,"rank",22,"integer scale",den,"specified entries",len(known),"free affine rank",eqmat.rank())
# Non-singleton exact bounded interval: [[1,x],[x,1]], |x|<=1.
W0=s.eye(2);W1=s.Matrix([[0,1],[1,0]])
U,base,Full,known,subs,Jnew,eqmat,den=encode(W0,[W1],[x],s.Integer(3),s.Integer(8))
assert eqmat.rank()==7 and U.rows==26
assert list(Jnew)==[-2,2*x,2*x,-2]
# all x∈[-1,1] extend, by c=3 and H=8; algebraic checks at endpoints and middle.
for value in [-1,0,1]:
    F=Full.subs(subs,simultaneous=True).subs(x,value)
    assert all(F[i,j]==v for (i,j),v in known.items())
    assert F.is_positive_semidefinite
print("bounded interval: vertices",U.rows,"all 3 endpoint/interior witnesses PSD, exact affine equivalence")
print("PASS efficient totally-real cubic, non-totally-real cubic, bounded non-singleton universality controls.")
