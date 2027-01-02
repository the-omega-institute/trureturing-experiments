#!/usr/bin/env python3
"""Exact checks of the compactified rank7 one-pair theorem.
Proof uses universal compactness and prior represented rank<=6 theorem; replay
does not pretend to compute the latter algorithm or a minimal representation."""
import sympy as S
from itertools import product,combinations
from fractions import Fraction as F
Q=S.Rational
I=S.eye(2); Z=S.diag(1,-1); W=S.Matrix([[0,1],[1,0]]); O=S.zeros(2)
WORDS=[w for n in range(5) for w in product((0,1),repeat=n)]
BASIS=[(),(0,),(1,),(0,0),(0,1),(1,0),(1,1)]
COM=[(),(0,),(1,),(0,0),(0,1),(1,1)]
def trw(A,B,w):
    P=S.eye(A.rows)
    for i in w:P=P*(A if i==0 else B)
    return S.trace(P)/A.rows
def mom(atoms):
    return {w:S.simplify(sum(c*trw(A,B,w) for c,A,B in atoms)) for w in WORDS}
def homogeneous(atoms):
    return {w:S.simplify(sum(c*trw(A,B,w) for c,A,B in atoms)) if len(w)==4 else S.S(0) for w in WORDS}
def add(x,y):return {w:S.simplify(x[w]+y[w]) for w in WORDS}
def sub(x,y):return {w:S.simplify(x[w]-y[w]) for w in WORDS}
def delta(m):return S.simplify(m[(0,0,1,1)]-m[(0,1,0,1)])
def gram(m,b=BASIS):return S.Matrix([[m[u[::-1]+v] for v in b] for u in b])
def pd(H):
    assert H==H.T
    for k in range(1,H.rows+1): assert S.simplify(H[:k,:k].det()).is_positive
def psd(H):
    assert H==H.T
    for k in range(1,H.rows+1):
        for j in combinations(range(H.rows),k):
            assert S.simplify(H.extract(j,j).det()).is_nonnegative
def eq(x,y):return S.simplify(x-y)==0
def assert_mom(x,y):
    for w in WORDS:assert eq(x[w],y[w]),(w,x[w],y[w])
def scalar(w,x,y):return (S.sympify(w),S.Matrix([[x]]),S.Matrix([[y]]))
def hvec(x,y):return S.Matrix([x*x,x*y,y*y])
def hgram(m):
    E=gram(m,[(0,0),(0,1),(1,1)])
    E[1,1]=S.simplify(E[1,1]-delta(m)/2)
    return E
J=S.Matrix([[0,0,Q(1,2)],[0,-1,0],[Q(1,2),0,0]])
def ell(E):return S.simplify(S.trace(J*E))

# Compactification and bounded mass on literal rational symmetric source pairs.
compact=0
for n in range(1,11):
    A=S.Matrix([[n,Q(1,n)],[Q(1,n),-n-1]])
    B=S.Matrix([[Q(1,2),n-2],[n-2,-Q(3,n)]])
    a=trw(A,B,(0,0));b=trw(A,B,(1,1))
    z=1/S.sqrt(1+a+b);c=Q(1,n+1);lam=c/z**4
    assert eq(z*z+trw(z*A,z*B,(0,0))+trw(z*A,z*B,(1,1)),1)
    assert (3*c*(1+trw(A,B,(0,0,0,0))+trw(A,B,(1,1,1,1)))-lam).is_nonnegative
    for w in WORDS:
        assert eq(lam*z**(4-len(w))*trw(z*A,z*B,w),c*trw(A,B,w))
        compact+=1

# Canonical infinity approximation checks exactly (parameter r=1/R).
r=S.symbols('r',positive=True)
escape=0
def check_scaled_escape(name,source,scaled,relation):
    global escape
    for c,A,B in scaled:assert all(eq(e,0) for e in relation(A,B))
    want=homogeneous(source)
    for w in WORDS:
        val=S.simplify(sum(c*r**(4-len(w))*trw(A,B,w) for c,A,B in scaled))
        assert eq(val.subs(r,0),want[w]),(name,w,val,want[w])
        escape+=1
# Homogeneous anticommutator.
check_scaled_escape('anti',[(Q(3,7),2*Z,3*W)],[(Q(3,7),2*Z,3*W)],lambda A,B:A*B+B*A)
# Hyperbola equal-square noncommuting infinity atom.
check_scaled_escape('hyper-nc',[(Q(5,11),2*Z,2*W)],[(Q(5,11),2*Z,S.sqrt(4+r*r)*W)],lambda A,B:B*B-A*A-r*r*S.eye(A.rows))
# Hyperbola commuting infinity, including zero joint eigenvalue.
check_scaled_escape('hyper-comm',[(Q(2,5),S.diag(0,3),S.diag(0,-3))],
                    [scalar(Q(1,5),0,r),scalar(Q(1,5),3,-S.sqrt(9+r*r))],
                    lambda A,B:B*B-A*A-r*r*S.eye(A.rows))
# Involution infinity B'=0, diagonalize X'.
check_scaled_escape('involution',[(Q(4,7),S.diag(1,-3),O)],
                    [scalar(Q(2,7),1,r),scalar(Q(2,7),-3,r)],
                    lambda A,B:B*B-r*r*S.eye(A.rows))
# Actual ellipse finite and arbitrary independent affine pullback δ scaling.
Ae=Q(3,5)*Z;Be=Q(4,5)*W
assert Ae*Ae+Be*Be==I
for A,B in [(Ae,Be),(2*Z,3*W),(I+Z,2*I+W)]:
    X=2*A+B+3*I;Y=-A+3*B-I
    assert eq(delta(mom([(1,X,Y)])),49*delta(mom([(1,A,B)])))

# Lorentz extraction from actual infinity atoms, including singular/PD E and
# unequal x,z diagonal where E and J do NOT commute.
lorentz=0;homogeneous_checks=0
for p,q,include_scalar in [(1,1,False),(1,1,True),(1,2,False),(1,2,True),(3,2,True)]:
    inf=[(S.Integer(p),Z,S.sqrt(2)*W),(S.Integer(q),S.sqrt(2)*Z,W)]
    if include_scalar:inf += [scalar(1,1,1),scalar(1,1,-1)]
    original=homogeneous(inf);E=hgram(original)
    psd(E); L=ell(E); assert L.is_positive
    # Eigenvector w of E J corresponds to E^{1/2}u in the proof;
    # positive solution lies in x,z sector, proportional to (sqrt(E11/E33),0,1).
    w=S.Matrix([S.sqrt(E[0,0]/E[2,2]),0,1])
    eta=(E[0,2]+S.sqrt(E[0,0]*E[2,2]))/2
    assert all(eq(x,0) for x in E*J*w-eta*w)
    assert (eta-L).is_nonnegative is True
    v=S.sqrt(L/(w[0]*w[2]))*w
    V=S.simplify(v*v.T);assert eq(ell(V),L)
    E0=S.simplify(E-V);psd(E0);assert ell(E0)==0
    # Traceless pair from positive covariance v.
    A=S.sqrt(v[0])*Z; B=(v[1]/S.sqrt(v[0]))*Z+S.sqrt(v[2]-v[1]**2/v[0])*W
    pair=[(S.S(1),A,B)]
    pm=homogeneous(pair);assert hgram(pm)==V;assert eq(delta(pm),delta(original))
    # In these controls E0 has xz=xy-square=0 or2; residual represented by
    # axes plus (1,+1),(1,-1) if nonzero.
    c=E0[0,2]
    sm=[scalar(S.simplify(E0[0,0]-c),1,0),scalar(S.simplify(E0[2,2]-c),0,1)]
    if c:sm += [scalar(c/2,1,1),scalar(c/2,1,-1)]
    assert all(weight.is_nonnegative for weight,_,_ in sm)
    assert hgram(homogeneous(sm))==E0
    assert_mom(add(pm,homogeneous(sm)),original)
    homogeneous_checks+=len(WORDS);lorentz+=1
    if p==q==1 and include_scalar:
        LIN_ORIG=original;LIN_PAIR=pair;LIN_SCALARS=sm

# Hard linear- and constant-kernel examples with actual boundary at infinity.
points=[(0,0),(1,0),(2,0),(0,1),(0,2),(1,1)]
strict_direction=mom([scalar(Q(1,6),x,y) for x,y in points])
assert gram(strict_direction).rank()==6;pd(gram(strict_direction,COM))
linear_panels=0; strict_pivots=0
for finite,target_mass,expected_rank in [([scalar(Q(1,4),0,1),scalar(Q(1,4),0,-1)],Q(1,2),6),([],S.S(1),4)]:
    beta0=add(mom(finite),LIN_ORIG)
    assert gram(beta0).rank()==expected_rank
    if finite: assert gram(beta0)*S.eye(7)[:,1]==S.zeros(7,1) # actual X kernel
    else: assert gram(beta0)*S.eye(7)[:,0]==S.zeros(7,1)
    b=add(beta0,{w:target_mass*strict_direction[w] for w in WORDS})
    assert b[()]==1;pd(gram(b))
    R=S.Integer(256)
    pairR=[(c/R**4,R*A,R*B) for c,A,B in LIN_PAIR]
    scalarsR=[(c/R**4,R*A,R*B) for c,A,B in LIN_SCALARS]
    Nj=mom(finite+pairR+scalarsR)
    assert delta(Nj)==delta(b)==8
    res=sub(b,Nj);assert delta(res)==0
    # ALL words with same monomial count now agree; strict classical 6×6 residual.
    for u,v in product(WORDS,repeat=2):
        if len(u)==len(v) and u.count(0)==v.count(0):assert eq(res[u],res[v])
    pd(gram(res,COM))
    # Remove ONLY the actual single pair: sum all scalar part into one classical PD residual.
    out=sub(b,mom(pairR));assert delta(out)==0
    pd(gram(out,COM));strict_pivots+=12
    assert_mom(add(out,mom(pairR)),b)
    assert eq(out[()]+1/R**4,1) and out[()].is_positive
    linear_panels+=1
print('PASS compactified literal word checks',compact,'canonical escape checks',escape,
      'Lorentz extraction panels',lorentz,'homogeneous word identities',homogeneous_checks,
      'linear/constant boundary panels',linear_panels,'strict classical PD leading pivots',strict_pivots)
