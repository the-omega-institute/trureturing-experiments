#!/usr/bin/env python3
"""Exact local positive boundary Gram and multiple active-set cone-map algebra.
The FL 175-cell actual nonvacuity uses its primary certified root and the
protected radial theorem; this replay doesn't rebuild that 175-cell proof.
"""
from fractions import Fraction as Q
import itertools as it
import random
import sympy as S
random.seed(20270103)
E=list(it.combinations(range(4),2))
def partings(n):
    if n==0:
        yield []
    else:
        for p in partings(n-1):
            yield p+[[n-1]]
            for i in range(len(p)):
                yield [b+[n-1] if j==i else b for j,b in enumerate(p)]
def Gmat(a,w):
    return S.Matrix([[1 if i==j else -(a if {i,j} in ({0,1},{2,3}) else w) for j in range(4)] for i in range(4)])
local=0;dercheck=0;ownercheck=0;radialcheck=0
for p in range(2,17):
    for q in range(1,p):
        w=S.Rational(p,q);a=1+2*w
        G=Gmat(a,w);C=G.adjugate()
        assert G.det()==0 and G.rank()==3 and C.rank()==1
        D=[-C[i,i] for i in range(4)]
        assert all(x>0 for x in D)
        grad=[];h=[]
        for i,j in E:
            k,l=sorted(set(range(4))-{i,j})
            x=-G[i,j];g=2*C[i,j]*S.sqrt(x*x-1)
            s=-1 if (i,j) in [(0,1),(2,3)] else 1
            coeff=s*S.sqrt((x*x-1)/(D[k]*D[l]))
            assert C[i,j]**2==D[i]*D[j]
            assert S.sign(C[i,j])==s
            assert S.simplify(coeff-g/(2*S.sqrt(S.prod(D))))==0
            grad.append(g);h.append(coeff);dercheck+=1
        assert a*a-1>4*(w*w-1) # axes' magnitude > 2 transverse
        # In this symmetric panel all D_i identical. Total h negative exactly.
        assert len(set(D))==1
        total=2*h[0]+4*h[1]
        assert S.sign(total)==-1
        # Arbitrary owner identifications of six slots preserve total and nonvanishing.
        for blocks in partings(6):
            grouped=[sum(h[i] for i in b) for b in blocks]
            assert S.expand(sum(grouped)-sum(h))==0
            # Nonzero follows symbolically by the strict total sign.
            ownercheck+=1
        local+=1
        # Actual translated-cosh ray through this boundary witness, ordinary before,
        # flat after.  Take positive strict-flat endpoint beyond it at s=2.
        for s0 in [S.Rational(1,2),S.Rational(3,4)]:
            aw=1+(a-1)/s0;ww=1+(w-1)/s0
            assert aw>1+2*ww
            for r in [s0/2,s0,(s0+1)/2,1]:
                ar=1+r*(aw-1);wr=1+r*(ww-1)
                det=Gmat(ar,wr).det()
                assert det==(1+ar)**2*((ar-1)**2-4*wr**2)
                assert S.sign(det)==S.sign(r-s0)
                radialcheck+=1
# Exact SPD complementarity and projected inverse derivative for every active set.
# J and G are algebra controls, not asserted to come from a specific tetrahedron.
fancheck=0;projcheck=0
for dim in range(2,7):
    for r in range(1,min(dim,4)+1):
        for p in range(8):
            X=S.Matrix(dim,dim,lambda i,j:random.randint(-3,3));J=X.T*X+S.eye(dim);Ji=J.inv()
            G=S.Matrix(r,dim,lambda i,j:random.randint(-3,3))
            if G.rank()!=r:continue
            M=G*Ji*G.T
            assert M.det()>0 and all(M[:i,:i].det()>0 for i in range(1,r+1))
            lam=S.diag(*[S.Rational(random.randint(1,7),random.randint(1,9)) for _ in range(r)])
            V=G.T*lam
            for mask in range(1<<r):
                I=[i for i in range(r) if mask>>i&1];O=[i for i in range(r) if not mask>>i&1]
                y=S.Matrix([S.Rational(random.randint(1,7),random.randint(1,5)) if i in I else 0 for i in range(r)])
                pneg=S.Matrix([-S.Rational(random.randint(1,7),random.randint(1,5)) if i in O else 0 for i in range(r)])
                b=M*y+pneg
                # Explicit surjection target direction w, b=G J^-1 w.
                w=J*G.T*(G*G.T).inv()*b
                assert G*Ji*w==b
                if I:
                    GI=G[I,:];MI=M.extract(I,I)
                    SI=lam.extract(I,I);VI=V[:,I]
                    F_s=-GI*Ji*VI
                    assert F_s==-MI*SI and F_s.det()!=0
                    ds=(MI*SI).inv()*b[I,:]
                    assert SI*ds==y[I,:] and all(ds[i]>0 for i in range(len(I)))
                    P=Ji-Ji*GI.T*MI.inv()*GI*Ji
                    assert GI*P==S.zeros(len(I),dim)
                    assert P.rank()==dim-len(I) and P==P.T
                    assert P*J*P==P
                else:
                    P=Ji
                assert G*P*w==pneg
                assert all(y[i]*pneg[i]==0 and y[i]>=0 and pneg[i]<=0 for i in range(r))
                assert pneg==b-M*y
                fancheck+=1;projcheck+=1
# Private-axis lift mechanism: a single owner occurrence downstairs per marked F.
# An unbranched d-sheet cover maps the d marked occurrences bijectively to its
# d lifted owner cycles. Assert nonzero private coordinate implies independence,
# regardless of all other owner-slot coincidences.
private=0
for d in range(1,31):
    for _ in range(5):
        p=list(range(d));random.shuffle(p)
        gradients=S.zeros(d,2*d+3)
        for i in range(d):
            gradients[i,p[i]]=random.choice([-1,1])*random.randint(1,8)
            for j in range(d,2*d+3):gradients[i,j]=random.randint(-5,5)
        assert gradients[:,:d].det()!=0
        private+=1
print("PASS",local,"actual finite-positive boundary Gram panels;",dercheck,"sine/normal controls;",ownercheck,"repeated-owner partitions;",radialcheck,"translated radial signs;")
print(fancheck,"strict complementarity active-set panels;",projcheck,"rank/projection checks;",private,"private-axis lift incidence panels")
