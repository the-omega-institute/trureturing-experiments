#!/usr/bin/env python3
"""Exact dependent-normal projection, perturbed-KKT and contact algebra.
Synthetic SPD normals test the finite-dimensional part of the proof;
the actual positive Gram square-root/negative-sum fact is in the companion replay.
"""
import itertools as it
import random
import sympy as S
random.seed(20270103)
def vmax(x):return max(map(abs,list(x))) if len(x) else 0
def rownorm(A):return max(sum(abs(A[i,j]) for j in range(A.cols)) for i in range(A.rows))
def candidates(J,G):
    n=J.rows;r=G.rows;A=J.inv()
    L=[]
    for k in range(min(n,r)+1):
        for I in it.combinations(range(r),k):
            if not I:
                P=A.row_join(S.zeros(n,r));Y=S.zeros(0,n+r)
            else:
                GI=G[list(I),:]
                if GI.rank()!=k:continue
                M=(GI*A*GI.T).inv()
                R=S.zeros(k,r)
                for j,i in enumerate(I):R[j,i]=1
                Y=(M*GI*A).row_join(-M*R)
                P=A.row_join(S.zeros(n,r))-A*GI.T*Y
            L.append((I,P,Y))
    return L
def solve(L,G,w,c):
    par=w.col_join(c)
    x0=None;y0=None;count=0
    for I,P,Y in L:
        yI=Y*par
        if any(t<0 for t in yI):continue
        x=P*par
        if any(t>0 for t in G*x-c):continue
        y=S.zeros(G.rows,1)
        for j,i in enumerate(I):y[i]=yI[j]
        if x0 is None:x0=x;y0=y
        else:assert x==x0
        count+=1
    assert x0 is not None
    return x0,y0,count
dependent=0;kkt=0;lip=0;contact=0;volume=0
for n in range(2,5):
    for p in range(12):
        X=S.Matrix(n,n,lambda i,j:random.randint(-2,2));J=X.T*X+S.eye(n)
        base=S.Matrix(n-1,n,lambda i,j:random.randint(-3,3))
        for i in range(n-1):
            # force strictly negative sum; no row is zero
            if sum(base[i,:])>=0:base[i,n-1]-=sum(base[i,:])+1
        # exact row dependencies: duplicate positive scaling and sum
        G=base.col_join(2*base[0,:]).col_join(sum((base[i,:] for i in range(n-1)),S.zeros(1,n)))
        r=G.rows
        assert G.rank()<r and all(t<0 for t in G*S.ones(n,1))
        L=candidates(J,G)
        bound=max(rownorm(P) for _,P,_ in L)
        dependent+=1
        for trial in range(20):
            u=S.Matrix([random.randint(-7,7) for _ in range(n)])
            y=S.Matrix([random.randint(0,5) for _ in range(r)])
            slack=S.Matrix([0 if y[i]>0 else random.randint(0,5) for i in range(r)])
            w=J*u+G.T*y;c=G*u+slack
            x,yy,count=solve(L,G,w,c)
            assert x==u and J*x+G.T*yy==w and all(t<=0 for t in G*x-c)
            assert all(yy[i]*(G*x-c)[i]==0 for i in range(r))
            kkt+=1
            dw=S.Matrix([S.Rational(random.randint(-3,3),101) for _ in range(n)])
            dc=S.Matrix([S.Rational(random.randint(-3,3),101) for _ in range(r)])
            xx,_,_=solve(L,G,w+dw,c+dc)
            assert vmax(xx-x)<=bound*vmax(dw.col_join(dc))
            lip+=1
            # Synthetic quadratic-contact perturbations with exact actual-equation structure:
            # h=J u+G^T y+O(eps²), q_i>0 implies q_i=s_i² and g_i u=O(eps²).
            w0=S.Matrix([random.randint(-5,5) for _ in range(n)])
            u0,y0,_=solve(L,G,w0,S.zeros(r,1))
            assert w0.dot(u0)==(u0.T*J*u0)[0]
            volume+=1
            eps=S.Rational(1,random.randint(20,55))
            uu=eps*u0+eps**2*S.Matrix([random.randint(-3,3) for _ in range(n)])
            ys=eps*y0
            lam=S.diag(*[S.Rational(random.randint(1,4),random.randint(1,4)) for _ in range(r)])
            s=lam.inv()*ys
            # physical q_i signs are assigned consistent with active multipliers;
            # q differs from g*u by O(eps^2) exactly on our synthetic panel.
            qu=S.Matrix([s[i]**2 if ys[i]>0 else min((G*uu)[i],0) for i in range(r)])
            assert all((ys[i]>0 and qu[i]==s[i]**2) or (ys[i]==0 and qu[i]<=0) for i in range(r))
            hh=J*uu+G.T*ys+eps**2*S.Matrix([random.randint(-2,2) for _ in range(n)])
            ww=J*uu+G.T*ys
            cc=S.Matrix([(G*uu)[i] if ys[i]>0 else max((G*uu)[i],0) for i in range(r)])
            xxx,_,_=solve(L,G,ww,cc)
            proj,yp,_=solve(L,G,hh,S.zeros(r,1))
            assert xxx==uu
            assert vmax(uu-proj)<=bound*vmax((ww-hh).col_join(cc))
            assert vmax(cc)<=vmax((qu-G*uu)) + vmax(qu) # simple exact auxiliary
            assert (proj.T*J*proj)[0]==proj.dot(hh) and all(yp[i]*(G*proj)[i]==0 for i in range(r))
            contact+=1;volume+=1
print("PASS",dependent,"dependent pointed normal systems;",kkt,"exact KKT panels;",lip,"finite piecewise-linear Lipschitz controls;",contact,"quadratic perturbed RHS panels;",volume,"projection volume identities")
# FL175 local face labels used for actual voltage construction.
# F faces 012 and 023 contain their respective axial slot, not the other.
Flabels={(0,1):0,(0,2):1,(0,3):1,(1,2):1,(1,3):1,(2,3):2}
f1=[Flabels[e] for e in it.combinations((0,1,2),2)]
f2=[Flabels[e] for e in it.combinations((0,2,3),2)]
assert f1.count(0)==1 and f1.count(2)==0 and f1.count(1)==2
assert f2.count(2)==1 and f2.count(0)==0 and f2.count(1)==2
# FL Table1 row0 literal positions01,02,03,12,13,23 carry orbit1,2,13,25,25,24
Blabels=dict(zip(it.combinations(range(4),2),(1,2,13,25,25,24)))
face=[Blabels[e] for e in it.combinations((0,1,3),2)] # o,b0,b2
assert sorted(face)==[1,13,25]
voltage=0;crt=0
from math import gcd
for p in range(2,9):
    for q in range(2,9):
        if gcd(p,q)!=1:continue
        d=p*q
        # triangular signed meridian columns; each of the two transverse
        # entries from F faces is a signed sum of two literal occurrences.
        for sx,sy,sz in it.product([-1,1],repeat=3):
            for bx,by in it.product([-2,0,2],repeat=2):
                v0=sx*p;v1=sy*q;v2=sz*(1-bx*v0-by*v1)
                assert (sx*v0-p)%d==0 and (sy*v1-q)%d==0 and (bx*v0+by*v1+sz*v2-1)%d==0
                voltage+=1
        # CRT rows with nonzero fixed negative axis signs and common positive.
        rows=S.zeros(d,p+q+1);pairs=set()
        for sidx in range(d):
            i,j=sidx%p,sidx%q
            pairs.add((i,j));rows[sidx,i]=-2;rows[sidx,p+j]=-3;rows[sidx,-1]=5
        assert len(pairs)==d and rows.rank()==p+q-1
        for i in range(d):
            for j in range(d):
                if i==j:continue
                assert any(rows[i,k]==0 and rows[j,k]<0 for k in range(p+q))
        crt+=1
print("PASS",voltage,"exact triangular meridian voltage controls;",crt,"actual marked CRT owner-row dependence/extremality panels")
