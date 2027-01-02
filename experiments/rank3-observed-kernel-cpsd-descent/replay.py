#!/usr/bin/env python3
"""Exact observed-kernel mixed rank-three CPSD descent replay."""
import sympy as S
from itertools import combinations,product
from sympy.solvers.diophantine.diophantine import sum_of_squares
Q=S.Rational
rt=S.sqrt(2)
def sm(M): return M.applyfunc(S.simplify)
def psd3(M):
    assert M==M.T
    for k in (1,2,3):
        for ids in combinations(range(3),k):
            assert S.simplify(M.extract(ids,ids).det()).is_nonnegative is True
def tr(A,B): return S.trace(A*B)
def psd_rational(M):
    assert M==M.T and all(x.is_Rational for x in M)
    M=S.Matrix(M); n=M.rows
    for i in range(n):
        p=M[i,i]; assert p>=0
        if p==0: assert all(M[j,i]==0 for j in range(i+1,n))
        else:
            v=M[i+1:,i]
            M[i+1:,i+1:]=M[i+1:,i+1:]-v*v.T/p
def four(q):
    a,b=int(q.p),int(q.q); t=next(sum_of_squares(a*b,4,zeros=True))
    out=[Q(x,b) for x in t if x]
    assert sum(x*x for x in out)==q
    return out
def euclidean(G):
    L,D=G.LDLdecomposition(hermitian=False); assert L*D*L.T==G
    rows=[a*L.T[i,:] for i in range(G.rows) for a in four(D[i,i])]
    R=S.Matrix.vstack(*rows); assert R.T*R==G and R.rows<=4*G.rows
    return R
def reg(x):
    x=S.simplify(x); y=S.simplify(x.subs(rt,-rt))
    a=S.simplify((x+y)/2); b=S.simplify((x-y)/(2*rt))
    assert a.is_Rational and b.is_Rational and S.simplify(a+b*rt-x)==0
    return S.Matrix([[a,2*b],[b,a]])
def restrict(X):
    return S.Matrix.vstack(*(S.Matrix.hstack(*(reg(X[i,j]) for j in range(3))) for i in range(3)))
def lift(G,Ts,scale_copies):
    R=euclidean(G); Gi=G.inv()
    out=[]
    for T in Ts:
        assert T.T*G==G*T
        B=R*T*Gi*R.T; psd_rational(B)
        out.append(S.diag(*(s*B for s in scale_copies)))
    return out

def good_case():
    E=[S.eye(3)[:,i]*S.eye(3)[i,:] for i in range(3)]
    v=S.Matrix([0,1,rt])/S.sqrt(3); V=sm(v*v.T)
    # X first rank2 kernel E1; Q=E2 and V nonorthogonal distinct.
    X=S.Matrix([[0,0,0],[0,2,rt/2],[0,rt/2,3]])
    Y=S.Matrix([[1,0,Q(1,2)],[0,0,0],[Q(1,2),0,4]]) # kernel E2, residual c rational
    Z=S.Matrix([[2,rt/3,0],[rt/3,5,0],[0,0,0]]) # kernel E3, residual c^2 rational
    z=S.Matrix([0,rt,-1])/S.sqrt(3); W=sm(z*z.T)
    B=sm(2*E[0]+3*W+(S.sqrt(3)/2)*(S.eye(3)[:,0]*z.T+z*S.eye(3)[0,:])) # kernel V
    lines=E+[V]; mixed=[X,Y,Z,B]
    for T,K in zip(mixed,lines):
        assert T.rank()==2 and sm(T*K)==S.zeros(3)
    # Direct determined reconstruction X on E1 plane.
    a,b,c=S.symbols('a b c')
    T=S.Matrix([[0,0,0],[0,a,c],[0,c,b]])
    sol=S.solve([S.trace(T)-S.trace(X),tr(T,E[1])-tr(X,E[1]),tr(T,V)-tr(X,V)],(a,b,c))
    assert sm(T.subs(sol))==X
    # Residual formula on E3 plane and the non-axis V plane.
    alpha=tr(Z,E[0]); beta=tr(Z,E[1])
    assert alpha==2 and beta==5 and S.simplify((tr(Z,Z)-alpha**2-beta**2)/2)==Q(2,9)
    assert S.simplify((tr(B,B)-4-9)/2)==Q(3,4)
    allX=lines+mixed+[S.eye(3),S.zeros(3),Q(5,7)*E[0],Q(2,3)*(S.eye(3)-V)]
    for T in allX:
        psd3(T); psd3(sm(T.subs(rt,-rt))); assert S.trace(T).is_Rational
    gram=S.Matrix([[S.simplify(tr(T,U)) for U in allX] for T in allX])
    assert all(x.is_Rational for x in gram)
    G=S.diag(*([S.diag(2,4)]*3)); Ts=[restrict(T) for T in allX]
    Fs=lift(G,Ts,[Q(1,2),Q(1,2)])
    for i,j in product(range(len(allX)),repeat=2):
        assert tr(Ts[i],Ts[j])==2*gram[i,j]
        assert tr(Fs[i],Fs[j])==gram[i,j]
    print('good field: determined + residual unequal eigenvalues, non-axis kernel',len(allX),'labels',len(allX)**2,'Gram checks width',Fs[0].rows,'PASS')
    return len(allX)**2

def bad_case():
    a=rt/2; C=S.Matrix([[1,a,a],[a,1,a],[a,a,1]])
    psd3(C); assert C.rank()==3 and S.simplify(C.subs(rt,-rt).det()).is_negative
    Ps=[]
    for i in range(3):
        E=S.eye(3)[:,i]; Ps.append(E*E.T*C)
    E=S.eye(3)-Ps[0]; q=Q(1,2)
    Qp=sm(E*Ps[1]*E/(1-q)); Rp=sm(E*Ps[2]*E/(1-q))
    h=S.simplify(tr(Qp,Rp)-Q(1,2)); hh=S.simplify(h.subs(rt,-rt))
    assert -Q(1,2)<h<Q(1,2) and hh>Q(1,2) and not h.is_Rational
    H=Qp-E/2; J=Rp-E/2
    UV=S.Matrix([Q(1,10),Q(1,5)])
    coef=sm(S.Matrix([[Q(1,2),h],[h,Q(1,2)]]).inv()*UV)
    B=sm(coef[0]*H+coef[1]*J)
    X=sm(E+B)
    s=S.simplify(tr(B,B)); assert s>0 and s<2 and not s.is_Rational
    assert X.rank()==2 and sm(X*Ps[0])==S.zeros(3) and sm(X.T*C-C*X)==S.zeros(3)
    assert S.trace(X)==2 and all(S.simplify(tr(X,P)).is_Rational for P in Ps)
    assert not S.simplify(tr(X,X)).is_Rational
    assert S.simplify(s*h*h-2*UV[0]*UV[1]*h+(UV[0]**2+UV[1]**2)/2-s/4)==0
    # Every rational U,V in [-1,1] gives both quadratic roots inside.
    controls=0
    for u,v in product((Q(i,10) for i in range(-10,11)),repeat=2):
        d=(1-u*u)*(1-v*v); assert d>=0
        assert (1-u*v)**2-d==(u-v)**2 and (1+u*v)**2-d==(u+v)**2
        assert 1-u*v>=0 and 1+u*v>=0
        controls+=1
    # Explicit rational metric projection replacement of the only valid rank2 sector.
    J0=S.Matrix([[0,-1],[1,0]]); H0=Q(7,10)*S.eye(4)+Q(1,10)*S.kronecker_product(J0,S.eye(2))
    assert H0.T*H0==Q(1,2)*S.eye(4)
    D=S.BlockMatrix([[S.eye(4),H0,H0],[H0.T,S.eye(4),H0],[H0.T,H0.T,S.eye(4)]]).as_explicit()
    L,P=D.LDLdecomposition(hermitian=False); assert all(P[i,i]>0 for i in range(12)) and L*P*L.T==D
    Ts=[]
    for i in range(3):
        e=S.eye(12)[:,4*i:4*(i+1)]; T=e*e.T*D; Ts.append(T)
    original=Ps+[Q(3,2)*(S.eye(3)-P) for P in Ps]+[S.eye(3),S.zeros(3)]
    alt=Ts+[Q(3,2)*(S.eye(12)-T) for T in Ts]+[S.eye(12),S.zeros(12)]
    Fs=lift(D,alt,[Q(1,2)])
    for i,j in product(range(len(original)),repeat=2):
        g=S.simplify(tr(original[i],original[j])); assert g.is_Rational
        assert tr(Fs[i],Fs[j])==g
    print('bad three lines: irrational compatible mixed norm,',controls,'root-bound controls,',len(original)**2,'scaled-projection Gram checks width',Fs[0].rows,'PASS')
    return len(original)**2,controls
def main():
    x=good_case();y,z=bad_case();print('TOTAL',x+y,'exact literal Gram comparisons;',z,'root-bound controls')
if __name__=='__main__':main()
