#!/usr/bin/env python3
"""Exact rational metric and Euclidean projection descent, no floating point."""
import sympy as S
from itertools import combinations, product
from sympy.solvers.diophantine.diophantine import sum_of_squares
Q=S.Rational
def sm(M): return M.applyfunc(S.simplify)
def allzero(M): return sm(M)==S.zeros(*M.shape)
def psd(M,rank=None):
    # Principal minors exact for small original vector Gram.
    assert M==M.T
    for k in range(1,M.rows+1):
        for ids in combinations(range(M.rows),k):
            assert S.simplify(M.extract(ids,ids).det()).is_nonnegative is True
    if rank is not None: assert M.rank()==rank
def four(q):
    assert q>0 and q.is_Rational
    a,b=int(q.p),int(q.q)
    t=next(sum_of_squares(a*b,4,zeros=True))
    out=[Q(x,b) for x in t if x]
    assert sum(x*x for x in out)==q
    return out
def euclidean(G):
    assert G==G.T and all(x.is_Rational for x in G)
    L,D=G.LDLdecomposition(hermitian=False)
    assert L*D*L.T==G
    rows=[]
    for i in range(G.rows):
        for x in four(D[i,i]): rows.append(x*L.T[i,:])
    R=S.Matrix.vstack(*rows)
    assert R.T*R==G and R.rows<=4*G.rows
    return R
def trac(A,B): return S.trace(A*B)
def labels(n):
    # All projections, complements, full identity, zero, rational rescalings and repeated line.
    return [(i,False,Q(1)) for i in range(n)]+[(i,True,Q(1)) for i in range(n)]+[
        (-1,False,Q(1)),(-1,True,Q(1)),(0,False,Q(3,7)),(n-1,True,Q(5,6)),(0,False,Q(2))]
def label_matrix(T, lab):
    i,com,s=lab; U=S.eye(T[0].rows); X=U if i<0 else T[i]
    return s*(U-X if com else X)
def target_pair(A,la,lb):
    i,ci,s=la;j,cj,t=lb
    # I has trace3; other underlying projections rank1.
    ri=3 if i<0 else 1; rj=3 if j<0 else 1
    gij=rj if i<0 else ri if j<0 else S.simplify(A[i,j]**2)
    if ci and cj: gij=3-ri-rj+gij
    elif ci: gij=rj-gij
    elif cj: gij=ri-gij
    return s*t*gij
def replay_lifts(name,A,G,T,d):
    assert all(all(x.is_Rational for x in P) for P in T)
    R=euclidean(G); Gi=G.inv(); U=S.eye(G.rows)
    for P in T:
        assert P*P==P and P.T*G==G*P
        assert S.trace(P)==d
    assert G.rows==3*d
    labs=labels(len(T)); Ps=[label_matrix(T,l) for l in labs]
    lifts=[R*P*Gi*R.T for P in Ps]
    scales=four(Q(1,d))
    # Field degree power of 2: use the sharper one/two equal-copy normalization.
    k=d.bit_length()-1; assert 2**k==d
    scales=[Q(1,2**(k//2))] if k%2==0 else [Q(1,2**((k+1)//2))]*2
    assert sum(s*s for s in scales)==Q(1,d)
    for B,P,lab in zip(lifts,Ps,labs):
        assert B==B.T
        s=lab[2]
        assert B*B==s*B # nonnegative rational-scaled actual symmetric idempotent, incl zero
        assert S.trace(B)==S.trace(P)
        assert all(x.is_Rational for x in B)
    # Trace of literal direct sum of scaled copies is verified blockwise.
    Fs=[S.diag(*(a*B for a in scales)) for B in lifts]
    for i,la in enumerate(labs):
        for j,lb in enumerate(labs[:i+1]):
            g=target_pair(A,la,lb)
            assert trac(Ps[i],Ps[j])==d*g
            assert trac(Fs[i],Fs[j])==g
    n=len(labs)
    print(name, 'labels',n,'Gram',n*(n+1)//2,'Euclidean width',Fs[0].rows,'PASS')
    return n,n*(n+1)//2

def field_case(name,A,q):
    # q squarefree; C and all basis A entries lie in Q(sqrt(q)).
    n=A.rows; r=A.rank(); assert r<=3
    psd(A,r)
    H=sm(A.subs(S.sqrt(q),-S.sqrt(q))) # entries normalized first
    # substitute may not catch sqrt(q) represented in denominator; sm(A) uses rationalized values.
    assert H.rank()==r
    psd(H,r)
    # Rational Hilbert-Schmidt Gram selects independent observed line projector basis.
    M=sm(A.multiply_elementwise(A)); assert all(x.is_Rational for x in M)
    B=list(M.rref()[1]); assert len(B)<=6
    Cinds=next(t for t in combinations(B,r) if S.simplify(A.extract(t,t).det())!=0)
    C=A.extract(Cinds,Cinds); psd(C,r)
    C3=S.diag(C,S.eye(3-r))
    P=[]
    for i in B:
        w=sm(C.inv()*A.extract(Cinds,[i])); w=w.col_join(S.zeros(3-r,1))
        P.append(sm(w*w.T*C3))
    # Projector basis coefficients rational; verify reconstructed all original products.
    Mb=M.extract(B,B); Tall=[]
    for i in range(n):
        c=Mb.inv()*M.extract(B,[i]); assert all(x.is_Rational for x in c)
        T=sm(sum((x*Pj for x,Pj in zip(c,P)),S.zeros(3)))
        assert allzero(T*T-T) and allzero(T.T*C3-C3*T)
        Tall.append(T)
    for i,j in product(range(n),repeat=2): assert S.simplify(trac(Tall[i],Tall[j])-M[i,j])==0
    def coeff(x):
        x=S.simplify(x); y=S.simplify(x.subs(S.sqrt(q),-S.sqrt(q)))
        a=S.simplify((x+y)/2); b=S.simplify((x-y)/(2*S.sqrt(q)))
        assert a.is_Rational and b.is_Rational and S.simplify(a+b*S.sqrt(q)-x)==0
        return a,b
    def reg(x):
        a,b=coeff(x); return S.Matrix([[a,q*b],[b,a]])
    def restriction(X): return S.Matrix.vstack(*(S.Matrix.hstack(*(reg(X[i,j]) for j in range(X.cols))) for i in range(X.rows)))
    G=S.diag(*([S.diag(2,2*q)]*3))*restriction(C3)
    Ts=[restriction(T) for T in Tall]
    assert G==G.T
    print(name, "basis projectors",len(B),"actual lines",n,"degree 2")
    return replay_lifts(name,A,G,Ts,2)

def bad_three():
    a=S.sqrt(2)/2; A=S.Matrix([[1,a,a],[a,1,a],[a,a,1]])
    psd(A,3)
    B=sm(A.subs(S.sqrt(2),-S.sqrt(2)))
    assert S.simplify(B.det()).is_negative
    J=S.Matrix([[0,-1],[1,0]]); U=S.eye(2)
    W=S.kronecker_product(J,U)
    H=Q(7,10)*S.eye(4)+Q(1,10)*W
    assert H.T*H==Q(1,2)*S.eye(4)
    D=S.BlockMatrix([[S.eye(4),H,H],[H.T,S.eye(4),H],[H.T,H.T,S.eye(4)]]).as_explicit()
    # rational exact LDL certificates D positive
    L,Ds=D.LDLdecomposition(hermitian=False); assert all(Ds[i,i]>0 for i in range(12)) and L*Ds*L.T==D
    T=[]
    for i in range(3):
        E=S.eye(12)[:,4*i:4*(i+1)]
        T.append(E*E.T*D)
    return replay_lifts("three independent lines, bad conjugate",A,D,T,4)

def all_signs():
    # Exact control of every sign pattern on four equiangular lines.
    s=S.sqrt(5)/5; edges=list(combinations(range(4),2)); passed=0
    for sig in product([-1,1],repeat=6):
        A=S.eye(4)
        for (i,j),e in zip(edges,sig):A[i,j]=A[j,i]=e*s
        if S.simplify(A.det())!=0:continue
        # All 3-by-3 principal minors (diagonals and 2-minors obvious).
        if not all(S.simplify(A.extract(t,t).det()).is_nonnegative is True for t in combinations(range(4),3)):continue
        B=sm(A.subs(S.sqrt(5),-S.sqrt(5)))
        psd(B,3);passed+=1
    assert passed>0
    print('equiangular all sign patterns: 64 tested;',passed,'rank3 PSD Gram and conjugate PSD PASS')

def main():
    s=S.sqrt(5)/5
    A=S.Matrix([[1,s,s,s],[s,1,s,-s],[s,s,1,s],[s,-s,s,1]])
    vals=[field_case("four equiangular lines, nontrivial sign classes",A,5)]
    # E1,E2,E3 and plus/minus 45-degree pair. Five distinct lines, rank 3,
    # with multiple dependent triples in the full list; a basis selection retains four.
    U=S.Matrix([[1,0,0,S.sqrt(2)/2,S.sqrt(2)/2],[0,1,0,S.sqrt(2)/2,-S.sqrt(2)/2],[0,0,1,0,0]])
    A=sm(U.T*U)
    vals.append(field_case("five lines, zero overlaps and rational line dependence",A,2))
    vals.append(bad_three()); all_signs()
    print('TOTAL',sum(a for a,b in vals),'actual labels',sum(b for a,b in vals),'literal rational Gram comparisons')
if __name__=='__main__': main()
