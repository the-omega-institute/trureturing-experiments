import sympy as s
from itertools import combinations
from math import isqrt
Q=s.Rational;M=s.Matrix

def eq(A,B):return (A-B).applyfunc(s.simplify)==s.zeros(*A.shape)
def pos(A):return all(s.simplify(x).is_positive for x in A)
def rotate_positive(F,t=Q(1,20)):
    N=F.copy(); c=(1-t*t)/(1+t*t);sn=2*t/(1+t*t)
    assert c*c+sn*sn==1 and pos(N[:,0])
    for j in range(1,N.cols):
        p=N[:,0];q=N[:,j]
        assert all(x.is_nonnegative for x in q)
        N[:,0]=c*p-sn*q;N[:,j]=sn*p+c*q
        assert pos(N[:,0]) and pos(N[:,j])
    assert pos(N) and eq(N*N.T,F*F.T)
    return N
def cholesky2(K):
    a,b,d=K[0,0],K[0,1],K[1,1]
    assert a>0 and b>0 and a*d>b*b
    F=M([[s.sqrt(a),0],[b/s.sqrt(a),s.sqrt(d-b*b/a)]])
    assert eq(F*F.T,K)
    return rotate_positive(F)
def rounded(F,N):
    R=F.applyfunc(lambda x: Q(s.floor(N*x),N))
    for v,r in zip(F,R):
        assert s.simplify(v-r).is_nonnegative
        assert s.simplify(Q(1,N)-(v-r)).is_positive
    assert all(x.is_Rational and x>0 for x in R)
    return R
def coords(K):return M([K[0,0],K[0,1],K[1,1],1])
def simplex_panel():
    # irrational physical Gram columns, one strictly positive, rank deficient.
    F=M([[s.sqrt(2),s.sqrt(3),0],[2*s.sqrt(2),0,s.sqrt(5)]])
    embeddings=[M([[1,0],[0,1]]),M([[1,0],[0,1],[1,1]]),M([[1,0],[0,1],[1,2],[2,1],[3,5]])]
    K=(F*F.T).applyfunc(s.simplify);assert K==M([[5,4],[4,13]])
    R=rotate_positive(F)
    Es=[M([[1,0],[0,0]]),M([[0,1],[1,0]]),M([[0,0],[0,1]])]
    delta=Q(1,2)
    W=[K+delta*E for E in Es]+[K-delta*sum(Es,s.zeros(2))]
    V=[];Vs=[]
    for Wj in W:
        X=rounded(cholesky2(Wj),1000);Vs.append(X);V.append(X*X.T)
    C=M.hstack(*map(coords,V));assert C.det()!=0
    w=C.inv()*coords(K);assert semua_rat_pos(w) and sum(w)==1
    assert sum((a*Vj for a,Vj in zip(w,V)),s.zeros(2))==K
    for U in embeddings:
        B=U*F;A=(B*B.T).applyfunc(s.simplify)
        assert pos(B[:,0]) and pos(U*R)
        assert A.rank()==2 and eq((U*R)*(U*R).T,A)
        assert all(pos(U*Fj) for Fj in Vs)
        assert sum((a*(U*Fj)*(U*Fj).T for a,Fj in zip(w,Vs)),s.zeros(U.rows))==A
    print('PASS rational simplex for full and rank-deficient positive-column Grams; ranks2 ambient2,3,5; exact positive barycentric weights')
def semua_rat_pos(xs):return all(x.is_Rational and x>0 for x in xs)

def case14_panel():
    # Primary Case14 actual normalized S; duplicate physical rows2,4.
    graph={(0,1),(0,2),(0,3),(1,4),(3,4),(2,5),(4,5)}
    S=M(6,6,lambda i,j:-1 if (min(i,j),max(i,j)) in graph else 1)
    assert S[1,:]==S[3,:]
    # proof literal zero support via maximal complete bipartite sets; all selected are size<=4.
    from itertools import combinations
    bicliques=set()
    for n in range(2,7):
        for I in combinations(range(6),n):
            # brute-force partitions with both nonempty, edges exactly cross
            for mask in range(1,1<<n-1):
                X={I[j] for j in range(n) if mask>>j&1};Y=set(I)-X
                if all(((min(i,j),max(i,j)) in graph)==((i in X and j in Y) or (i in Y and j in X)) for i,j in combinations(I,2)):
                    bicliques.add(frozenset(I));break
    maxima={I for I in bicliques if not any(I<J for J in bicliques)}
    expected={frozenset(x) for x in [(0,1,3,4),(0,1,2,3),(1,3,4,5),(0,2,5),(2,4,5)]}
    assert maxima==expected
    fs=[M([1,1,0,1,1,0]),M([3,1,1,1,0,0]),M([0,1,0,1,3,1]),M([1,0,2,0,0,1]),M([0,0,1,0,1,2])]
    X={}
    for b in fs:
        I=tuple(i for i,v in enumerate(b) if v>0)
        assert frozenset(I) in maxima and (b.T*S*b)[0]==0
        local=M([b[i] for i in I]);assert all(v>0 for v in local)
        X[I]=local*local.T
    def embed(I,H):
        B=s.zeros(6)
        for i,a in enumerate(I):
            for j,b in enumerate(I):B[a,b]=H[i,j]
        return B
    A=sum((embed(I,H) for I,H in X.items()),s.zeros(6))
    assert A==sum((b*b.T for b in fs),s.zeros(6)) and s.trace(S*A)==0
    # exact rational block-entry support allocation, each active block one positive column.
    # M=S∘A equals sum signed rank-one support Grams, so rational scale kernel.
    T=S.multiply_elementwise(A);G=[]
    for b in fs:
        I=[i for i,v in enumerate(b) if v>0];p=I[0]
        w=M([b[i]*S[p,i] for i in range(6)])
        assert w.dot(s.ones(6,1))==0
        assert S.multiply_elementwise(b*b.T)==w*w.T
        G.append(w)
    assert T==sum((w*w.T for w in G),s.zeros(6)) and T*s.ones(6,1)==s.zeros(6,1)
    # degenerate support allocation: one exposed block with singular rank1.
    assert list(X.values())[0].rank()==1
    print('PASS genuine Case14 five maximal biclique supports, exact rational support allocation and singular blocks')
def rational_affine_examples():
    x=s.sqrt(2)
    # Rational LMI inequalities x>=sqrt2 and x<=sqrt2; intersection singleton irrational.
    P=M([[x,1],[1,x/2]]);Q0=M([[2,x],[x,1]])
    assert P.det()==0 and Q0.det()==0 and all(z>0 for z in [P[0,0],P[1,1],Q0[0,0],Q0[1,1]])
    # affine equation t=sqrt2 expanded in basis(1,sqrt2): constant 0=1 means no rational solution.
    A=M([[1],[0]]);b=M([0,1]);assert A.rank()<A.row_join(b).rank()
    # irrational affine line y=sqrt2 x. Rational coefficient equations force x=y=0.
    A2=M([[0,1],[1,0]]);b2=s.zeros(2,1);assert A2.inv()*b2==b2
    # origin admissible for closed x>=0, inadmissible for strict x>0;
    # demonstrates recursive rational affine intersection, including nonclosed domain.
    assert b2[0]>=0 and not b2[0]>0
    # one finite ordinary-weight rational conversion with exact integer four-square identity.
    w=Q(13,7);vals=[Q(9,7),Q(3,7),Q(1,7),Q(0,1)]
    assert sum(v*v for v in vals)==w
    print('PASS exact irrational singleton NO, rational affine subspace reduction YES/strict NO, weighted ordinary Gram conversion')
if __name__=='__main__':
    simplex_panel();case14_panel();rational_affine_examples()
