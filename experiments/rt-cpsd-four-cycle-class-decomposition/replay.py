from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict

def clusters(W):
    E=[(i,j) for i,r in enumerate(W) for j,x in enumerate(r) if x]
    par={e:e for e in E};S=set(E)
    def rt(e):
        while par[e]!=e:par[e]=par[par[e]];e=par[e]
        return e
    def un(a,b):par[rt(a)]=rt(b)
    for i,k in combinations(range(len(W)),2):
        for j,l in combinations(range(len(W[0])),2):
            e=[(i,j),(i,l),(k,j),(k,l)]
            if set(e)<=S:
                for x in e[1:]:un(e[0],x)
    C=defaultdict(set)
    for e in E:C[rt(e)].add(e)
    return list(C.values())
def mm(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def tp(A):return list(map(list,zip(*A)))
def trp(A,B):return sum(x*y for r,s in zip(A,tp(B)) for x,y in zip(r,s))
def mat(n,f):return [[F(f(i,j)) for j in range(n)] for i in range(n)]
def add(A,B):return [[x+y for x,y in zip(r,s)] for r,s in zip(A,B)]
def sm(n,As):
    A=mat(n,lambda i,j:0)
    for B in As:A=add(A,B)
    return A
def eye(n):return mat(n,lambda i,j:i==j)
def zero(n):return mat(n,lambda i,j:0)
def diag(n,ix):return mat(n,lambda i,j:i==j and i in ix)

# Actual rectangular factor partitions with two quantum C4 classes sharing a
# physical left vertex, a chain of singleton classes, unequal eigenweights,
# and zero row/column. Construct actual PSD Gram weighted by S^2 exactly.
def operator_case():
    # block1 left(0,1),right(0,1); block2 left(1,2),right(2,3);
    # singleton(3,1), singleton(3,4), singleton(4,4); row5,col5 zero.
    n=7;ls=[0,1,1,2,3,3,4];rs=[0,1,2,3,1,4,4];w=[2,2,3,3,5,7,11]
    H=eye(n)
    for k,a,b in [(0,F(3,5),F(4,5)),(2,F(5,13),F(12,13))]:
        H[k][k]=a;H[k][k+1]=-b;H[k+1][k]=b;H[k+1][k+1]=a
    assert mm(H,tp(H))==eye(n)
    P=[diag(n,[z for z in range(n) if ls[z]==i]) for i in range(6)]
    Q=[mm(mm(H,diag(n,[z for z in range(n) if rs[z]==j])),tp(H)) for j in range(6)]
    S2=mat(n,lambda i,j:w[i] if i==j else 0)
    W=[[trp(mm(S2,A),B) for B in Q] for A in P]
    C=clusters(W);assert sorted(map(len,C))==[1,1,1,4,4]
    R=[];Wpieces=[]
    for c in C:
        PP=[];QQ=[]
        for i,A in enumerate(P):
            T=sm(n,[Q[j] for j in range(6) if (i,j) in c])
            assert mm(A,T)==mm(T,A)
            PP.append(mm(A,T))
        for j,B in enumerate(Q):
            T=sm(n,[P[i] for i in range(6) if (i,j) in c])
            assert mm(B,T)==mm(T,B)
            QQ.append(mm(B,T))
        assert sm(n,PP)==sm(n,QQ)
        R.append(sm(n,PP))
        for A in PP+QQ:
            assert A==tp(A) and mm(A,A)==A and mm(S2,A)==mm(A,S2)
        U=[[trp(mm(S2,A),B) for B in QQ] for A in PP]
        assert U==[[W[i][j] if (i,j) in c else 0 for j in range(6)]for i in range(6)]
        assert [trp(mm(S2,A),A) for A in PP]==list(map(sum,U))
        assert [trp(mm(S2,A),A) for A in QQ]==list(map(sum,zip(*U)))
        Wpieces.append(U)
    assert sm(n,R)==eye(n)
    for i,j in combinations(range(len(R)),2):assert mm(R[i],R[j])==zero(n)
    assert sorted(trp(x,x) for x in R)==[1,1,1,2,2]
    return len(C),len(P)*len(Q)

def positive_witness():
    M=1000;n=6;v=[M]+[1]*5
    H=mat(n,lambda i,j:F(i==j)-F(2*v[i]*v[j],M*M+5))
    assert mm(H,tp(H))==eye(n) and all(x for r in H for x in r)
    L=[[0,1,2],[3],[4],[5]];R=[[0],[1],[2],[3,4,5]]
    W0=[[F(w,3) for w in r] for r in [[1,1,1,0],[2,0,0,1],[0,2,0,1],[0,0,2,1]]]
    assert len(clusters(W0))==sum(x>0 for r in W0 for x in r)==9
    W=[[F(sum(H[r][s]**2 for r in L[i] for s in R[j]),3)+F(2,3)*int(i==j+1 and j<3) for j in range(4)] for i in range(4)]
    assert all(sum(r)==1 for r in W) and all(sum(c)==1 for c in zip(*W))
    assert all(x>0 for r in W for x in r)
    delta=F(1,10000)
    assert all(W[i][j]<delta for i,j in product(range(4),repeat=2) if not W0[i][j])
    assert all(W[0][j]>F(1,4) for j in range(3))
    assert F(1,8)**2>9*delta and 18*delta*16<F(1,4)
    for j,k in combinations(range(3),2):assert all(not(W0[i][j] and W0[i][k]) for i in range(1,4))
    # Complete literal common S^2 and two partitions for 9D Gram.
    n=9
    PP=[diag(n,L[i]+([5+i] if i else [])) for i in range(4)]
    QQ=[]
    for j in range(4):
        A=mm(mm(H,diag(6,R[j])),tp(H))
        Q=mat(n,lambda r,s:A[r][s] if r<6 and s<6 else int(r==s and j<3 and r==6+j))
        QQ.append(Q)
    S2=mat(n,lambda i,j:F(1 if i<6 else 2,3) if i==j else 0)
    assert sm(n,PP)==sm(n,QQ)==eye(n)
    for P in PP+QQ:assert P==tp(P) and mm(P,P)==P and mm(P,S2)==mm(S2,P)
    G=[[trp(mm(S2,A),B) for B in PP+QQ] for A in PP+QQ]
    for i,j in product(range(8),repeat=2):
        want=F(i==j) if (i<4)==(j<4) else W[i][j-4] if i<4 else W[j][i-4]
        assert G[i][j]==want
    return W

def plane(q):
    # Prime q; represent projective points/line coefficients by leading entry1.
    V=[x for x in product(range(q),repeat=3) if any(x) and next(a for a in x if a)==1]
    n=q*q+q+1;assert len(V)==n
    W=[[F(int(sum(a*b for a,b in zip(x,y))%q==0),q+1) for y in V]for x in V]
    assert all(sum(r)==1 for r in W) and all(sum(c)==1 for c in zip(*W))
    for i,k in combinations(range(n),2):assert sum(bool(x and y) for x,y in zip(W[i],W[k]))==1
    assert sum(x>0 for r in W for x in r)==n*(q+1)
    return n,n*(q+1)

# Exhaustive graph-only local class implication on 3×3 masks.
controls=0
for mask in range(1,1<<9):
    W=[[int(bool(mask&(1<<(3*i+j)))) for j in range(3)]for i in range(3)]
    C=clusters(W);cs={e:c for c in C for e in c}
    for i in range(3):
        for j,l in combinations(range(3),2):
            if W[i][j] and W[i][l] and cs[i,j]!=cs[i,l]:
                assert all(not(W[k][j] and W[k][l]) for k in range(3) if k!=i)
                controls+=1
    for j in range(3):
        for i,k in combinations(range(3),2):
            if W[i][j] and W[k][j] and cs[i,j]!=cs[k,j]:
                assert all(not(W[i][l] and W[k][l]) for l in range(3) if l!=j)
                controls+=1
print('PASS 511 masks',controls,'cross-class unique-common-neighbor implications')
print('PASS mixed weighted operator split',operator_case())
print('PASS 4x4 positive rational witness',positive_witness())
for q in [2,3,5,7]:print('PASS projective plane',q,plane(q))
