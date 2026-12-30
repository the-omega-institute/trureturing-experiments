from fractions import Fraction as F
from itertools import product,permutations
def good(v):
    if all(x==0 for x in v):return True
    a=[x for x in v if x]
    return len(a)==2 and a[0]==a[1]
for r in (1,2,3):
    vals=range(1,2**r)
    vecs=[(0,0,0)]+[v for a in vals for v in sorted(set(permutations((0,a,a))))]
    cnt=0;rect=0;off=0
    for A in product(vecs,repeat=3):
        if not all(good(tuple(x^y for x,y in zip(A[i],A[j]))) for i in range(3) for j in range(i)):continue
        cols=list(zip(*A))
        if not all(good(c) for c in cols):continue
        if not all(good(tuple(x^y for x,y in zip(cols[i],cols[j]))) for i in range(3) for j in range(i)):continue
        classes={x for row in A for x in row if x}
        assert len(classes)<=1
        cnt+=1
        n=sum(bool(x) for row in A for x in row)
        if n==4:
            rect+=1
            assert sum(any(row) for row in A)==2 and sum(any(col) for col in cols)==2
        elif n==6:
            off+=1
            assert all(sum(bool(x) for x in row)==2 for row in A)
            assert all(sum(bool(x) for x in col)==2 for col in cols)
        else:assert n==0
    assert cnt==1+15*(2**r-1) and rect==9*(2**r-1) and off==6*(2**r-1)
    print("class",r,cnt,rect,off)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def outer(a,b):return [[x*y for y in b] for x in a]
def perp(a):return (a[1],-a[0])
def join(A,B,C,D):return [A[0]+B[0],A[1]+B[1],C[0]+D[0],C[1]+D[1]]
def check(U,X):
    assert all(abs(U[i][j])==X[i][j] for i in range(4) for j in range(4))
    assert all(dot(U[i],U[j])==(i==j) for i in range(4) for j in range(4))
P=[(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(8,17),F(15,17))]
cnt=0
for u,v,r,s in product(P,repeat=4):
    U=join(outer(u,r),outer(perp(u),s),outer(v,perp(r)),outer(perp(v),perp(s)))
    X=join(outer(u,r),outer(u[::-1],s),outer(v,r[::-1]),outer(v[::-1],s[::-1]))
    check(U,X);cnt+=1
# unequal rectangle: H entries represented by common sqrt(2) denominators.
# Instead use U scaled by sqrt(2), X likewise, so Gram=2I exactly.
for l,m in P:
    H=[[F(1),F(1)],[F(1),F(-1)]]
    sc=lambda t:[[t*v for v in row] for row in H]
    U=join(sc(l),sc(m),sc(m),sc(-l))
    assert all(dot(U[i],U[j])==2*(i==j) for i in range(4) for j in range(4))
    assert all(abs(U[i][j])==(l if (i<2)==(j<2) else m) for i in range(4) for j in range(4))
for q in ((F(1,2),)*4,(F(1,5),F(2,5),F(2,5),F(4,5)),(F(83,205),F(144,205),F(96,205),F(72,205))):
    a,b,c,d=q
    assert dot(q,q)==1
    U=[[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]]
    X=[[a,b,c,d],[b,a,d,c],[c,d,a,b],[d,c,b,a]]
    check(U,X)
print("rectangle lifts",cnt,"unequal controls",len(P),"quaternion controls",3)
