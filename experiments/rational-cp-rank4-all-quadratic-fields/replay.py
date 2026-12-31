# Exact constructive rank-four CP obstruction for every positive nonsquare D.
# Standard library only; fixed nine-point universal determinant certificate and exact D=3,5 controls.
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm, isqrt
from functools import reduce
from hashlib import sha256
import json

def E(z):
    return 8848*z**5-801121*z**4+2070858*z**3-932619*z**2-679782*z+7560
def O(z):
    return 96*z**5-127478*z**4-791181*z**3+2479154*z**2-2020107*z-36756
def detF(A):
    A=[list(map(F,row)) for row in A];d=F(1);n=len(A)
    for j in range(n):
        p=next((i for i in range(j,n) if A[i][j]),None)
        if p is None:return F(0)
        if p!=j:A[p],A[j]=A[j],A[p];d=-d
        z=A[j][j];d*=z
        for i in range(j+1,n):
            if not A[i][j]:continue
            x=A[i][j]/z
            A[i]=[u-x*v for u,v in zip(A[i],A[j])]
    return d
def rank_polynomial_certificate():
    # Rows (u^i v^j) are multiplied by the square of their v-denominator.
    # Each of first 5 rows has degree <=2; last rows have degrees <=4,2,4,4.
    # Therefore det degree <=24; 25 exact evaluations prove the polynomial identity.
    for t in range(-12,13):
        P=list(zip([-5*t,-4*t,-3*t,-2*t,-t],map(F,[-6,-5,-3,-2,-1]),[1]*5))
        P+=[(1,F(t*(4*t-1),4*t+1),4*t+1),(2,F(t),1),(3,F(t*(4*t+1),4*t-1),4*t-1),(4,F(t*(2*t+1),2*t-1),2*t-1)]
        M=[[F(u)**i*v**j*z*z for i in range(3) for j in range(3)] for u,v,z in P]
        assert detF(M)==48*t**5*(E(t*t)+t*O(t*t))
    assert [(E(z)%5,O(z)%5) for z in range(5)]==[(0,4),(4,3),(4,2),(2,2),(1,2)]
    print('fixed nine-point determinant polynomial: 25 exact evaluations; nonzero for every nonsquare integer D')

def run(D, literal=False):
    assert D>1 and isqrt(D)**2!=D
    def K(a=0,b=0):return F(a),F(b)
    Z=K();I=K(1);T=K(0,1)
    def add(x,y):return K(x[0]+y[0],x[1]+y[1])
    def neg(x):return K(-x[0],-x[1])
    def sub(x,y):return add(x,neg(y))
    def mul(x,y):return K(x[0]*y[0]+D*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
    def inv(x):
        d=x[0]*x[0]-D*x[1]*x[1]
        assert d
        return K(x[0]/d,-x[1]/d)
    def div(x,y):return mul(x,inv(y))
    def sig(x):return K(x[0],-x[1])
    def sign(x):
        a,b=x
        if a>=0 and b>=0:return int(a>0 or b>0)
        if a<=0 and b<=0:return -int(a<0 or b<0)
        z=a*a-D*b*b
        assert z!=0
        return (1 if z>0 else -1)*(1 if a>0 else -1)
    def ks(xs):return reduce(add,xs,Z)
    def q(x):
        return sub(mul(K(1-D*D),sub(mul(x[0],x[3]),mul(x[1],x[2]))),
                   mul(K(0,2),add(mul(K(D),mul(x[0],x[2])),mul(x[1],x[3]))))
    def pol(x,y):return sub(sub(q([add(a,b) for a,b in zip(x,y)]),q(x)),q(y))
    def qsig(x):return sig(q([sig(z) for z in x]))
    def atom(u,v):
        return [add(I,mul(T,v)),sub(v,K(0,D)),
                mul(u,sub(I,mul(T,v))),mul(u,add(K(0,D),v))]
    def normminus(r):
        return mul(T,div(add(I,K(0,r)),sub(I,K(0,r))))
    pairs=list(combinations(range(4),2))+[(i,i) for i in range(4)]
    def tensor(b):return [mul(b[i],b[j]) for i,j in pairs]
    def rref(A,rhs=None):
        M=[list(row)+([rhs[i]] if rhs is not None else []) for i,row in enumerate(A)]
        n=len(A[0]);rank=0;ps=[]
        for j in range(n):
            p=next((i for i in range(rank,len(M)) if M[i][j]!=Z),None)
            if p is None:continue
            M[p],M[rank]=M[rank],M[p];d=M[rank][j];M[rank]=[div(x,d) for x in M[rank]]
            for i in range(len(M)):
                if i==rank:continue
                a=M[i][j]
                if a!=Z:M[i]=[sub(x,mul(a,y)) for x,y in zip(M[i],M[rank])]
            ps.append(j);rank+=1
            if rank==len(M):break
        if rhs is not None and any(all(x==Z for x in row[:-1]) and row[-1]!=Z for row in M):return None
        return M,ps
    def tensor_rank(P):
        return len(rref(list(map(list,zip(*(tensor(atom(*p)) for p in P)))))[1])
    # Fixed simple monotone parameters are attempted first; if they do not span, certified fallback.
    P=[(K(0,-i),K(v)) for i,v in zip([5,4,3,2,1],[-6,-5,-3,-2,-1])]
    P += [(K(i),normminus(r)) for i,r in enumerate([F(-1,4*D),F(0),F(1,4*D),F(1,2*D)],1)]
    assert E(D)%5!=0 or O(D)%5!=0
    assert tensor_rank(P)==9
    assert all(sign(sub(P[j][0],P[i][0]))>0 and sign(sub(P[j][1],P[i][1]))>0 for i,j in combinations(range(9),2))
    B=[atom(*p) for p in P]
    assert all(q(b)==Z and pol(b,[sig(x) for x in b])==Z and sign(q([sig(x) for x in b]))>0 for b in B)
    assert all(sign(qsig(b))>0 for b in B[:5]) and all(sign(qsig(b))<0 for b in B[5:])
    assert all(sign(pol(a,b))>0 for a,b in combinations(B,2))
    # Balance the conjugate pairing, then rationalize the SPD Gram in both rational hyperplanes.
    alpha=div(neg(ks(qsig(b) for b in B[:5])),ks(qsig(b) for b in B[5:]))
    mu=[I]*5+[alpha]*4
    assert sign(alpha)>0
    G0=[[ks(mul(w,mul(b[i],b[j])) for w,b in zip(mu,B)) for j in range(4)] for i in range(4)]
    assert ks(mul(w,qsig(b)) for w,b in zip(mu,B))==Z
    # Both rational hyperplanes: G_13 D + G_24 = 0, G_14-G_23 = 0 (zero-based shifted below).
    assert add(mul(K(D),G0[0][2]),G0[1][3])==Z and sub(G0[0][3],G0[1][2])==Z
    Aeq=[[mul(b[i],b[j]) for b in B] for i,j in pairs]
    def bracket(m):
        p=10**m;z=isqrt(D*p*p)
        return F(z,p),F(z+1,p)
    m=1
    while True:
        lo,hi=bracket(m)
        # Rational covariance obtained by substituting a rational approximant into G0 entries.
        GT=[[a+lo*b for a,b in row] for row in G0]
        sol=rref(Aeq,[K(GT[i][j]) for i,j in pairs])
        assert sol is not None and len(sol[1])==9
        W=[sol[0][i][-1] for i in range(9)] # pivots in order 0..8
        if all(sign(w)>0 for w in W):break
        m+=1
    L=lcm(*(x.denominator for row in GT for x in row))
    W=[mul(K(L),w) for w in W]
    G=[[int(L*x) for x in row] for row in GT]
    assert all(ks(mul(w,mul(b[i],b[j])) for w,b in zip(W,B))==K(G[i][j]) for i in range(4) for j in range(4))
    assert any(sign(sig(w))<0 for w in W)
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    def det(A):
        if len(A)==1:return A[0][0]
        return sum((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]]) for j in range(len(A)))
    assert det(G)>0
    # Rational cone thickening, exact positive cross polar tests and a pointedness functional.
    def primitive(a):
        g=reduce(gcd,map(abs,a));assert g
        return tuple(x//g for x in a)
    def toZ(a):
        d=lcm(*(x.denominator for x in a))
        return primitive(tuple(int(x*d) for x in a))
    m2=1
    while True:
        lo,hi=bracket(m2)
        Y=[toZ([a+z*b for a,b in r]) for z in [lo,hi] for r in B]
        # Mx first coordinate is x_1-t x_2, strictly positive on actual atoms.
        Lpoint=[F(1),-lo,F(0),F(0)]
        if all(dot(Lpoint,y)>0 for y in Y) and all(sign(pol(list(map(K,Y[i])),list(map(K,Y[j]))))>0 for i,j in combinations(range(18),2) if i%9!=j%9):break
        m2+=1
    assert any(det(list(g))!=0 for g in combinations(Y,4))
    R=set()
    for rows in combinations(Y,3):
        r=tuple((-1)**i*det([x[:i]+x[i+1:] for x in rows]) for i in range(4))
        if not any(r):continue
        ds=[dot(r,y) for y in Y]
        if min(ds)>=0:R.add(primitive(r))
        elif max(ds)<=0:R.add(primitive(tuple(-x for x in r)))
    R=sorted(R);n=len(R)
    assert n<=32 and any(det(list(rows))!=0 for rows in combinations(R,4))
    A=[[sum(r[i]*G[i][j]*s[j] for i in range(4) for j in range(4)) for s in R] for r in R]
    C=[[ks(mul(K(r[k]),b[k]) for k in range(4)) for b in B] for r in R]
    assert all(sign(c)>=0 for row in C for c in row)
    assert all(sum(c==Z for c in row)<=2 for row in C)
    for i in range(n):
        for j in range(n):
            assert ks(mul(w,mul(C[i][k],C[j][k])) for k,w in enumerate(W))==K(A[i][j])
            assert A[i][j]>0
    def hashmat(M):return sha256(('\n'.join(','.join(map(str,row)) for row in M)+'\n').encode()).hexdigest()
    print('D',D,'order',n,'rank4 cp-rank9 all positive, exact rationalization digit',m,'thickening digit',m2,'negative weight conjugates',sum(sign(sig(w))<0 for w in W),'A SHA256',hashmat(A))
    if literal:
        print(json.dumps(dict(D=D,P=[[[str(z) for z in u],[str(z) for z in v]] for u,v in P],
                              G=G,R=R,W=[[str(z) for z in w] for w in W],A_SHA=hashmat(A))))
    return n

if __name__=='__main__':
    import sys
    rank_polynomial_certificate()
    ds=[int(x) for x in sys.argv[1:] if x!='--literal'] or [3,5]
    for D in ds:run(D,'--literal' in sys.argv)
