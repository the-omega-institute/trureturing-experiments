from fractions import Fraction as F
from itertools import product

def form(z,w,A):
    return sum(z[i]*A[i][j]*w[j] for i in range(3) for j in range(3))
def gate_matrix(M,h):
    return [[(M[i][j]*h[i]/h[j]+M[j][i]*h[j]/h[i])/2-1 for j in range(3)] for i in range(3)]
def matrix(t,p,edge_set):
    C=[[1+x*x if i==j else 1-p[i]*p[j] if (min(i,j),max(i,j)) in edge_set else t for j in range(3)] for i,x in enumerate(p)]
    M=[[C[i][j] if i==j else C[i][j]**2/t if i<j and (i,j) in edge_set else t for j in range(3)] for i in range(3)]
    return C,M

def test_pair_rays(t,p,C,M,center,j,k):
    h=[F(1)]*3
    h[j]=M[center][j]/C[center][j]
    h[k]=M[center][k]/C[center][k]
    A=gate_matrix(M,h)
    z=[F(0)]*3; w=z[:]
    z[center],z[j]=p[j],p[center]
    w[center],w[k]=p[k],p[center]
    assert form(z,z,A)==form(w,w,A)==0
    assert form(z,w,A)==p[center]**2*(A[j][k]-p[j]*p[k])
    v=[z[i]+w[i] for i in range(3)]
    assert form(v,v,A)==2*form(z,w,A)
    return A[j][k]+1,form(v,v,A)

if __name__=="__main__":
    grid=[F(i,16) for i in range(1,17)]
    counts=[0]*7
    for t in [F(i,20) for i in range(10,20)]+[F(99,100),F(999,1000)]:
        assert 2-t-(t**3+1/t)/2==(1-t)*(t**3+t*t+3*t-1)/(2*t)>0
        for p in product(grid,repeat=3):
            common=[(0,1),(0,2),(1,2)]
            E={ij for ij in common if p[ij[0]]*p[ij[1]]<=1-t}
            if len(E)>=2:
                for i in range(3):
                    j,k=[x for x in range(3) if x!=i]
                    if (min(i,j),max(i,j)) not in E or (min(i,k),max(i,k)) not in E:
                        continue
                    if p[j]*p[k]>=1-t:
                        # Actual nonedge hypothesis, both floor even at equality.
                        C,M=matrix(t,p,{(min(i,j),max(i,j)),(min(i,k),max(i,k))})
                        c,q=test_pair_rays(t,p,C,M,i,j,k)
                        assert c<2-t and q<0
                        counts[0]+=1
            if len(E)==3:
                C,M=matrix(t,p,E)
                cs=[C[0][1],C[1][2],C[0][2]]
                V=cs[0]*cs[1]/(t*cs[2]); cmin=min(cs)
                bad=False
                for i in range(3):
                    j,k=[x for x in range(3) if x!=i]
                    c,q=test_pair_rays(t,p,C,M,i,j,k)
                    assert c==C[j][k]*(V+1/V)/2
                    bad|=q<0
                    counts[1]+=1
                if V<=1:
                    assert V>=cmin and cmin*(V+1/V)/2<1 and bad
                    counts[2]+=1
                if cmin==t:
                    assert bad
                    counts[3]+=1
                if not bad:
                    assert cmin>t and V>1
                    counts[4]+=1
                counts[5]+=bad
                counts[6]+=1
    print("PASS | hypothetical exact pair geometry panels (not realized optima): P3 contradictions, triple pair cross identities, reverse cycle, floor, surviving necessary tests, failed necessary tests, total triples",counts)

    # Synthetic exact normalized semiseparable geometry, NOT actual optimal laws.
    from random import Random
    rng=Random(20261229)
    controls=0
    for test in range(500):
        t=F(rng.randrange(50,99),100); m=5
        p=[(1-t)*F(rng.randrange(1,20),200) for _ in range(m)]
        d=[F(rng.randrange(9,11),10) for _ in range(m)]
        H=[[d[i] if i==j else (1-p[i]*p[j])/t*F(1,8**abs(i-j)) for j in range(m)] for i in range(m)]
        assert all(H[i][i]>sum(H[i][j] for j in range(m) if i!=j) for i in range(m))
        for j in range(1,m):
            for k in range(j+1,m):
                V=H[0][j]*H[j][k]/H[0][k]
                assert V>1
                r=H[j][k]-H[0][j]*H[0][k]/d[0]
                assert r==H[j][k]*(1-H[0][j]**2/d[0]/V)>0
                controls+=1
    print("PASS synthetic first Schur pivot offdiagonal identities",controls)

    # Full signless Schur theorem controls; synthetic exact matrices obey all
    # algebraic premises (not represented as sampled physical optimizing laws).
    steps=0; triples=0; negative_correction=0
    for test in range(220):
        m=rng.randrange(3,13); t=F(rng.randrange(50,99),100)
        p=[(1-t)*F(rng.randrange(1,20),100) for _ in range(m)]
        A=[F(1)]; B=[F(1)]
        for _ in range(m-1):
            A.append(A[-1]*rng.randrange(6,12))
            B.append(B[-1]/rng.randrange(6,12))
        C=[[1-p[i]*p[j] for j in range(m)] for i in range(m)]
        for i in range(m):
            for j in range(i+1,m):
                for k in range(j+1,m):
                    assert C[i][j]*C[j][k]>t*C[i][k]; triples+=1
        F0=[[F(0) for j in range(m)] for i in range(m)]
        for i in range(m):
            for j in range(i+1,m):
                e=A[i]*B[j]*C[i][j]
                F0[i][j]=F0[j][i]=e
                F0[i][i]+=e; F0[j][j]+=e
        d=[F0[i][i]/(A[i]*B[i]*t) for i in range(m)]
        assert all(0<x<=1 for x in d)
        S=[row[:] for row in F0]
        for j in range(m):
            assert S[j][j]>0
            for k in range(j+1,m):
                corr=F0[j][k]-S[j][k]
                assert S[j][k]>0
                if j:
                    D=[sum(F0[i][l] for l in range(j,m)) for i in range(j)]
                    U=sum(F0[i][j]**2/D[i] for i in range(j))
                    V=sum(F0[i][k]**2/D[i] for i in range(j))
                    T=B[k]**2*sum(A[i]*C[i][j] for i in range(j))*sum(A[i]*C[i][k]**2/C[i][j] for i in range(j))
                    assert corr*corr<=U*V<=T<F0[j][k]**2
                    negative_correction+=corr<0
                steps+=1
            pivot=S[j][j]
            for k in range(j+1,m):
                for l in range(j+1,m):
                    S[k][l]-=S[k][j]*S[l][j]/pivot
    print("PASS synthetic all-order signless Schur",220,"matrices",steps,"offdiags",triples,"triple gains",negative_correction,"negative corrections")
