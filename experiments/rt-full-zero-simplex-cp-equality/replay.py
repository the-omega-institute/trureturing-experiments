from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod
from random import Random

def geometry():
    rnd=Random(20261229); count=[0]*5
    for q in range(2,15):
        for trial in range(100):
            weights=[rnd.randrange(1,50) for _ in range(q)]
            lam=[F(x,sum(weights)) for x in weights]
            t=F(rnd.randrange(50,99),100); delta=1-t
            I=set(range(q)); vertex=rnd.randrange(q)
            blocks=[{vertex}]; others=list(I-{vertex}); rnd.shuffle(others)
            for j in others:
                if len(blocks)==1 or rnd.randrange(2)==0: blocks.append({j})
                else: blocks[rnd.randrange(1,len(blocks))].add(j)
            mass=lambda S:sum(lam[i] for i in S)
            # all label subsets are normalized barycentric weights
            for _ in range(12):
                S={vertex}|{i for i in I-{vertex} if rnd.randrange(2)==0}
                T=blocks[rnd.randrange(len(blocks))]
                mu=[lam[i]/mass(S) if i in S else F(0) for i in range(q)]
                nu=[lam[i]/mass(T) if i in T else F(0) for i in range(q)]
                assert sum(mu)==sum(nu)==1
                dot=delta*(sum(mu[i]*nu[i]/lam[i] for i in range(q))-1)
                C=1+dot
                assert C==t+delta*mass(S&T)/(mass(S)*mass(T))
                gV=1+delta/(t*mass(S)); gT=C/t
                assert (gT==gV)==(T<=S)
                all_equal=all(1+delta*mass(S&U)/(t*mass(S)*mass(U))==gV for U in blocks)
                assert all_equal==(S==I)
                count[0]+=1;count[1]+=all_equal
            # exact coverage contradiction if vertex group fails to cover all.
            partial=[blocks[0]]+[T for T in blocks[1:] if rnd.randrange(2)]
            if set.union(*partial)!=I:
                missing=next(iter(I-set.union(*partial)))
                outside=[{vertex}|{i for i in I-{vertex} if rnd.randrange(2)==0} for _ in range(1+rnd.randrange(q))]
                labels=partial+outside; amounts=[F(rnd.randrange(1,20),rnd.randrange(1,20)) for _ in labels]
                coverage=[sum(z/mass(S) for z,S in zip(amounts,labels) if j in S) for j in range(q)]
                assert coverage[vertex]>coverage[missing]
                count[2]+=1
            # exact affine inner products: vertex simplex Gram
            for i in range(q):
                for j in range(q):
                    gij=delta*(1/lam[i]-1) if i==j else -delta
                    assert gij==delta*((1/lam[i] if i==j else 0)-1)
                    count[3]+=1
                assert sum(lam[j]*(delta*(1/lam[i]-1) if i==j else -delta) for j in range(q))==0
                count[4]+=1
    print("PASS barycentric gain/exact full-subset/coverage contradiction/Gram/zero balance",count)

def profile(rank,m):
    q=rank+1; H=2*q+2*m+2; k=prod(2*H-q-j+1 for j in range(1,m+1)); D=k*k*H+1; delta=F(1,D); t=1-delta
    groups=[0]*q+list(range(1,m+1)); s=m+q
    rootpi=[F(1,10**g) for g in groups]; pi=[p*p for p in rootpi]
    M=[[1+(q-1)*delta if i==j and groups[i]==0 else F(1) if i==j else t if groups[i]==groups[j] or i>j else 1/t for j in range(s)] for i in range(s)]
    C0=[[(q-1)*delta if i==j and i<q else -delta if i!=j and i<q and j<q else F(0) for j in range(s)] for i in range(s)]
    for i in range(s):
        for j in range(s):
            assert M[i][j]*M[j][i]==(1+C0[i][j])**2
    c=[[F(1) if a==b else F(1,10**abs(a-b))/t for b in range(m+1)] for a in range(m+1)]
    residual=[1-sum(c[a][b] for b in range(m+1) if b!=a) for a in range(m+1)]
    assert all(x>0 for x in residual)
    L=[[F(0)]*s for _ in range(s)]; N=[[F(0)]*s for _ in range(s)]
    factors=[({a,b},c[a][b]) for a,b in combinations(range(m+1),2)]+[({a},residual[a]) for a in range(m+1)]
    four=0; checks=0
    for S,l in factors:
        h=[F(1) if g==min(S) else 1/t for g in groups]
        indices=[i for i,g in enumerate(groups) if g in S]; four+=len(indices)==q+1 and 0 in S
        for i in range(s):
            assert sum(C0[i][j]*rootpi[j] for j in indices)==0
        lsum=F(0); nsum=F(0); energy=F(0)
        for i in indices:
            for j in indices:
                Lij=l*k*k*rootpi[i]*rootpi[j]; Nij=Lij*h[i]/h[j]
                assert M[i][j]*Nij==M[j][i]*Lij*h[j]/h[i]
                L[i][j]+=Lij;N[i][j]+=Nij;lsum+=Lij;nsum+=Nij;energy+=M[i][j]*Nij;checks+=1
        assert lsum==energy
    caps=[sum(k*k*(M[i][j]-t) for i in range(s)) for j in range(s)]
    for i in range(s):
        for j in range(s):
            assert 0<=N[i][j]<=k*k*pi[j]
            if M[i][j]>t: assert N[i][j]==k*k*pi[j]
            assert L[i][j]==k*k*rootpi[i]*rootpi[j]*c[groups[i]][groups[j]]
    totalL=sum(map(sum,L)); totalN=sum(map(sum,N))
    assert totalL==t*totalN+sum(p*g for p,g in zip(pi,caps))
    remaining=[1-g for g in caps]; fillers=0; singles=0; routes=s*s
    assert all(remaining[i]*D==D-q*k*k for i in range(q))
    for j in range(1,m+1):
        i=j+q-1
        assert caps[i]*D==k*k*(2*q+2*j-1)+F(q+j-1,H)
        x=2-F(q+j-1,H);u=x/(k*k);p=pi[i];aux=k*k*u*u*p
        assert 1<x<2<=k and (k*k/x).denominator==1
        N0=k*k*p; N1=aux; N01=x*p
        assert N01<=x*x*p and N01<=k*p
        spend0=delta*(k*k+x);spend1=delta*(1+k*k/x)
        assert N0+N1+2*N01==t*(N0+N1+2*N01)+p*spend0+aux*spend1
        remaining[i]-=spend0;remaining.append(1-spend1);pi.append(aux)
        assert remaining[i]>=0 and remaining[-1]>=0
        totalL+=N0+N1+2*N01;totalN+=N0+N1+2*N01
        fillers+=1;routes+=4
    for i,p in enumerate(pi):
        J=remaining[i]*D
        assert J.denominator==1 and J>=0
        J=int(J); rows=[]
        if J>=k*k:
            n=J//k;rows.append(n);J-=k*n
        while J:
            n=isqrt(J);assert n<k;rows.append(n);J-=n*n
        for n in rows:
            moment=n*min(n,k)*p
            remaining[i]-=delta*n*min(n,k)
            assert remaining[i]>=0
            totalL+=moment;totalN+=moment;singles+=1;routes+=1
        assert remaining[i]==0
    assert four==m and len(pi)==2*m+q and totalL==t*totalN+sum(pi)
    return four,checks,fillers,singles,routes,len(pi)
if __name__=="__main__":
    geometry()
    totals=[0]*6; count=0
    for rank in range(1,13):
        for m in range(1,16):
            totals=[x+y for x,y in zip(totals,profile(rank,m))];count+=1
    print("PASS",count,"actual full-unit arbitrary-rank families: r+2-support factors, factor route identities, binary fillers, singleton rows, all route checks, unit caps",totals)
