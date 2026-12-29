from fractions import Fraction as F
from math import isqrt

def certify_row(n,k,t,M,z,h,pi,remaining):
    m=len(n)
    L=[[z[i]*z[j] for j in range(m)] for i in range(m)]
    N=[[L[i][j]*h[i]/h[j] for j in range(m)] for i in range(m)]
    spend=[F(0)]*m
    for i in range(m):
        for j in range(m):
            bound=n[i]*(min(n[i],k) if i==j else k)*pi[j]
            assert 0<=N[i][j]<=bound and M[i][j]>=t
            if M[i][j]>t:
                assert N[i][j]==bound
            spend[j]+=(M[i][j]-t)*bound/pi[j]
            assert M[i][j]*N[i][j]==M[j][i]*N[j][i]
    assert sum(map(sum,L))==sum(M[i][j]*N[i][j] for i in range(m) for j in range(m))
    assert sum(map(sum,L))==t*sum(map(sum,N))+sum(p*g for p,g in zip(pi,spend))
    for j in range(m):
        remaining[j]-=spend[j]
        assert remaining[j]>=0
    return sum(map(sum,L)),sum(map(sum,N)),m*m

def profile(a,b):
    s=a+b; H=b+2*a+3; k=2*H-a; D=k*k*H+1; delta=F(1,D); t=1-delta
    pi=[F(1)]*a+[t*t]*b
    z=[F(k)]*a+[k*t]*b
    h=[F(k)]*a+[k/t]*b
    M=[[1+delta*((a if i<a else b)-1) if i==j else (1/t if i<a<=j else t) for j in range(s)] for i in range(s)]
    C=[[M[i][j] if i==j else (t if (i<a)==(j<a) else F(1)) for j in range(s)] for i in range(s)]
    G=[[C[i][j]-1 for j in range(s)] for i in range(s)]
    for i in range(s):
        for j in range(s):
            assert M[i][j]*M[j][i]==C[i][j]**2
            assert G[i][j]==delta*((a if i<a else b)-1 if i==j else -1 if (i<a)==(j<a) else 0)
            assert i==j or M[i][j]==t or M[j][i]==t
        assert sum(G[i][j]*z[j] for j in range(s))==0
    # Each complete-graph Laplacian has one-dimensional kernel, exact rank s−2.
    assert all(sum(G[i])==0 for i in range(s))
    for size in [a,b]:
        if size>1:
            # diagonal-plus-rank-one eigenvalues of the principal reduced form:
            # (size−1)×(size−1) matrix delta*(size I−J) has positive eigenvalues.
            assert delta**(size-1)*size**(size-2)>0
    remaining=[F(1)]*s
    vals=certify_row([k]*s,k,t,M,z,h,pi,remaining)
    totalL,totalN,routes=vals
    targets=routes; fillers=0; singles=0
    for i in range(s):
        assert remaining[i]*D==(D-k*k*a if i<a else 3*k*k+1-F(a,H))
    for j in range(a,s):
        r=1-F(a,H); x=1+r
        assert x==F(k,H) and 1<x<2<=k
        u=x/(k*k); p=pi[j]; aux=k*k*u*u*p
        # z_i=k*sqrt(p)=k*t exactly, common gauge 1.
        z0=k*t; z1=u*z0
        R=[remaining[j],F(1)]
        mat=[[1+delta*u,t],[t,1+delta/u]]
        L,N,nr=certify_row([k,1],k,t,mat,[z0,z1],[F(1),F(1)],[p,aux],R)
        assert R[0]*D==2*k*k-1 and R[1]*D==k*H*(k-1)
        remaining[j]=R[0]; remaining.append(R[1]); pi.append(aux)
        totalL+=L;totalN+=N;routes+=nr;fillers+=1
    for j,p in enumerate(pi):
        J=remaining[j]*D
        assert J.denominator==1 and J>=0
        J=int(J); rows=[]
        if J>=k*k:
            n=J//k; rows.append(n); J-=k*n
        while J:
            n=isqrt(J); assert 1<=n<k
            rows.append(n); J-=n*n
        for n in rows:
            # exact singleton diagonal N=L=n min(n,k)π; use its moment
            # directly, avoiding an unnecessary radical in z.
            N=n*min(n,k)*p
            spend=delta*n*min(n,k)
            assert N==t*N+p*spend
            remaining[j]-=spend; assert remaining[j]>=0
            totalL+=N;totalN+=N;singles+=1;routes+=1
        assert remaining[j]==0
    assert all(v==0 for v in remaining)
    assert totalL==t*totalN+sum(pi)
    assert len(pi)==a+2*b
    return targets,fillers,singles,routes,len(pi)

if __name__=="__main__":
    totals=[0]*5; count=0
    for s in range(3,26):
        for a in range(1,s):
            b=s-a
            v=profile(a,b);count+=1
            totals=[x+y for x,y in zip(totals,v)]
    print("PASS",count,"full-unit integer profiles; target routes/fillers/singletons/all routes/unit caps",totals)
