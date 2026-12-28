# Independent exact Fraction controls for saturated priced-face moments and pair-only fill.
from fractions import Fraction as Q
from itertools import product
from math import gcd
C=dict(profiles=0,price_pairs=0,classification=0,comparison=0,cycles=0,box=0,endpoint_signs=0,duality=0)
def check(t,groups,ds,branches,k,roots,w):
    # roots = sqrt(price/n), groups explicit price clusters.
    N=len(roots);G=len(groups);at={i:g for g,gg in enumerate(groups) for i in gg}
    W=[r*r for r in roots];pi=[W[i]*branches[i] for i in range(N)]
    M=[[max(t,min(1/t,roots[i]/roots[j])) for j in range(N)] for i in range(N)]
    d=[Q(min(n,k),k) for n in branches];assert all(d[i]==ds[at[i]] for i in range(N))
    H=[[d[i] if i==j else min(Q(1),min(roots[i],roots[j])/max(roots[i],roots[j])/t) for j in range(N)] for i in range(N)]
    SL=SN=SC=Q(0)
    for i,j in product(range(N),repeat=2):
        assert M[i][j]*M[j][i]==1
        assert H[i][j]==ds[at[i]] if i==j else ((H[i][j]==1)==(at[i]==at[j]))
        if at[i]==at[j] and i!=j:assert H[i]==H[j]
        L=H[i][j]*k*branches[i]*branches[j]*roots[i]*roots[j]
        Nm=L/M[i][j];cost=branches[i]*(min(branches[i],k) if i==j else k)
        assert Nm<=pi[j]*cost
        if M[i][j]>t:assert Nm==pi[j]*cost
        SL+=L;SN+=Nm;SC+=pi[j]*cost*(M[i][j]-t)
        C['price_pairs']+=1
    assert SL==t*SN+SC and SN>0;C['duality']+=1
    Gm=[[H[a[0]][b[0]] for b in groups] for a in groups]
    for g in range(G):
        assert all(H[i][j]==Gm[at[i]][at[j]] for i in groups[g] for j in range(N));C['classification']+=1
    if G==1:assert Gm[0][0]>0;C['profiles']+=1;return
    s=lambda a,b:Gm[a][b]*w[b]/w[a]
    for a in range(G):assert sum(s(a,b) for b in range(G) if a!=b)<=ds[a];C['comparison']+=1
    if G>=3:
        D=[ds[a]-sum(s(a,b) for b in range(G) if b not in [a,(a-1)%G,(a+1)%G]) for a in range(G)]
        u0=[s(a,(a+1)%G) for a in range(G)]
        for a in range(G):
            prev=(a-1)%G;ss=Gm[a][prev]**2
            assert u0[a]+ss/u0[prev]<=D[a]
            assert u0[a]<=D[a]-ss/u0[prev] and D[a]-ss/D[prev]<=D[a]
            assert D[a]-ss/D[prev]>=u0[a];C['box']+=1
        A,B,Cc,E=Q(1),Q(0),Q(0),Q(1)
        for j in range(1,G+1):
            a=j%G;ss=Gm[a][(a-1)%G]**2
            A,B,Cc,E=D[a]*A-ss*Cc,D[a]*B-ss*E,A,B
        assert A*E-B*Cc>0
        for x,sign in [(u0[0],-1),(D[0],1)]:
            assert Cc*x+E>0
            assert sign*(Cc*x*x+(E-A)*x-B)>=0;C['endpoint_signs']+=1
        C['cycles']+=1
    C['profiles']+=1
for i in range(120):
    t=Q(2+i%4,7);g=2+i%7;k=6;groups=[];roots=[];branches=[];ds=[];w=[]
    for a in range(g):
        size=1+(i+a)%3;group=list(range(len(roots),len(roots)+size));groups.append(group)
        # wide class gaps, arbitrary integer roots, nonuniform positive witness
        r=Q((1000+2*i)**(g-1-a));n=6 if size>1 else 1+(i+a)%6
        roots += [r]*size;branches += [n]*size;ds.append(Q(min(n,k),k));w.append(Q(1+(i+2*a)%4))
    check(t,groups,ds,branches,k,roots,w)
# Single cluster distinct prices within clip threshold, all d=1.
for i in range(1,21):
    t=Q(1,2);q=Q(20+i,20);check(t,[[0,1,2]],[Q(1)],[2,4,8],2,[q,Q(1),Q(1)], [Q(1)])
# Two-class rank-one boundary c^2=d1*d2 with singleton heterogeneous d.
check(Q(1,2),[[0],[1]],[Q(1,4),Q(1)],[1,4],4,[Q(4),Q(1)],[Q(2),Q(1)])
check(Q(1,2),[[0],[1],[2]],[Q(5,8),Q(1),Q(5,8)],[5,8,5],8,[Q(16),Q(4),Q(1)],[Q(1)]*3)
print(C)
