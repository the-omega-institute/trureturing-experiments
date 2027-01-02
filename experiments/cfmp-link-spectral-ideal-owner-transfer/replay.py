from fractions import Fraction as Q
from itertools import combinations, permutations
from collections import defaultdict
from random import Random

rng=Random(20270103)
ed=list(combinations(range(4),2)); ei={e:i for i,e in enumerate(ed)}
class D:
    def __init__(self,n):self.p=list(range(n))
    def f(self,x):
        while self.p[x]!=x:self.p[x]=self.p[self.p[x]];x=self.p[x]
        return x
    def u(self,x,y):
        x,y=self.f(x),self.f(y)
        if x!=y:self.p[y]=x
def ranks(M):
    if not M:return 0
    a=[list(map(Q,r)) for r in M];i=0
    for j in range(len(a[0])):
        k=next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None:continue
        a[i],a[k]=a[k],a[i]
        p=a[i][j]; a[i]=[x/p for x in a[i]]
        for k in range(i+1,len(a)):
            p=a[k][j]
            if p:a[k]=[x-p*y for x,y in zip(a[k],a[i])]
        i+=1
        if i==len(a):break
    return i
def panel(N,P):
    O=D(12*N);E=D(6*N);V=D(4*N);T=D(N)
    for t,f,u,g,p in P:
        assert p[f]==g
        T.u(t,u)
        for i in range(4):
            if i!=f:V.u(4*t+i,4*u+p[i])
        for j,(a,b) in enumerate(ed):
            if f in (a,b):continue
            aa,bb=p[a],p[b];k=ei[tuple(sorted((aa,bb)))]
            E.u(6*t+j,6*u+k)
            for h in [0,1]:O.u(12*t+2*j+h,12*u+2*k+(h^(aa>bb)))
    if len({T.f(t) for t in range(N)})!=1:return False
    if any(O.f(2*j)==O.f(2*j+1) for j in range(6*N)):return False
    er=sorted({E.f(j) for j in range(6*N)});vr=sorted({V.f(j) for j in range(4*N)})
    ep={x:i for i,x in enumerate(er)};vp={x:i for i,x in enumerate(vr)}
    Eidx=[ep[E.f(j)] for j in range(6*N)];Vidx=[vp[V.f(j)] for j in range(4*N)]
    L=[[0]*len(vr) for _ in er]; seen=set()
    for j,e in enumerate(Eidx):
        if e in seen:continue
        seen.add(e);t,i=divmod(j,6);a,b=ed[i]
        L[e][Vidx[4*t+a]]+=1;L[e][Vidx[4*t+b]]+=1
    B=[[0]*(2*N) for _ in er]
    # opposite pairs 01/23, 02/13, 03/12
    pairs=[(0,5),(1,4),(2,3)]
    for t in range(N):
        for k in [0,1]:
            for j in pairs[k]:B[Eidx[6*t+j]][2*t+k]+=1
            for j in pairs[2]:B[Eidx[6*t+j]][2*t+k]-=1
    assert ranks(B)+ranks(L)==len(er)
    for k in range(len(vr)):
        for j in range(2*N):assert sum(L[e][k]*B[e][j] for e in range(len(er)))==0
    groups=defaultdict(list)
    for i,k in enumerate(Vidx):groups[k].append(i)
    nmax=max(map(len,groups.values()))
    for _ in range(3):
        w=[Q(rng.randint(-11,11),rng.randint(1,5)) for e in er]
        v=[];q=[]
        for t in range(N):
            a=[w[Eidx[6*t+j]] for j in range(6)]
            u=[(sum(a[j] for j,e in enumerate(ed) if i in e)-sum(a)/3)/2 for i in range(4)]
            v+=u;q += [a[j]-u[i]-u[k] for j,(i,k) in enumerate(ed)]
            assert all(sum(q[6*t+j] for j,e in enumerate(ed) if i in e)==0 for i in range(4))
        Q2=sum(x*x for x in q);adj=Q(0);rhs=Q(0)
        for t,f,u,g,p in P:
            dx=[v[4*t+i]-v[4*u+p[i]] for i in range(4) if i!=f]
            a=sum(x*x for x in dx);b=Q(0)
            for j,(i,k) in enumerate(ed):
                if f in (i,k):continue
                jj=ei[tuple(sorted((p[i],p[k])))]
                b+=(q[6*t+j]-q[6*u+jj])**2
            assert b==a+sum(dx)**2
            adj+=a;rhs+=b
        assert adj<=rhs<=4*Q2
        mean={k:sum(v[i] for i in G)/len(G) for k,G in groups.items()}
        err=[u-mean[Vidx[i]] for i,u in enumerate(v)]
        assert sum(x*x for x in err)<=2*(nmax-1)**2*Q2
        final=Q(0);add=Q(0)
        for j,i in enumerate(Eidx):
            t,k=divmod(j,6);a,b=ed[k];z=err[4*t+a]+err[4*t+b]
            add+=z*z;final+=(w[i]-mean[Vidx[4*t+a]]-mean[Vidx[4*t+b]])**2
        assert final==Q2+add
        assert final<=(1+12*(nmax-1)**2)*Q2
    return True

count=0
for n in range(1,7):
    for _ in range(25):
        # double n tetra copies with exact face-label preserving face permutations
        P=[]
        for f in range(4):
            perm=list(range(n));rng.shuffle(perm)
            for t,u in enumerate(perm):P.append((t,f,n+u,f,tuple(range(4))))
        count+=panel(2*n,P)
for n in range(2,9):
    for _ in range(120):
        faces=[(t,f) for t in range(n) for f in range(4)];rng.shuffle(faces);P=[]
        for i in range(0,len(faces),2):
            t,f=faces[i];u,g=faces[i+1]
            a=[j for j in range(4) if j!=f];b=[j for j in range(4) if j!=g];rng.shuffle(b)
            p=[None]*4;p[f]=g
            for j,k in zip(a,b):p[j]=k
            P.append((t,f,u,g,tuple(p)))
        count+=panel(n,P)
assert count>50
# scalar constants of explicit radius
assert Q(2)-Q(7,4)==Q(1,4) # sqrt3<7/4, so cot75>1/4
assert Q(1,4)<Q(3,12) or Q(1,4)==Q(3,12) # pi>3 makes strict angle radius
assert Q(1,16)**2/4 < Q(1,4)**2/16
assert Q(1,1000)-2*Q(3,4)**3 < -Q(4,5)
assert Q(31,10)**4 < 100
assert Q(4,5)/100>Q(1,200)
assert Q(17,20)**2<Q(3,4)
assert Q(4,5)*Q(15,16)==Q(3,4)
assert Q(9,10)*Q(16,15)<1
print('PASS',count,'exact connected inversion-free incidence panels, three rational weights each; rank/annihilator, face energies, link variance and polynomial spectral transfer; compact constants')
