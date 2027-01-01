from itertools import combinations
import sympy as s
from sympy import Matrix as M, Rational as Q
z=s.sqrt(2)
N=6
E=[(i,(i+1)%N) for i in range(N)]

def simp(x):return s.radsimp(s.expand(x)).simplify()
def sm(A):return A.applyfunc(simp)
def rat(x):return bool(simp(x).is_Rational)
def sg(x):
    x=simp(x)
    assert x.is_real
    return 0 if x==0 else 1 if x.is_positive else -1 if x.is_negative else (_ for _ in ()).throw(AssertionError(x))
def eq(A,B):return sm(A-B)==s.zeros(*A.shape)
def coeff(x):
    a,b=s.expand(simp(x)).as_coeff_Add()
    # rational and sqrt2 expansion, with exact verification
    b=simp(b/z)
    assert a.is_Rational and b.is_Rational and simp(a+b*z-x)==0
    return a,b

def rational_intersection(B):
    # y in Q^6 with B rank k; orthogonal complement equations expanded over Q(sqrt2)
    rows=[]
    for n in B.T.nullspace():
        c=[coeff(x) for x in n]
        rows.extend([[x[j] for x in c] for j in range(2)])
    return M(rows).nullspace()

def psd(A):
    for k in range(1,A.rows+1):
        for I in combinations(range(A.rows),k):
            if sg(A.extract(I,I).det())<0:return False
    return True

def criterion(V,A,allowed=E):
    assert all(rat(x) for x in A) and sg(V.det())!=0
    T=sm(V.inv()*A*V.inv().T); assert psd(T)
    assert all(sg(x)>=0 for x in T)
    assert all(T[i,j]==0 for i in range(N) for j in range(i+1,N) if (i,j) not in allowed and (j,i) not in allowed)
    R={i for i in range(N) if rational_intersection(V[:,i])}
    res=T.copy(); lines=[]; dims=[]; forced=[]; reasons=[]
    for i,j in allowed:
        L=rational_intersection(V[:,[i,j]])
        dims.append(len(L))
        if T[i,j]==0:continue
        if len(L)==2:
            assert i in R and j in R
            continue
        if len(L)==0:return False,('zero edge',i,j,dims,R)
        h=L[0]; r=sm(V.inv()*h)
        assert all(r[k]==0 for k in range(N) if k not in (i,j))
        if sg(r[i])==sg(r[j])==-1:h=-h;r=-r
        if sg(r[i])!=1 or sg(r[j])!=1:return False,('wrong edge',i,j,dims,R)
        assert i not in R and j not in R  # rational line mixed and rational endpoint -> dim2
        lam=simp(T[i,j]/(r[i]*r[j])); assert sg(lam)==1
        res=sm(res-lam*r*r.T); lines.append((h,lam)); forced.append((i,j))
    if any(res[i,j]!=0 for i in range(N) for j in range(N) if i not in R or j not in R):return False,('irrational residual',forced,dims,R)
    if not psd(res):return False,('residual not PSD',forced,dims,R)
    # verify coefficient rationality in rational generators and forced line weights
    assert all(rat(lam) for h,lam in lines)
    indices=sorted(R)
    if indices:
        G=M.hstack(*[rational_intersection(V[:,i])[0] for i in indices]); scale=sm(V.inv()*G)
        d=[scale[i,j] for j,i in enumerate(indices)]
        G=G*s.diag(*[sg(a) for a in d]); d=[abs(a) for a in d]
        U=sm(s.diag(*[1/a for a in d])*res.extract(indices,indices)*s.diag(*[1/a for a in d]))
        assert all(rat(x) and sg(x)>=0 for x in U) and psd(U)
        # comparison PSD and exact rational diagonal-dominant decomposition
        C=U.copy();
        for i in range(C.rows):
            for j in range(C.rows):
                if i!=j:C[i,j]=-C[i,j]
        assert psd(C)
        # choose h blockwise, with singular block positive kernel
        unseen=set(range(C.rows)); h=s.zeros(C.rows,1)
        while unseen:
            I={next(iter(unseen))}; prev=set()
            while prev!=I:
                prev=set(I); I|={j for j in unseen if any(C[i,j]<0 for i in I)}
            unseen-=I; I=sorted(I); C0=C.extract(I,I)
            if C0.det()!=0:h0=C0.inv()*s.ones(len(I),1)
            else:h0=C0.nullspace()[0].applyfunc(abs)
            assert all(a>0 for a in h0)
            for i,a in zip(I,h0):h[i]=a
        D=s.diag(*h); UD=D*U*D; W=s.zeros(U.rows)
        for i,j in combinations(range(U.rows),2):
            u=s.eye(U.rows)[:,i]+s.eye(U.rows)[:,j]; W+=UD[i,j]*u*u.T
        for i in range(U.rows):
            w=UD[i,i]-sum(UD[i,j] for j in range(U.rows) if j!=i); assert w>=0; W[i,i]+=w
        assert W==UD
        restored=G*U*G.T
    else:restored=s.zeros(N)
    assert eq(A,restored+sum((lam*h*h.T for h,lam in lines),s.zeros(N)))
    return True,('pass',forced,dims,R)

def uniform():
    # genuine Case13.1/.2 all arcs tied, theta=2 arctan(1/3), cos=4/5, pi<6theta<2pi.
    V=s.zeros(N); S=s.eye(N)
    for i in range(N):
        V[i,i]=24;V[(i-1)%N,i]=15;V[(i+1)%N,i]=15
        for j in range(i+1,N):
            d=min(j-i,N-(j-i));S[i,j]=S[j,i]={1:-Q(4,5),2:Q(7,25),3:Q(44,125)}[d]
    return V,S

def validate_geometry(V,S,edges=E):
    assert sg(V.det())!=0
    for i in range(N):
        assert all(sg(V[j,i])==(1 if j in [(i-1)%N,i,(i+1)%N] else 0) for j in range(N))
        assert simp((V[:,i].T*S*V[:,i])[0])==0
    for i,j in combinations(range(N),2):
        v=simp((V[:,i].T*S*V[:,j])[0]);assert sg(v)==(0 if (i,j) in edges or (j,i) in edges else 1)

def main():
    V,S=uniform();validate_geometry(V,S)
    cases=[]
    # all-active, rank5 boundary in T from cycle signless Gram; rank6 and all subset masks
    for mask in range(64):
        T=s.zeros(N)
        for k,(i,j) in enumerate(E):
            if mask>>k&1:
                u=s.eye(N)[:,i]+(k+1)*s.eye(N)[:,j];T+=u*u.T
        if mask%2:T[2,2]+=2
        A=V*T*V.T; ok,detail=criterion(V,A);assert ok,detail
    print('PASS 64 genuine nonreal multiplier all-alias activity masks')
    # force dimension1 rational mixed line through an irrational positive diagonal rescaling
    u=V[:,0]+z*V[:,1]; d=[u[i] if u[i]!=0 else 1 for i in range(N)]; D=s.diag(*d)
    V2=sm(D.inv()*V);S2=sm(D*S*D);validate_geometry(V2,S2)
    h=sm(D.inv()*u);assert all(rat(x) for x in h)
    A=h*h.T;ok,detail=criterion(V2,A);assert ok and detail[1]==[(0,1)],detail
    print('PASS genuine nonreal multiplier forced rational mixed line',detail)
    # original literal real-chart negative witness from #2023
    v=[[-4+17*z,-2+3*z,0,0,0,1+z],[3-z,2+z,1+z,0,0,0],[0,388-15*z,388-15*z,3-z,0,0],[0,0,23754+18700*z,-41+666*z,388-15*z,0],[0,0,0,-118+226*z,844+520*z,23754+18700*z],[-118+226*z,0,0,0,-2+3*z,-59+113*z]]
    V3=M(v).T
    W=M([[1,0],[-3+z,-1-z],[3-z,2+z],[0,-162-49*z],[-94-87*z,-59+113*z],[4+2*z,2-3*z]])
    S3=sm(W*s.diag(1,z)*W.T)
    for i,j in combinations(range(N),2):
        if j-i==3:S3[i,j]=S3[j,i]=0
        if j-i>=4:S3[i,j]=-S3[i,j];S3[j,i]=-S3[j,i]
    validate_geometry(V3,S3)
    A3=M([[58723439868925152971119740161952200,8623272182898205784237964153843850,6858702165300054584260149093395650,14853038427641765991403101097165,623757372261679962140383310746390,28015730702182153953095581547692065],[8623272182898205784237964153843850,84965887371429449449610104574521932,81441933472366320208485730593328138,321186309457115495503895515041163,12742672599286616905724618764252,58958736096263341695972763818355],[6858702165300054584260149093395650,81441933472366320208485730593328138,81280606135262430736311304061464080,364174925651759906593315353904746,39717731430337377124275131278946,338459027907516435817017644876142],[14853038427641765991403101097165,321186309457115495503895515041163,364174925651759906593315353904746,2436680846526401148475626910854,2358239927406459091484099181767,63357455503926877383939109257136],[623757372261679962140383310746390,12742672599286616905724618764252,39717731430337377124275131278946,2358239927406459091484099181767,21324665276546699626242455059260,762729084403704620881338302735617],[28015730702182153953095581547692065,58958736096263341695972763818355,338459027907516435817017644876142,63357455503926877383939109257136,762729084403704620881338302735617,28263295867563399892764313188015178]])
    ok,detail=criterion(V3,A3);assert not ok,detail
    print('PASS genuine real multiplier noncommon-squareclass negative #2023',detail)
if __name__=='__main__':main()
