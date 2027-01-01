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

from itertools import combinations
import sympy as s
from sympy import Matrix as M, Rational as Q
# Angles represented exactly by (cos,sin), no floating point
def mul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def add(*xs):
    out=(Q(1),Q(0))
    for x in xs:out=mul(out,x)
    return out
def muln(x,n):return add(*([x]*n))
def neg(x):return (x[0],-x[1])
def co(*xs):return add(*xs)[0]
def si(*xs):return add(*xs)[1]
def ang(t):return ((1-t*t)/(1+t*t),2*t/(1+t*t))
def comp(x):return mul((-1,0),neg(x))
def ray(i,j,k,p,q):
    z=s.zeros(6,1);z[i]=si(q);z[j]=si(p,q);z[k]=si(p);return z
def case7(a,b,c,d,e):
    C=co;S=si
    A=M([[1,-C(a),C(a,b),C(d),-1,C(a)],[-C(a),1,-C(b),C(b,c),C(a),-1],[C(a,b),-C(b),1,-C(c),C(c,d),C(b)],[C(d),C(b,c),-C(c),1,-C(d),C(d,e)],[-1,C(a),C(c,d),-C(d),1,-C(e)],[C(a),-1,C(b),C(d,e),-C(e),1]])
    V=M.hstack(M([1,0,0,0,1,0]),M([0,1,0,0,0,1]),ray(0,1,2,a,b),ray(1,2,3,b,c),ray(2,3,4,c,d),ray(3,4,5,d,e))
    E=[(1,2)]
    if a==e:E.extend([(0,1),(0,5)])
    return A,V,E
def case8(a,b,c,d,e,f):
    C=co;S=si
    A=M([[1,-1,-C(b),C(a,b),C(b,c),C(e)],[-1,1,C(b),C(d,e),C(e,f),-C(e)],[-C(b),C(b),1,-C(a),-C(c),C(a,d)],[C(a,b),C(d,e),-C(a),1,C(a,neg(c)),-C(d)],[C(b,c),C(e,f),-C(c),C(a,neg(c)),1,-C(f)],[C(e),-C(e),C(a,d),-C(d),-C(f),1]])
    V=M.hstack(M([1,1,0,0,0,0]),ray(0,2,3,b,a),ray(0,2,4,b,c),ray(1,5,3,e,d),ray(2,3,5,a,d),ray(1,5,4,e,f))
    E=[(1,2)]
    if C(a,neg(c))==C(d,neg(f)):E.append((3,5))
    if C(b,c)+C(e,f)==0:E.extend([(0,2),(0,5)])
    return A,V,E
def validate(A,V,E, supports):
    assert sg(V.det())!=0
    for i in range(6):
        assert {j for j in range(6) if sg(V[j,i])>0}==set(supports[i])
        assert all(sg(x)>=0 for x in A*V[:,i])
        assert simp((V[:,i].T*A*V[:,i])[0])==0
    for i,j in combinations(range(6),2):
        assert sg((V[:,i].T*A*V[:,j])[0])==(0 if (i,j) in E else 1)
    # explicit triangle check and graph forest by union-find
    p=list(range(6))
    def root(i):
        while p[i]!=i:i=p[i]
        return i
    for i,j in E:
        assert root(i)!=root(j);p[root(i)]=root(j)
def test(C,V,E):
    n=0
    for mask in range(1<<len(E)):
        T=s.zeros(6)
        for u,(i,j) in enumerate(E):
            if mask>>u&1:
                z=s.eye(6)[:,i]+(u+1)*s.eye(6)[:,j];T+=z*z.T
        if mask%2:T[0,0]+=3
        A=V*T*V.T;yes,reason=criterion(V,A,E);assert yes,reason;n+=1
    # genuine irrational physical scales, chosen positive mixed line for each first edge
    i,j=E[0];v=V[:,i]+s.sqrt(2)*V[:,j]
    D=s.diag(*[a if a!=0 else 1 for a in v]);V2=sm(D.inv()*V);C2=sm(D*C*D)
    h=sm(D.inv()*v);assert all(rat(x) for x in h)
    yes,reason=criterion(V2,h*h.T,E);assert yes,reason
    assert reason[1]==[(i,j)],reason
    for i,j in combinations(range(6),2):assert sg((V2[:,i].T*C2*V2[:,j])[0])==(0 if (i,j) in E else 1)
    return n
def main():
    S7=[(0,4),(1,5),(0,1,2),(1,2,3),(2,3,4),(3,4,5)]
    S8=[(0,1),(0,2,3),(0,2,4),(1,3,5),(2,3,5),(1,4,5)]
    x=ang(Q(1,10));y=ang(Q(1,5));z=ang(Q(1,3))
    # each angle <pi/4, strict four-angle sums; e>a then e=a.
    P=[(7,case7(x,x,x,x,y)),(7,case7(x,x,x,x,x)),
       (8,case8(muln(x,2),x,muln(x,3),x,x,muln(x,4))),
       (8,case8(x,x,muln(x,3),muln(x,2),x,muln(x,4))),
       (8,case8(z,z,z,z,z,comp(muln(z,3)))),
       (8,case8(y,y,muln(y,2),y,comp(muln(y,5)),muln(y,2)))]
    total=0
    for n,(C,V,E) in P:
        validate(C,V,E,S7 if n==7 else S8)
        k=test(C,V,E);total+=k
        print('PASS genuine Case',n,'edges',E,'activity masks',k,'forced-line rescaling PASS',flush=True)
    print('PASS total',total)
def case9or10(case,a,b,c,d,e,f):
    C=co;S=si
    x=C(e,neg(f)) if case!='9.2' else -C(b,c)
    y=C(a,d) if case!='10' else C(c,f)
    A=M([[1,-1,-C(b),C(a,b),C(b,c),C(e)],[-1,1,C(b),C(d,e),x,-C(e)],[-C(b),C(b),1,-C(a),-C(c),y],[C(a,b),C(d,e),-C(a),1,C(d,f),-C(d)],[C(b,c),x,-C(c),C(d,f),1,-C(f)],[C(e),-C(e),y,-C(d),-C(f),1]])
    V=M.hstack(M([1,1,0,0,0,0]),ray(0,2,3,b,a),ray(0,2,4,b,c),ray(1,5,3,e,d),ray(2,3,5,a,d) if case!='10' else ray(3,5,4,d,f),ray(3,5,4,d,f) if case!='10' else ray(2,4,5,c,f))
    E={'9.1':[(3,5)],'9.2':[(0,2)],'10':[(3,4)]}[case]
    return A,V,E
def case11(a,b,c,d,e,f):
    C=co;S=si
    u=(-C(c,neg(f))*S(d)+C(a,b,f)*S(e))/S(d,e)
    A=M([[1,-C(b),-C(a),C(b,c),C(b,f),C(a,d)],[-C(b),1,C(a,b),-C(c),-C(f),C(c,e)],[-C(a),C(a,b),1,C(d,e),-C(a,b,f),-C(d)],[C(b,c),-C(c),C(d,e),1,C(c,neg(f)),-C(e)],[C(b,f),-C(f),-C(a,b,f),C(c,neg(f)),1,u],[C(a,d),C(c,e),-C(d),-C(e),u,1]])
    V=M.hstack(ray(1,0,2,b,a),ray(0,1,3,b,c),ray(0,1,4,b,f),ray(0,2,5,a,d),ray(1,3,5,c,e),ray(2,5,3,d,e))
    L=u*S(b)+S(f)*C(a,d)+S(b,f)*C(c,e);assert L>0
    E=[(0,2),(1,2)]
    return A,V,E
def case12(a,b,c,d,e,f,g):
    C=co;S=si
    u=(S(e,g)*C(f)-C(c,neg(d))*S(e))/S(g)
    A=M([[1,-C(b),-C(a),C(b,c),C(b,d),C(a,e)],[-C(b),1,C(a,b),-C(c),-C(d),C(c,f)],[-C(a),C(a,b),1,u,C(e,g),-C(e)],[C(b,c),-C(c),u,1,C(c,neg(d)),-C(f)],[C(b,d),-C(d),C(e,g),C(c,neg(d)),1,-C(g)],[C(a,e),C(c,f),-C(e),-C(f),-C(g),1]])
    V=M.hstack(ray(1,0,2,b,a),ray(0,1,3,b,c),ray(0,1,4,b,d),ray(0,2,5,a,e),ray(1,3,5,c,f),ray(2,5,4,e,g))
    return A,V,[(1,2)]
def extra():
    S9=[(0,1),(0,2,3),(0,2,4),(1,3,5),(2,3,5),(3,4,5)]
    S10=[(0,1),(0,2,3),(0,2,4),(1,3,5),(3,4,5),(2,4,5)]
    S11=[(0,1,2),(0,1,3),(0,1,4),(0,2,5),(1,3,5),(2,3,5)]
    S12=[(0,1,2),(0,1,3),(0,1,4),(0,2,5),(1,3,5),(2,4,5)]
    x=ang(Q(1,10));q=muln
    P=[('9.1',case9or10('9.1',x,x,q(x,4),x,x,x),S9),
       ('9.2',case9or10('9.2',x,q(x,6),q(x,8),x,x,q(x,5)),S9),
       ('10',case9or10('10',q(x,4),x,x,x,x,x),S10),
       ('11',case11(x,x,x,x,x,(0,1)),S11),
       ('12',case12(x,x,x,q(x,2),x,x,x),S12)]
    total=0
    for n,(C,V,E),supp in P:
        validate(C,V,E,supp)
        k=test(C,V,E);total+=k
        print('PASS genuine Case',n,'edges',E,'activity masks',k,'forced-line rescaling PASS',flush=True)
    print('PASS additional total',total)
if __name__=='__main__':main();extra()
