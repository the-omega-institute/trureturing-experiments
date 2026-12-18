"""Full energy-window certificate. Python 3 and python-flint 0.9."""
from itertools import combinations
from math import factorial
from flint import arb, acb, arb_mat as Mat, arb_series as Series, ctx
import sys
ctx.prec = 192
N = 32
ctx.cap = N
R, V = 16, 2
one = arb(1)
seed = list(map(arb, ('0.70521697823828022 1.4948635109831188 2.3832938319074661 '
    '3.4400869995723329 4.797984030266659 5.878646020848743 7.5194033796066018 '
    '9.472868317928917 .21720169351605237 .12217280534040942 .14190713681668415 '
    '.18835720605472717 .12320396852034655 .097413573807917889 .08329462264651287 '
    '.026448993297349663').split()))
def cosine(s):
    return (-s*s+2*s+3-3/(s+1))/2
def levels(s):
    x = cosine(s)
    A = 25+16*x
    B = (1-s)**2+8*x/s
    if isinstance(s,acb):
        assert A.real>0 and B.real>0 and s.real>0
    r = (-1+A.sqrt())/2
    d = B.sqrt()
    return [-1-r,(1-s-d)/2,s*0-1,(1-s+d)/2,r,s]
def getg(s, order):
    z = levels(s)
    return [z[j]-z[i] for i,j in order]
def equations(g,y, want_matrix=True):
    t,w = y[:8],y[8:]
    values=[];rows=[];dual=[[] for _ in range(14)]
    for gap in g:
        sc=[(gap*b).sin_cos() for b in t]
        c=[p[1] for p in sc]
        values.append(sum(u*v for u,v in zip(w,c)))
        if want_matrix:
            d=[-gap*p[0] for p in sc]
            rows.append([a*b for a,b in zip(d,w)]+c)
            for i in range(7):
                dual[i].append(c[i]);dual[7+i].append(d[i])
    z=g[0]*0
    return values+[sum(w)-1], rows+[[z]*8+[z+1]*8], dual+[[1+z]+[z]*14]
def norm(A):
    return max(sum(abs(v) for v in row).upper() for row in A.tolist())
def identity(n):
    return Mat([[int(i==j) for j in range(n)] for i in range(n)])
def coefficients(rows,n):
    return [Mat([[v[k] for v in row] for row in rows]) for k in range(n)]
def extent(f,r):
    return sum((abs(v)*r**i for i,v in enumerate(f)),arb(0)).upper()
def diskpoly(f,r):
    d=sum(abs(f[i])*r**i for i in range(1,len(f))).upper()
    return acb(f[0]+arb(0,d),arb(0,d))
def bounds(f):
    return f[0]+arb(0,sum(abs(v) for v in list(f)[1:]))
def tail(M,v=V):
    return M*(arb(v)/R)**N/(1-arb(v)/R)
def inv_bound(A,outer):
    # Matrix polynomial B approximating the inverse. Coefficient-wise residual
    # inside V together with a Cauchy bound for the tail of I - B A.
    Y=A[0].inv()
    Bs=[Y];n=Y.nrows()
    for k in range(1,7):
        Bs.append(-sum((Bs[i]*A[k-i] for i in range(k)),Mat(n,n))*Y)
    nb=lambda r:sum(norm(B)*r**i for i,B in enumerate(Bs))
    residual=arb(0)
    for k in range(N):
        p=sum((Bs[i]*A[k-i] for i in range(min(k+1,len(Bs)))),Mat(n,n))
        if k==0:p-=identity(n)
        residual+=norm(p)*V**k
    residual+=tail(1+nb(R)*outer)
    assert residual<arb('.5'),('inverse',float(residual))
    return (nb(V)/(1-residual)).upper()
def chart(j,bins,point=None):
    global seed
    h=arb('.019')/(2*bins); s0=arb('3.084')+(2*j+1)*h
    base=levels(s0)
    pairs=sorted(combinations(range(6),2),key=lambda p:float(base[p[1]]-base[p[0]]))
    g0=getg(s0,pairs)
    y=seed[:]
    for _ in range(9):
        F,J,_=equations(g0,y)
        step=Mat(J).solve(Mat([[v] for v in F])).entries()
        y=[(a-b).mid() for a,b in zip(y,step)]
    seed=y[:]
    global N
    ctx.cap=N
    G=getg(Series([s0,h]),pairs)
    co=[[z] for z in y]
    F,J,_=equations(g0,y)
    Y=Mat(J).inv()
    for k in range(1,N):
        ctx.cap=k+1
        F=equations(G,[Series(row) for row in co],False)[0]
        z=Y*Mat([[v[k]] for v in F])
        for a,b in zip(co,z.entries()):a.append((-b).mid())
    ctx.cap=N
    p=[Series(row) for row in co]
    F,J,D=equations(G,p)
    Jc=coefficients(J,N);Dc=coefficients(D,N)
    # All outer bounds apply to the explicit polynomials, with exact radicals
    # defining the gaps throughout the complex disk.
    gc=getg(acb(s0+arb(0,R*h),arb(0,R*h)),pairs)
    pc=[diskpoly(v,R) for v in p]
    gmax=max(abs(v).upper() for v in gc)
    trig=max((v*t).imag.abs_upper().exp().upper() for v in gc for t in pc[:8])
    weight=max(abs(v).upper() for v in pc[8:])
    invJ=inv_bound(Jc,max(arb(8),8*trig*(1+weight*gmax)))
    fmax=max(extent(v,V) for v in F)+tail(1+8*weight*trig)
    E=arb('1e-18')
    assert invJ*fmax<E/2,('primal residual',float(invJ*fmax))
    # With J frozen at p(u), bound the Hessian on the E-neighborhood.
    lips=8*(gmax*gmax*(weight+E)+2*gmax)*trig*(gmax*E).exp()
    assert invJ*lips*E<one/2
    rate=2*(bounds(p[7].derivative())+arb(0,E/(V-1)))/h
    assert rate>0,rate
    nodes=[bounds(v)+arb(0,E) for v in p[:8]]
    assert nodes[0]>0 and all(a<b for a,b in zip(nodes,nodes[1:]))
    assert all(bounds(v)>E for v in p[8:])
    invD=inv_bound(Dc,max(one,15*trig*max(one,gmax)))
    rhs=Mat([[0]]*14+[[1]])
    Y=Dc[0].inv()
    cc=[]
    for k in range(N):
        v=rhs if k==0 else Mat(15,1)
        for i in range(1,k+1):v-=Dc[i]*cc[k-i]
        cc.append(Mat([[a.mid()] for a in (Y*v).entries()]))
    c=[Series([a[i,0] for a in cc]) for i in range(15)]
    maxc=max(extent(v,R) for v in c)
    f=max(extent(sum(a*b for a,b in zip(row,c))-int(i==14),V) for i,row in enumerate(D))
    dnorm=15*max(one,gmax)*gmax*E*trig*(gmax*E).exp()
    assert invD*dnorm<one/2
    dualerr=2*invD*(f+tail(1+15*max(one,gmax)*trig*maxc)
                       +dnorm*max(extent(v,V) for v in c))
    assert dualerr<arb('1e-6'),('dual error',float(dualerr))
    # Choose the orientation by the value at the origin.
    if sum(v[0] for v in c)<0:c=[-v for v in c]
    certify_positive(G,gc,c,dualerr,nodes)
    # Full sine-column rank forces equal weights in each opposite pair for
    # any optimal measure, including protocols initially allowed to be asymmetric.
    cell=s0+arb(0,h)
    exactg=getg(Series([cell,one],prec=3),pairs)
    gr=[v[0] for v in exactg]
    assert all(gr[i]<gr[i+1] for i in range(14))
    S=Mat([[(g*t).sin() for t in nodes] for g in gr])
    S0=Mat([[v.mid() for v in row] for row in S.tolist()])
    left=(S0.transpose()*S0).inv()*S0.transpose()
    assert norm(identity(8)-left*S)<1
    T=2*nodes[7]
    second=2*(bounds(p[7].derivative().derivative())+arb(0,2*E/(V-1)**2))/h**2
    assert second>0
    x=cosine(Series([cell,one],prec=3))
    log_phase_slope=2*x[2]/x[1]+x[0]*x[1]/(1-x[0]**2)
    assert log_phase_slope*rate-second<0
    # C'_ij for C_ij = (lambda_j-lambda_i) T / (2 pi).
    deriv=[(v[1]*T+v[0]*rate)/(2*arb.pi()) for v in exactg]
    flags=''.join('+' if v>0 else '-' if v<0 else '?' for v in deriv)
    assert flags=='--+-+-+--+--+++'
    if point is not None:
        u=(point-s0)/h
        assert abs(u)<1
        v=arb(0)
        for a in reversed(list(p[7])):v=v*u+a
        return 2*(v+arb(0,E))
    return rate,second,flags,T,gr
def certify_positive(G,gc,c,err,nodes):
    # Rectangle bounds only use the real s interval for the time remainder.
    # Cauchy bounds in s cancel small dual coefficients before taking radii.
    real_g=max(abs(bounds(g)).upper() for g in G)+tail(max(abs(v).upper() for v in gc),1)
    real_c=sum(extent(v,1) for v in c)+15*err
    outer_c=sum(extent(v,R) for v in c)
    outer_g=max(abs(v).upper() for v in gc)
    imag_g=max(abs(v.imag).upper() for v in gc)
    # q''>0 near each interior support and q'<0 at the last support.
    intervals=[]
    left=arb(0);pad=arb('.055')
    for i,node in enumerate(nodes):
        lo=(node.lower()-pad).mid();hi=(node.upper()+pad).mid()
        assert left<lo
        intervals.append((left,lo,0))
        intervals.append((lo,hi,2 if i<7 else 1))
        left=hi
    degree=10
    powers=[[v] for v in c]
    for a,g in zip(powers,G):
        for k in range(1,degree+3):a.append(a[-1]*g)
    def sign_on(l,r,k):
        mid=(l+r).mid()/2
        width=max(abs(mid-l).upper(),abs(r-mid).upper())
        sincos=[(g*mid).sin_cos() for g in G]
        errors=arb(0)
        terms=[]
        for d in range(degree):
            m=k+d
            p=sum(a[m]*sc[1-m%2] for a,sc in zip(powers,sincos))
            sign=(-1)**((m+1)//2)
            if k==1:sign*=-1
            coef=sign*bounds(p)
            errors+=(tail(outer_c*outer_g**m*(imag_g*abs(mid)).exp(),1)
                     +15*err*real_g**m)*width**d/factorial(d)
            terms.append(coef/factorial(d))
        rem=real_c*real_g**(degree+k)*width**degree/factorial(degree)
        value=terms[0]-sum(abs(z)*width**i for i,z in enumerate(terms[1:],1))
        return value>errors+rem
    while intervals:
        l,r,k=intervals.pop()
        if sign_on(l,r,k):continue
        assert r-l>arb('1e-7'),('sign',float(l),float(r),k)
        m=(l+r).mid()/2
        intervals.extend([(l,m,k),(m,r,k)])
if __name__=='__main__':
    bins=int(sys.argv[1]) if len(sys.argv)>1 else 64
    start=int(sys.argv[2]) if len(sys.argv)>2 else 0
    end=int(sys.argv[3]) if len(sys.argv)>3 else bins
    for j in range(start,end):
        rate,second,flags,T,g=chart(j,bins)
        print(j,bins,rate.lower().str(12),rate.upper().str(12),second.str(5),flags,flush=True)

