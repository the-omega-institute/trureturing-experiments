"""Chapter 39, three-source coefficient matrices. Requires python-flint 0.9."""
from itertools import combinations, product
from math import prod
from flint import acb, acb_mat, arb, ctx

ctx.prec = 768
N = range(3)
PAIR = list(combinations(N, 2))
# Each string contains the four scale columns (center and half-width).
# Rows: y_u, y_c, y_t, y_d, y_s, y_b, theta12, theta23, theta13, delta.
table = [
    "6.15e-6 .14e-6 5.84e-6 .13e-6 5.54e-6 .13e-6 5.07e-6 .12e-6",
    ".00311 .00005 .00295 .00005 .00280 .00005 .00257 .00005",
    ".8616 .0043 .8242 .0043 .7880 .0044 .7309 .0046",
    "1.35e-5 .02e-5 1.28e-5 .02e-5 1.22e-5 .02e-5 1.12e-5 .02e-5",
    ".000268 .000003 .000254 .000003 .000242 .000003 .000222 .000003",
    ".01401 .00009 .01321 .00009 .01246 .00009 .01130 .00008",
    ".22704 .00082 .22705 .00082 .22705 .00082 .22705 .00082",
    ".04275 .00042 .04307 .00042 .04339 .00042 .04394 .00043",
    ".00377 .00008 .00380 .00008 .00383 .00008 .00388 .00008",
    "1.139 .023 1.139 .023 1.139 .023 1.139 .023",
]
def input_data(box):
    u,d = box[:3],box[3:6]
    h,k,t,phase = box[6:]
    sh,ch = h.sin(),h.cos()
    sk,ck = k.sin(),k.cos()
    st,ct = t.sin(),t.cos()
    z = acb(0,phase).exp()
    V = [[ch*ct, sh*ct, st*z.conjugate()],
         [-sh*ck-ch*sk*st*z, ch*ck-sh*sk*st*z, sk*ct],
         [sh*sk-ch*ck*st*z, -ch*sk-sh*ck*st*z, ck*ct]]
    return u,d,[[acb(v) for v in row] for row in V]

def weighted(V, weights):
    return [[sum(weights[k]*V[i][k]*V[j][k].conjugate() for k in N)
             for j in N] for i in N]

"""Uniform three-ray geometric bounds on the RH-selected energy window."""
from flint import acb, arb, acb_mat, ctx
from itertools import combinations, permutations, product
ctx.prec = 768
points = [p for p in product(range(5),repeat=3) if sum(a*a for a in p)==17]
I = acb_mat([[int(i==j) for j in range(9)] for i in range(9)])
triv = acb_mat(9,9)
sign = acb_mat(9,9)
action = []
for perm in permutations(range(3)):
    sigma = [points.index(tuple(p[i] for i in perm)) for p in points]
    action.append(sigma)
    parity = (-1)**sum(perm[i]>perm[j] for i,j in combinations(range(3),2))
    for i,j in enumerate(sigma):
        triv[j,i] += arb(1)/6
        sign[j,i] += arb(parity)/6
standard = I-triv-sign

def representatives(size):
    picks = []
    for word in combinations(range(9),size):
        if word==min(tuple(sorted(g[i] for i in word)) for g in action):
            picks.append(word)
    return picks
pair_reps,triple_reps = representatives(2),representatives(3)

def cosine(s):
    return (-s*s+2*s+3-3/(s+1))/2

def projector(s,x):
    z = acb(x,(1-x*x).sqrt())
    H = acb_mat(9,9)
    for i,j in combinations(range(9),2):
        p,q = points[i],points[j]
        d = sum((a-b)**2 for a,b in zip(p,q))
        if d>12: continue
        v = acb(-1 if d==2 and sum(p)==7 else 1)
        if d==12: v = z if sum(p)<sum(q) else z.conjugate()
        H[i,j],H[j,i] = v,v.conjugate()
    r = (-1+(25+16*x).sqrt())/2
    gap = ((1-s)**2+8*x/s).sqrt()
    l,m = (1-s-gap)/2,(1-s+gap)/2
    assert m<1<r<s and l<m and -1-r<1 and -1<1
    return ((H+(1+r)*I)*triv/(1+2*r)
            +(H-l*I)*(H-m*I)*standard/((s-l)*(s-m)))

def observed_gram(data):
    u,d,V=input_data(data)
    D=weighted(V,[v*v for v in d])
    M=acb_mat([[D[i][j]/(u[i]*u[j]) for j in N]for i in N])
    roots=sorted([v.real for v in M.charpoly().roots(tol=arb('1e-205'))],key=float)
    W=acb_mat(3,3)
    for k,(q,j) in enumerate(zip(roots,[2,1,0])):
        # Nonzero kernel vector for M-qI from the j-column of the adjugate.
        T=acb_mat([[M[a,b]-int(a==b)*q for b in N]for a in N])
        for i in N:
            sub=acb_mat([[T[a,b] for b in N if b!=i] for a in N if a!=j])
            W[i,k]=(-1)**(i+j)*sub.det()
    for k in N:
        norm=sum(abs(W[i,k])**2 for i in N).sqrt()
        for i in N: W[i,k]/=norm
    B=acb_mat([[u[i]*W[i,j] for j in N]for i in N])
    G=B.conjugate().transpose()*B
    Gi=G.inv()
    return G,[G[i,i].real for i in N],roots
ctx.prec=768
def invert(x):
    l,r=arb('3.084'),arb('3.103')
    assert cosine(r)<x<cosine(l)
    for _ in range(640):
        m=(l+r)/2
        if cosine(m)>x:l=m
        elif cosine(m)<x:r=m
        else:break
    return l.union(r)
def shell_gram(n):
    beta=acb.zeta_zero(n).imag*(arb(3)/2).log()
    e=acb(0,beta).exp()
    x=e.real
    # projector(s,x) uses positive sine; conjugate the whole frame if sine < 0.
    F=projector(invert(x),x)
    if e.imag<0: F=F.conjugate()
    else: assert e.imag>0
    vertices=[(0,1,4),(1,0,4),(3,2,2)]
    ids=[points.index(v) for v in vertices]
    # H[left,middle]=+1, H[right,middle]=conjugate(exp(i beta)).
    # The mixed triangle through the middle gives -exp(i beta) in one orientation.
    # Its real minus sign can be absorbed into a real column.
    phase=[acb(1),e,e.conjugate()]
    G=acb_mat([[phase[i].conjugate()*F[a,b]*phase[j]
                for j,b in enumerate(ids)] for i,a in enumerate(ids)])
    B=acb_mat([[G[i,j].real for j in N]for i in N])
    out=G.det().real/B.det().real
    assert arb('.0549')<out<arb('.0557')
    return G
def realpart(M):return acb_mat([[M[i,j].real for j in N]for i in N])
def imagpart(M):return acb_mat([[M[i,j].imag for j in N]for i in N])
def diag(v):return acb_mat([[int(i==j)*v[i] for j in N]for i in N])
ident=diag([1]*3)

def spectrum(M):
    vals=sorted([e.real for e in M.eig(algorithm="rump")],key=float)
    assert vals[0]<vals[1]<vals[2]
    projs=[]
    for i in N:
        j,k=[h for h in N if h!=i]
        projs.append((M-vals[j]*ident)*(M-vals[k]*ident)/((vals[i]-vals[j])*(vals[i]-vals[k])))
    return vals,projs

def realroot(M):
    vals,P=spectrum(M)
    assert vals[0]>0
    return realpart(sum((q.sqrt()*p for q,p in zip(vals,P)),acb_mat(3,3)))

def normalize(p):
    return p/(p.transpose()*p)[0,0].real.sqrt()
def cross(x,y):
    return acb_mat([[x[(i+1)%3,0]*y[(i+2)%3,0]-x[(i+2)%3,0]*y[(i+1)%3,0]]for i in N])
def axes(G):
    T=realroot(realpart(G)); Ti=T.inv()
    K=Ti*imagpart(G)*Ti
    n=normalize(acb_mat([[K[2,1]],[K[0,2]],[K[1,0]]]))
    j=min(N,key=lambda i:float(abs(n[i,0])))
    e=acb_mat([[int(i==j)]for i in N])
    e=normalize(e-n*n[j,0])
    q=cross(n,e)
    Q=acb_mat([[e[i,0],q[i,0],n[i,0]]for i in N])
    return T,Ti,Q

def gramratio(G):return G.det().real/realpart(G).det().real
def source_pair(n,col,phi):
    shell=shell_gram(n)
    obs,weights,lam=observed_gram([arb(row.split()[2*col]) for row in table])
    G=acb_mat([[obs[i,j]/(weights[i]*weights[j]).sqrt() for j in N]for i in N])
    def phase(t):
        z=[acb(0,t*q/2).exp() for q in [arb(0),arb('.744'),arb('-2.2763')]]
        return acb_mat([[z[i].conjugate()*G[i,j]*z[j] for j in N]for i in N])
    hit=gramratio(shell)
    l,r=arb(0),arb(1)
    assert gramratio(phase(l))<hit<gramratio(phase(r))
    for j in range(550):
        m=(l+r)/2
        v=gramratio(phase(m))
        if v<hit:l=m
        elif v>hit:r=m
        else:break
    assert r-l<arb('1e-110')
    S,Si,Q=axes(shell);T,Ti,W=axes(phase(l.union(r)))
    O=acb_mat([[phi.cos(),-phi.sin(),0],[phi.sin(),phi.cos(),0],[0,0,1]])
    L=Si*Q*O*W.transpose()*T
    C=L*diag(weights)*L.transpose(); D=L*diag([a*b for a,b in zip(weights,lam)])*L.transpose()
    return C/C.trace().real,D/D.trace().real

def dot(x,y):return (x.transpose()*y)[0,0].real
def matched(n,col,phi,theta,scale):
    C,D=source_pair(n,col,phi)
    J=C*D-D*C
    normal=normalize(acb_mat([[J[2,1]],[J[0,2]],[J[1,0]]]))
    j=min(N,key=lambda i:float(abs(normal[i,0])))
    base=acb_mat([[int(i==j)] for i in N])
    e=normalize(base-normal*dot(base,normal))
    f=cross(normal,e)
    p=e*theta.cos()+f*theta.sin()
    q=cross(normal,p)
    c=dot(p,J*q)
    A=dot(normal,C*p)
    h=dot(normal,D*p)/A
    w=c*(p*(dot(normal,C*q)/A)-q)
    x=scale.sqrt()*p
    y=h*x+w/scale.sqrt()
    residual=C*y-D*x
    # a*y-b*x=residual; the normal component vanishes by construction.
    a=dot(q,residual)/dot(q,y)
    b=(a*dot(p,y)-dot(p,residual))/dot(p,x)
    sa=a-dot(x,C.inv()*x);sb=b-dot(y,D.inv()*y)
    assert sa>0 and sb>0,(sa.str(9),sb.str(9))
    def lift(M,v,t):
        return acb_mat([[M[i,j] if i<3 and j<3 else t if i==j else v[min(i,j),0] for j in range(4)]for i in range(4)])
    P,Q=lift(C,x,a),lift(D,y,b)
    assert all(z.contains(0) for z in (P*Q-Q*P).entries())
    return P,Q
J=[0,2,6]
allsets=list(combinations([i for i in range(9) if i not in J],4))
def relative(A,R,C):
    return acb_mat([[A[i,j] for j in C]for i in R])
def adj(A):return A.conjugate().transpose()
def hamilton(x):
    z=acb(x,(1-x*x).sqrt())
    H=acb_mat(9,9)
    for i,j in combinations(range(9),2):
        p,q=points[i],points[j];d=sum((a-b)**2 for a,b in zip(p,q))
        if d>12: continue
        v=acb(-1 if d==2 and sum(p)==7 else 1)
        if d==12:v=z if sum(p)<sum(q) else z.conjugate()
        H[i,j],H[j,i]=v,v.conjugate()
    return H
def dark(F,D):
    best=max(D,key=lambda i:float(relative(F,[j for j in D if i!=j],[j for j in D if i!=j]).det().real.mid()))
    T=[j for j in D if best!=j]
    coeff=-relative(F,T,T).inv()*relative(F,T,[best])
    v=acb_mat(9,1);v[best,0]=1
    for j,q in enumerate(T):v[q,0]=coeff[j,0]
    return v/(adj(v)*v)[0,0].real.sqrt()
def parts(s,x,H):
    r=(-1+(25+16*x).sqrt())/2
    gap=((1-s)**2+8*x/s).sqrt()
    roots=[(1-s-gap)/2,(1-s+gap)/2,s]
    plus=(H+(1+r)*I)*triv/(1+2*r)
    projs=[plus,triv-plus,sign]
    for i,v in enumerate(roots):
        a,b=[q for j,q in enumerate(roots) if j!=i]
        projs.append((H-a*I)*(H-b*I)*standard/((v-a)*(v-b)))
    return projs
def adj(M): return M.conjugate().transpose()
def flatten(M):
    v=[M[i,i].real for i in range(4)]
    for i,j in combinations(range(4),2):v.extend((M[i,j].real,M[i,j].imag))
    return v
def permutation(p):
    A=acb_mat(9,9)
    for i,x in enumerate(points):A[points.index(tuple(x[k] for k in p)),i]=1
    return A
def modes(n,times):
    z=acb(0,acb.zeta_zero(n).imag*(arb(3)/2).log()).exp()
    x=z.real;s=invert(x);F=projector(s,x);H=hamilton(x)
    proj=parts(s,x,H)
    if z.imag<0:
        F=F.conjugate();proj=[p.conjugate() for p in proj]
    E=acb_mat(9,4);phase=[acb(1),z,z.conjugate()]
    for i in N:E[J[i],i]=phase[i]
    d=dark(F,(1,3,4,5))
    for i in range(9):E[i,3]=d[i,0]
    if z.imag<0:H=H.conjugate()
    full=proj[:]
    ratios={}
    for j in (0,1,2,3,4,5,7,8):
        A=acb_mat(9,9);A[j,j]=1
        if j in (3,4,5,7,8):
            ratio=abs(d[j,0])**2/abs(d[1,0])**2
            ratios[j]=ratio
            A[1,1]-=ratio
            C=H*A-A*H
            A=-(H*C-C*H)/2
        full.append(A)
    base=[flatten(adj(E)*m*E) for m in full]
    a,b=2,6
    bond=acb_mat(9,9)
    orig=hamilton(x)[a,b];orig=orig if z.imag>0 else orig.conjugate()
    bond[a,b]=orig;bond[b,a]=orig.conjugate()
    return base[:13],base[13],flatten(adj(E)*bond*E),ratios
def finite_parent(n,col,phi,z,times):
    P,Q=matched(n,col,phi,arb(0),z)
    ev=sorted([v.real for v in P.eig(algorithm="rump")],key=float)
    unit=acb_mat([[int(i==j) for j in range(4)]for i in range(4)])
    targets=[]
    for i in range(4):
        U=unit
        for j in range(4):
            if i!=j:U=U*(P-ev[j]*unit)/(ev[i]-ev[j])
        targets.append(flatten(U))
    source,extra,bond,ratios=modes(n,times)
    cols=source+targets[:3]
    M=acb_mat([[c[i] for c in cols] for i in range(16)])
    sol=M.solve(acb_mat([[-b,-a] for b,a in zip(bond,extra)]))
    # Gauge v_6=0. For y=t^2 v_8, these affine functions give lim t^2 v_j.
    u=[(arb(0),arb(0)) for j in range(9)];u[8]=(arb(0),arb(1))
    for k,j in enumerate((0,1,2,3,4,5,7)):
        if j in ratios:u[j]=tuple(sol[6+k,i].real for i in (0,1))
    u[1]=tuple(-sum(r*u[j][i] for j,r in ratios.items()) for i in (0,1))
    from itertools import permutations
    lines=[((u[j][0]-u[k][0])/2,(u[j][1]-u[k][1])/2,j,k) for j,k in permutations(range(9),2)]
    # A crossing between a decreasing and increasing line certifies the global
    # lower bound; majorization of all the lines gives the upper bound there.
    # Try the tightest such crossing first using floats for search only.
    candidates=[]
    for i,(a,b,_,_) in enumerate(lines):
        if not b<0:continue
        for j,(c,d,_,_) in enumerate(lines):
            if not d>0:continue
            yy=(a-c)/(d-b);height=a+b*yy
            candidates.append((float(height),i,j))
    for _,i,j in sorted(candidates,reverse=True):
        a,b,j1,k1=lines[i];c,d,j2,k2=lines[j]
        yy=(a-c)/(d-b)
        height=a+b*yy
        ub=max((aa+bb*yy).upper() for aa,bb,_,_ in lines)
        if ub-height.lower()>arb('1e-45'):continue
        # Verify that the limiting parent spectrum is simple on the optimal
        # path, so all the positive readout weights can still be used.
        vals=[sol[k,0].real+yy*sol[k,1].real for k in (13,14,15)]+[arb(0)]
        mingap=min(abs(vals[i]-vals[j]).lower() for i,j in combinations(range(4),2))
        H=height.lower().union(ub)
        assert H>0 and mingap>0
        print(n,col,'sharp t^2 max|v|',H.str(13),'parameter',yy.str(11),'limit gap',mingap.str(10),'contacts',j1,k1,j2,k2,flush=True)
        return
    raise AssertionError('no certified crossing')
if __name__=='__main__':
    import sys
    tau=arb(sys.argv[1]) if len(sys.argv)>1 else arb('.5')
    for k in range(4):
        for n in (101,242):
            phi=128 if n==101 else 348 if k<3 else 138
            scale='6.4e-8' if n==101 else '6.2e-9' if k<3 else '3.44e-9'
            finite_parent(n,k,phi*arb.pi()/401,arb(scale),[(tau,arb(1))])

def modes(n,times):
    z=acb(0,acb.zeta_zero(n).imag*(arb(3)/2).log()).exp()
    x=z.real;s=invert(x);F=projector(s,x);H=hamilton(x)
    proj=parts(s,x,H)
    if z.imag<0:
        F=F.conjugate();proj=[p.conjugate() for p in proj]
    E=acb_mat(9,4);phase=[acb(1),z,z.conjugate()]
    for i in N:E[J[i],i]=phase[i]
    d=dark(F,(1,3,4,5))
    for i in range(9):E[i,3]=d[i,0]
    r=(-1+(25+16*x).sqrt())/2;dd=((1-s)**2+8*x/s).sqrt()
    vals=[r,-1-r,arb(-1),(1-s-dd)/2,(1-s+dd)/2,s]
    # A centered, positive time average. Each (tau,weight) pair is split
    # equally between +/-tau (a singleton when tau=0).
    def average(A):
        out=acb_mat(9,9)
        for i in range(6):
            for j in range(6):
                coeff=sum(w*((vals[i]-vals[j])*tau).cos() for tau,w in times)
                out+=coeff*(proj[i]*A*proj[j])
        return out
    full=proj[:]
    for j in (0,1,2,3,4,5,7):
        bias=acb_mat(9,9);bias[j,j]=1
        full.append(average(bias))
    base=[flatten(adj(E)*m*E) for m in full]
    a,b=2,6
    bond=acb_mat(9,9)
    orig=hamilton(x)[a,b];orig=orig if z.imag>0 else orig.conjugate()
    bond[a,b]=orig;bond[b,a]=orig.conjugate()
    Z=average(bond)
    return base+[flatten(adj(E)*Z*E)]
def finite_parent(n,col,phi,z,times):
    P,Q=matched(n,col,phi,arb(0),z)
    ev=sorted([v.real for v in P.eig(algorithm="rump")],key=float)
    unit=acb_mat([[int(i==j) for j in range(4)]for i in range(4)])
    targets=[]
    for i in range(4):
        U=unit
        for j in range(4):
            if i!=j:U=U*(P-ev[j]*unit)/(ev[i]-ev[j])
        targets.append(flatten(U))
    source=modes(n,times)
    for pair in combinations(range(4),2):
        cols=source+[targets[i] for i in pair]
        M=acb_mat([[c[i] for c in cols]for i in range(16)])
        try:coeff=M.solve(acb_mat([[q]for q in flatten(P)]))
        except ZeroDivisionError:continue
        vals=ev.copy()
        for j,i in enumerate(pair):vals[i]-=coeff[14+j,0].real
        bond=coeff[13,0].real
        if not abs(bond)>0 or not all(abs(vals[i]-vals[j])>arb('1e-14') for i,j in combinations(range(4),2)):continue
        # Divide by the signed bond coefficient. The physical bond then has amplitude +1.
        vals=[v/bond for v in vals]
        gap=min(abs(vals[i]-vals[j]).lower() for i,j in combinations(range(4),2))
        onsite=max(abs(coeff[j,0].real/bond).upper() for j in range(6,13))
        print(n,col,pair,"fixed B-C amplitude 1, max absolute site potential",onsite.str(12),"minimum parent gap",gap.str(12),flush=True)
        return
    raise AssertionError("no simple parent")
if __name__=='__main__':
    import sys
    tau=arb(sys.argv[1]) if len(sys.argv)>1 else arb('.5')
    for k in range(4):
        for n in (101,242):
            phi=128 if n==101 else 348 if k<3 else 138
            scale='6.4e-8' if n==101 else '6.2e-9' if k<3 else '3.44e-9'
            finite_parent(n,k,phi*arb.pi()/401,arb(scale),[(tau,arb(1))])

