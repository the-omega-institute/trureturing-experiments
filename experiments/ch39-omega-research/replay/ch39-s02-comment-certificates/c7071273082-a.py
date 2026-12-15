"""Chapter 39, three-source coefficient matrices. Requires python-flint 0.9."""
from itertools import combinations, product
from math import prod
from flint import acb, acb_mat, arb, ctx

ctx.prec = 160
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
ctx.prec = 128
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

def dual_data(data):
    u,d,V=input_data(data)
    D=weighted(V,[v*v for v in d])
    M=acb_mat([[D[i][j]/(u[i]*u[j]) for j in N]for i in N])
    roots=sorted([v.real for v in M.charpoly().roots(tol=arb('1e-57'))],key=float)
    W=acb_mat(3,3)
    for k,(q,j) in enumerate(zip(roots,[2,1,0])):
        # Nonzero kernel vector for M-qI from the j-column of the adjugate.
        T=acb_mat([[M[a,b]-int(a==b)*q for b in N]for a in N])
        for i in N:
            sub=acb_mat([[T[a,b] for b in N if b!=i] for a in N if a!=j])
            W[i,k]=(-1)**(i+j)*sub.det()
    B=acb_mat([[u[i]*W[i,j] for j in N]for i in N])
    G=B.conjugate().transpose()*B
    Gi=G.inv()
    return acb_mat([[G[i,j]*Gi[i,j] for j in N]for i in N])
ctx.prec=256
def invert(x):
    l,r=arb('3.084'),arb('3.103')
    assert cosine(r)<x<cosine(l)
    for _ in range(160):
        m=(l+r)/2
        if cosine(m)>x:l=m
        elif cosine(m)<x:r=m
        else:break
    return l.union(r)
def generate(n):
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
    return out
def read_height(H,alpha,bravo):
    z=[acb(1),acb(0,arb(alpha)).exp(),acb(0,arb(bravo)).exp()]
    q=sum(z[i].conjugate()*H[i,j]*z[j] for i in N for j in N)
    return 4/(1+q.real)
def bisect(fn,l,r):
    assert fn(l)<0<fn(r)
    for _ in range(130):
        mid=(l+r)/2
        val=fn(mid)
        if val<0:l=mid
        elif val>0:r=mid
        else:break
    return l.union(r)

def height_sup(H):
    def phase(a):
        e=acb(0,a).exp()
        k=H[0,2]+H[1,2]*e.conjugate()
        return [acb(1),e,-k.conjugate()/abs(k)]
    def derivative(a):
        e=acb(0,a).exp();c=H[1,2]*e.conjugate();k=H[0,2]+c
        return -2*(H[0,1]*e).imag-2*(acb(0,-1)*c*k.conjugate()).real/abs(k)
    alpha=bisect(derivative,arb('.7'),arb('.8'))
    z=phase(alpha)
    vals=[(z[i].conjugate()*sum(H[i,j]*z[j] for j in N)).real for i in N]
    lower=(4/(1+sum(vals))).lower()
    dual=[v.lower()-arb('1e-24') for v in vals]
    # The same diagonal dual witness covers the entire torus.
    K=acb_mat([[H[i,j]-int(i==j)*dual[i] for j in N]for i in N])
    for n in [1,2,3]:
        assert acb_mat([[K[i,j] for j in range(n)] for i in range(n)]).det().real>0
    return lower.union((4/(1+sum(dual))).upper())

def shell_response(s):
    x=cosine(s);xp=1-s+3/(2*(s+1)**2)
    t=(1-x*x).sqrt();z=acb(x,t);zp=acb(xp,-x*xp/t)
    H,Hp=acb_mat(9,9),acb_mat(9,9)
    for i,j in combinations(range(9),2):
        p,q=points[i],points[j]
        ds=sum((a-b)**2 for a,b in zip(p,q))
        if ds>12: continue
        v=acb(-1 if ds==2 and sum(p)==7 else 1);vp=acb(0)
        if ds==12:
            v,vp=(z,zp) if sum(p)<sum(q) else (z.conjugate(),zp.conjugate())
        H[i,j],H[j,i]=v,v.conjugate()
        Hp[i,j],Hp[j,i]=vp,vp.conjugate()
    sr=(25+16*x).sqrt();r=(-1+sr)/2;rp=4*xp/sr
    g=((1-s)**2+8*x/s).sqrt();gp=(2*(s-1)+8*(xp/s-x/(s*s)))/(2*g)
    l,m=(1-s-g)/2,(1-s+g)/2
    lp,mp=(-1-gp)/2,(-1+gp)/2
    A=H-l*I;B=H-m*I
    den=(s-l)*(s-m)
    denp=(1-lp)*(s-m)+(s-l)*(1-mp)
    T=(H+(1+r)*I)*triv/(1+2*r)
    V=A*B*standard/den
    F=T+V
    Fp=(Hp+rp*I)*triv/(1+2*r)-T*2*rp/(1+2*r)
    Fp+=((Hp-lp*I)*B+A*(Hp-mp*I))*standard/den-V*denp/den
    ids=[0,2,6];v=[acb(1),z,z.conjugate()];vp=[acb(0),zp,zp.conjugate()]
    G=acb_mat(3,3);D=acb_mat(3,3)
    for i,a in enumerate(ids):
        for j,b in enumerate(ids):
            h=v[i].conjugate()*v[j]
            G[i,j]=h*F[a,b]
            D[i,j]=h*Fp[a,b]+(vp[i].conjugate()*v[j]+v[i].conjugate()*vp[j])*F[a,b]
    Re=lambda Q:acb_mat([[Q[i,j].real for j in N]for i in N])
    E=Re(G); ratio=G.det().real/E.det().real
    rate=ratio*((G.inv()*D).trace()-(E.inv()*Re(D)).trace()).real
    return ratio,rate

if __name__=='__main__':
    width=arb('.019')
    for bins in [16384,32768,65536]:
        ranges=[]
        try:
            for j in range(bins):
                cell=arb('3.084')+width*(arb(j)/bins).union(arb(j+1)/bins)
                v=shell_response(cell)[1];assert v>0
                ranges.append(v.lower())
            break
        except (AssertionError,ZeroDivisionError): pass
    assert len(ranges)==bins
    print('positive s derivative',bins,min(ranges).str(10),flush=True)
    def energy(s):
        return (1-(25+16*cosine(s)).sqrt())/2-2*s
    center=bisect(lambda s:4*s**5+8*s**4-23*s**3-88*s**2-98*s-40,arb(3),arb('3.2'))
    target=energy(center)+arb('.0001')
    left=bisect(lambda s:target-energy(s),arb('3.084'),center)
    right=bisect(lambda s:energy(s)-target,center,arb('3.103'))
    def area(s):return (cosine(s).acos()-cosine(left).acos())/arb.pi()
    print('energy alone',area(right).str(15))
    for i in range(4):
        data=[arb(row.split()[2*i]) for row in table]
        H=dual_data(data);sup=height_sup(H)
        assert read_height(H,'0','0')<arb('.00006')<shell_response(left)[0]
        if shell_response(right)[0]<sup: edge=right
        else:
            low=bisect(lambda s:shell_response(s)[0]-sup.lower(),left,right)
            high=bisect(lambda s:shell_response(s)[0]-sup.upper(),left,right)
            edge=low.union(high)
        print(i,'chi-max',sup.str(17),'lower x',cosine(edge).str(15),'density',area(edge).str(15), 'relative', (area(edge)/area(right)).str(13),flush=True)
