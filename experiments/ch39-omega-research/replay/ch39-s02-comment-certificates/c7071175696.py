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
for n in [101,242]:
    print('shell',n,generate(n).str(15))
for i in range(4):
    data=[arb(row.split()[2*i]) for row in table]
    H=dual_data(data)
    start=read_height(H,'0','0')
    end=read_height(H,'.744','-2.2763')
    print('data',i,start.str(14),end.str(14))
    assert start<arb('.00006') and end>arb('.05579')
