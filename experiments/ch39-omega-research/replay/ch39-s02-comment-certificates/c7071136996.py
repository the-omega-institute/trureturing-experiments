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

def intervals(data,pairs):
    return [(c+w*lo).union(c+w*hi) for (c,w),(lo,hi) in zip(data,pairs)]


def reality(box):
    u,d,V=input_data(box)
    ue=[prod(u[j] for j in N if j!=i) for i in N]
    de=[prod(d[j] for j in N if j!=i) for i in N]
    X=weighted(V,[v*v for v in d]); Y=weighted(V,[v*v for v in de])
    # J(V) in the PDG coordinates.
    h,k,t,dc=box[6:]
    J=h.sin()*h.cos()*k.sin()*k.cos()*t.sin()*t.cos()**2*dc.sin()
    C=J*prod((d[j]-d[i])*(d[j]+d[i]) for i,j in PAIR)/prod(u)**2
    assert C>0
    rr=arb(0)
    for a in N:
        b,c=[j for j in N if j!=a]
        # a,b entry of M = X_ab / (u_a u_b);
        # a,b entry of adj M = Y_ab / (ue_a ue_b).
        # Combine factors with the denominator C before interval evaluation.
        jnorm=J*prod((d[j]-d[i])*(d[j]+d[i]) for i,j in PAIR)
        part=((u[c]/u[b])*X[b][a]*Y[c][a]-(u[b]/u[c])*X[c][a]*Y[b][a])/jnorm
        rr+=(part.abs_upper()*u[b]/u[c])**2
    # min ||T z||^2 >= 3/largest eigenvalue of inverse(T*T)
    # use Frobenius norm of the inverse: lambda_max <= sum singular^2.
    # det T = 2 J(W) times the product of the three scale factors.
    return (4/(1+4/rr)).upper()
for k in range(4):
    data=[tuple(map(arb,row.split()[2*k:2*k+2])) for row in table]
    order=[8,9,3,4,5,1,0,7,2,6]*2
    stack=[([(-4,4)]*10,0)]
    bound,count=arb(0),0
    while stack:
        box,n=stack.pop()
        val=reality(intervals(data,box))
        if val<arb('.29'):
            bound=max(bound,val);count+=1;continue
        assert n<len(order)
        i=order[n];l,r=box[i];mid=(l+r)/2
        for sub in [(l,mid),(mid,r)]:
            child=box.copy();child[i]=sub;stack.append((child,n+1))
    print(k,count,bound.str(12))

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

paths=[]
for center in range(9):
    for a,c in combinations([i for i in range(9) if i!=center],2):
        def ds(i,j):
            return sum((v-w)**2 for v,w in zip(points[i],points[j]))
        if max(ds(a,center),ds(c,center))>12: continue
        if (a,center,c)==min((min(g[a],g[c]),g[center],max(g[a],g[c])) for g in action):
            paths.append((a,center,c))
def test(lo,hi):
    x=cosine(hi).union(cosine(lo));z=acb(x,(1-x*x).sqrt())
    F=projector(lo.union(hi),x)
    out=[]
    for a,b,c in paths:
        def tau(i):
            if ds(i,b)==12:return z if sum(points[i])<sum(points[b]) else z.conjugate()
            return acb(-1 if ds(i,b)==2 and sum(points[i])==7 else 1)
        phase=[tau(a),acb(1),tau(c)]
        ids=[a,b,c]
        G=acb_mat([[phase[i].conjugate()*F[ids[i],ids[j]]*phase[j] for j in range(3)]for i in range(3)])
        realpart=acb_mat([[G[i,j].real for j in range(3)] for i in range(3)])
        d=realpart.det().real
        if not d>0:return None
        out.append((G.det().real/d).lower())
    return min(out)
stack=[(arb('3.084'),arb('3.103'),0)]
lower,count=arb(1),0
while stack:
    l,r,n=stack.pop()
    bound=test(l,r)
    if bound is not None and bound>arb('.32'):
        lower=min(lower,bound);count+=1;continue
    m=(l+r)/2;assert n<16
    stack.extend([(l,m,n+1),(m,r,n+1)])
print(len(paths),count,lower.str(12))
