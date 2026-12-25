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
def enclosure(lo, hi):
    return arb(lo).union(arb(hi))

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

def one_bond(box):
    u,d,V = input_data(box)
    # Cancel factors symbolically in adj(M)=det(M) M^{-1}.
    ue = [prod(u[j] for j in N if j!=i) for i in N]
    de = [prod(d[j] for j in N if j!=i) for i in N]
    def scale(W,s):
        return [[W[i][j]*s[i]*s[j] for j in N] for i in N]
    M = scale(weighted(V,[q*q for q in d]),[1/q for q in u])
    inv = scale(weighted(V,[1/(q*q) for q in d]),u)
    adj = scale(weighted(V,[q*q for q in de]),[1/q for q in ue])
    def largest(H):
        diag = [H[i][i].real for i in N]
        return max(a.lower() for a in diag).union(sum(a.upper() for a in diag))
    large = largest(M)
    eigenvalues = [1/largest(inv),largest(adj)/large,large]
    if not eigenvalues[0]<eigenvalues[1]<eigenvalues[2]: return None
    bounds = []
    for lam,j in zip(eigenvalues,[2,1,0]):
        a,b = [i for i in N if i!=j]
        col = [adj[i][j]+lam*M[i][j] for i in N]
        col[j] = adj[j][j]+lam*(lam-M[a][a].real-M[b][b].real)
        low = [w.abs_lower()**2 for w in col]
        den = sum(low[i]*u[i].lower()**2 for i in N)*sum(low[i]/u[i].upper()**2 for i in N)
        if not den>0: return None
        bounds.append((sum(w.abs_upper()**2 for w in col)**2/den).upper())
    return max(bounds)

def intervals(data,pairs):
    return [(c+w*lo).union(c+w*hi) for (c,w),(lo,hi) in zip(data,pairs)]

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

import numpy as np
def positive(M):
    return (M[0,0].real > 0 and
            (M[0,0].real * M[1,1].real - abs(M[0,1])**2) > 0 and
            M.det().real > 0)

def check_range(lo,hi):
    F = projector(lo.union(hi),cosine(hi).union(cosine(lo)))
    unit = acb_mat([[int(i==j) for j in range(3)] for i in range(3)])
    for triple in triple_reps:
        G = acb_mat([[F[i,j] for j in triple] for i in triple])
        midpoint = [[complex(G[i,j].mid()) for j in range(3)] for i in range(3)]
        lam = np.linalg.eigvalsh(midpoint)  # guesses only
        floor = arb(str(float(lam[0])*0.995))
        ceil = min(110*floor,arb(str(float(lam[2])*1.015)))
        if not (floor>0 and positive(G-floor*unit) and positive(ceil*unit-G)):
            return False
    return True

def run():
    stack = [(arb('3.084'),arb('3.103'),0)]
    leaves = 0
    while stack:
        lo,hi,n = stack.pop()
        if check_range(lo,hi):
            leaves += 1
        else:
            assert n < 22
            m = (lo+hi)/2
            stack.extend([(lo,m,n+1),(m,hi,n+1)])
    print(len(triple_reps), "triple orbits;", leaves, "intervals; all Gram condition numbers < 110")
    print("angle lower bound", (arb(440)/111**2).str(13))


def observed_check():
    order=[0,2,1,3,4,6,5,9,8,7,0,1,3,4,2,5,8,6,7,9]
    for col,scale in enumerate([1,3,10,100]):
        data=[tuple(map(arb,row.split()[2*col:2*col+2])) for row in table]
        stack=[([(-4,4)]*10,0)]
        leaves=0
        while stack:
            parts,depth=stack.pop()
            upper=one_bond(intervals(data,parts))
            if upper is not None and upper<arb('.035'):
                leaves+=1
                continue
            assert depth<28
            j=order[depth%len(order)]
            lo,hi=parts[j]
            mid=(lo+hi)/2
            for span in [(lo,mid),(mid,hi)]:
                child=parts.copy()
                child[j]=span
                stack.append((child,depth+1))
        H=dual_data([c for c,w in data])
        p=max(1/H[i,i].real for i in N)
        k=(1+(1-p).sqrt())**2/p
        print(scale,'TeV',leaves,'data boxes, center cos^2',p.str(15),'minimum Gram condition number',k.str(15),flush=True)

run()
observed_check()
