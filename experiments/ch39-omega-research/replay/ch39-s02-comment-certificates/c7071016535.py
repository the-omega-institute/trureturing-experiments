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

def shell_projector():
    # Largest standard-block root s at the two energy minima.
    def polynomial(s):
        return 4*s**5+8*s**4-23*s**3-88*s**2-98*s-40
    lo, hi = arb(3), arb('3.2')
    assert polynomial(lo) < 0 < polynomial(hi)
    for _ in range(115):
        m = (lo + hi)/2
        if polynomial(m)<0:
            lo = m
        elif polynomial(m)>0:
            hi = m
        else:
            break
    s = lo.union(hi)
    x = (-s*s+2*s+3-3/(s+1))/2
    z = acb(x, (1-x*x).sqrt())
    points = [p for p in product(range(5),repeat=3) if sum(v*v for v in p)==17]
    H = acb_mat(9,9)
    for i,j in combinations(range(9),2):
        p,q = points[i],points[j]
        distance = sum((a-b)**2 for a,b in zip(p,q))
        if distance>12: continue
        value = acb(1)
        if distance==2 and sum(p)==7: value = acb(-1)
        if distance==12: value = z if sum(p)<sum(q) else z.conjugate()
        H[i,j],H[j,i] = value,value.conjugate()
    r = (-1+(25+16*x).sqrt())/2
    spread = ((1-s)**2+8*x/s).sqrt()
    spec = [r,-1-r,arb(-1),s,(1-s-spread)/2,(1-s+spread)/2]
    I = acb_mat([[int(i==j) for j in range(9)]for i in range(9)])
    F = acb_mat(9,9)
    for idx in [0,3]:
        part = I
        for j,v in enumerate(spec):
            if j!=idx: part = part*(H-I*v)/(spec[idx]-v)
        F += part
    return F

def geometry(F):
    eta = min((1-abs(F[i,j])**2/(F[i,i].real*F[j,j].real)).lower()
              for i,j in combinations(range(9),2))
    one, two = [], []
    for triple in combinations(range(9),3):
        G = acb_mat([[F[i,j] for j in triple] for i in triple])
        assert G.det().real>0
        dual = G.inv()
        for i,j in PAIR:
            k = 3-i-j
            # Angle between ray k and normal to span{i,j}.
            one.append((1/(G[k,k].real*dual[k,k].real)).lower())
            # Squared overlap of the two normalized dual basis vectors.
            two.append((abs(dual[i,j])**2/(dual[i,i].real*dual[j,j].real)).upper())
    assert len(one)==len(two)==252 and min(one)>arb('.03859') and max(two)<arb('.945')
    assert eta>arb('.19398')
    return eta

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

def two_bonds(box):
    u,d,V = input_data(box)
    D = weighted(V,[q*q for q in d])
    t = arb('.01')
    dx = [D[i][0]+t*D[i][2] for i in N]
    # Throughout the real interpolation x=(1,0,t), Ax and Dx are independent.
    assert (D[1][0]+enclosure(0,t)*D[1][2]).real>0
    a = (u[0]/u[2])**2
    ratio = (dx[0]-a*dx[2]/t).abs_upper()/dx[1].abs_lower()
    return ((1-a)**2/((1+t*t)*(1+(a/t)**2+ratio**2))).lower()

def convex_distance(box,eta):
    def defect(vals):
        l,m,h = vals
        r = (l/h)**2+(m/h)**2
        return r/(1+r)
    t23,t13 = box[7:9]
    angle = (1-(t23.cos()*t13.cos())**2).sqrt()
    assert angle<eta.sqrt()/2
    return (angle/(1+2/eta)-defect(box[:3])-defect(box[3:6])).lower()

def intervals(data,pairs):
    return [(c+w*lo).union(c+w*hi) for (c,w),(lo,hi) in zip(data,pairs)]

def certificate(scale,index,eta):
    data = [tuple(map(arb,row.split()[2*index:2*index+2])) for row in table]
    order = [0,2,1,3,4,6,5,9,8,7,0,1,3,4,2,5,8,6,7,9]
    for width in [1,4]:
        spans = [(-width,width)]*10
        box = intervals(data,spans)
        dist,two = convex_distance(box,eta),two_bonds(box)
        assert dist>arb('.003') and two>arb('.975')
        stack = [(spans,0)]
        count,bound = 0,arb(0)
        while stack:
            parts,depth = stack.pop()
            val = one_bond(intervals(data,parts))
            if val is not None and val<arb('.035'):
                count += 1
                bound = max(bound,val)
                continue
            assert depth<28
            idx = order[depth%len(order)]
            lo,hi = parts[idx]
            mid = (lo+hi)/2   # All endpoints here are exactly representable dyadics.
            for item in [(lo,mid),(mid,hi)]:
                child = parts.copy()
                child[idx] = item
                stack.append((child,depth+1))
        print(scale,width,count,bound.str(8),two.str(8),dist.str(8),flush=True)

eta = geometry(shell_projector())
for index,scale in enumerate([1,3,10,100]):
    certificate(scale,index,eta)
