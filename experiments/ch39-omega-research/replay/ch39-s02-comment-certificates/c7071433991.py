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

def lower(box):
    u,d,V=input_data(box);ue=[prod(u[j] for j in N if i!=j) for i in N];de=[prod(d[j] for j in N if i!=j) for i in N]
    def diag(v,w):
        return [sum(v[j]**2*V[i][j].abs_lower().union(V[i][j].abs_upper())**2 for j in N)/w[i]**2 for i in N]
    m=diag(d,u);adj=diag(de,ue)
    low3=max(x.lower() for x in m)
    upper2=sum(x.upper() for x in adj)/low3
    # lambda_1+lambda_2 <= 2 lambda_2; lambda_3+lambda_j >= lambda_3.
    gap=min(2-2*upper2,low3-2)
    assert gap>arb('1.5')
    det=prod(u)**2;tr=sum(v*v for v in u)
    chi=arb('.29')
    floor=arb(3)/2*gap*(2*det*(1/chi-1)/tr).sqrt()/(16*arb.pi()**2)
    return gap.lower(),floor.lower()
for k in range(4):
    data=[tuple(map(arb,row.split()[2*k:2*k+2])) for row in table]
    g,v=lower(intervals(data,[(-4,4)]*10))
    assert v>arb('1e-10')
    print(k,g.str(11),v.str(11))
