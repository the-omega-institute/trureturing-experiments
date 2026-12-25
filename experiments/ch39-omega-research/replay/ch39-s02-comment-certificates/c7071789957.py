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
def geometry(F,H,D):
    v=dark(F,D)
    K=acb_mat(4,4)
    hv=H*v
    for i in N:
        for j in N:K[i,j]=H[J[i],J[j]]
        K[i,3]=hv[J[i],0]
        K[3,i]=hv[J[i],0].conjugate()
    K[3,3]=(adj(v)*hv)[0,0].real
    vals,V=K.eig(right=True,algorithm="rump")
    G=acb_mat(4,4)
    for i in N:
        for j in N:G[i,j]=F[J[i],J[j]]
    B=adj(V)*G*V
    out=min((1-abs(B[i,j])**2/(B[i,i].real*B[j,j].real)).lower() for i,j in combinations(range(4),2))
    return out
def observe():
    vals=[]
    for k in range(4):
        dat=[(arb(row.split()[2*k]),arb(row.split()[2*k+1])) for row in table]
        box=[(c-4*w).union(c+4*w) for c,w in dat]
        def deviation(ls):
            l,m,h=ls;r=(l/h)**2+(m/h)**2
            return (r/(1+r)).sqrt()
        s=deviation(box[:3])+deviation(box[3:6])
        angle=(1-(box[7].cos()*box[8].cos())**2).sqrt()
        assert angle>s and angle+s<arb('.073')
        vals.append((angle-s).lower())
    print("minimum same-ray veto margin",min(vals).str(12))
def atzeros():
    for n in (101,242):
        x=acb(0,acb.zeta_zero(n).imag*(arb(3)/2).log()).exp().real
        F=projector(invert(x),x);H=hamilton(x)
        m=min(geometry(F,H,D) for D in allsets)
        assert m>arb('.0086')
        print(n,m.str(14))

observe()
atzeros()
def fullwindow():
    ctx.prec=128
    stack=[(arb('3.084'),arb('3.103'),allsets,0)]
    minval=arb(1)
    visits=0;accepted=0
    while stack:
        l,r,sets,n=stack.pop()
        x=cosine(r).union(cosine(l));F=projector(l.union(r),x);H=hamilton(x)
        unresolved=[]
        for D in sets:
            visits+=1
            try: value=geometry(F,H,D)
            except (ValueError,ZeroDivisionError):value=arb(0)
            if value>arb('.0054'):
                minval=min(minval,value);accepted+=1
            else:unresolved.append(D)
        if unresolved:
            assert n<23,(l,r,unresolved)
            m=(l+r)/2
            stack.extend([(l,m,unresolved,n+1),(m,r,unresolved,n+1)])
        if visits//50000!=(visits-len(sets))//50000:
            print('progress',float(l),accepted,visits,flush=True)
    print('all shell band 15 supports, accepted leaves, trials, minimum certified squared distance',accepted,visits,minval.str(13),flush=True)
fullwindow()

ctx.prec=768
def perturbed_gap(F,H,D):
    v=dark(F,D)
    K=acb_mat(4,4)
    hv=H*v
    for i in N:
        for j in N:K[i,j]=H[J[i],J[j]]
        K[i,3]=hv[J[i],0]
        K[3,i]=hv[J[i],0].conjugate()
    K[3,3]=(adj(v)*hv)[0,0].real
    vals,V=K.eig(right=True,algorithm="rump")
    G=acb_mat(4,4)
    for i in N:
        for j in N:G[i,j]=F[J[i],J[j]]
    B=adj(V)*G*V
    norms=[(B[i,i].real/sum(abs(V[j,i])**2 for j in range(4))).sqrt() for i in range(4)]
    g=[min(abs(vals[i]-vals[j]).lower() for j in range(4) if i!=j) for i in range(4)]
    edges=[]
    for i,j in combinations(range(4),2):
        d=(1-abs(B[i,j])**2/(B[i,i].real*B[j,j].real)).sqrt()
        b=d-arb('.073')
        assert b>0
        h=min(g[i],g[j])
        edges.append((h*b/(b+1/norms[i]+1/norms[j])).lower())
    return min(min(edges),min(g)/2)

for n in (101,242):
    x=acb(0,acb.zeta_zero(n).imag*(arb(3)/2).log()).exp().real
    F=projector(invert(x),x)
    H=hamilton(x)
    print("perturbation lower",n,min(perturbed_gap(F,H,D) for D in allsets).str(12))
