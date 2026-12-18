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
def make_pencil(s,x,H):
    projs=parts(s,x,H)[:-1]
    z=acb(x,(1-x*x).sqrt());phase=[acb(1),z,z.conjugate()]
    def imagcol(P):
        return [(phase[i].conjugate()*P[J[i],J[j]]*phase[j]).imag for i,j in combinations(range(3),2)]
    vals=[imagcol(p) for p in projs]
    def coeff(pick):return acb_mat([[vals[k][j] for k in pick]for j in range(3)])
    subset=max(combinations(range(5),3),key=lambda p:float(abs(coeff(p).det().mid())))
    T=coeff(subset).inv()
    mats=[]
    for i in range(5):
        if i in subset:continue
        q=T*acb_mat([[v] for v in vals[i]])
        mats.append(projs[i]-sum((q[k,0]*projs[j] for k,j in enumerate(subset)),acb_mat(9,9)))
    return mats,phase
def target(K,v,phase):
    E=acb_mat(9,4)
    for i in N:E[J[i],i]=phase[i]
    for k in range(9):E[k,3]=v[k,0]
    return adj(E)*K*E
def planar(F,H,s,x,sets):
    mats,phase=make_pencil(s,x,H)
    G=acb_mat(4,4)
    for i in N:
        for j in N:G[i,j]=phase[i].conjugate()*F[J[i],J[j]]*phase[j]
    counts=[0,0,0]
    failed=[]
    for D in sets:
        try:
            v=dark(F,D);A,B=[target(K,v,phase) for K in mats]
        except (ZeroDivisionError,ValueError):
            failed.append(D);continue
        stack=[(arb(0),arb(1),0)]
        while stack:
            l,r,k=stack.pop()
            th=arb.pi()*l.union(r);K=th.cos()*A+th.sin()*B
            if any(not (K[i,3]*K[j,3].conjugate()).imag.contains(0) for i,j in combinations(range(3),2)):
                counts[1]+=1;continue
            try:
                vals,V=K.eig(right=True,algorithm="rump")
                X=adj(V)*G*V
                dmin=min((1-abs(X[i,j])**2/(X[i,i].real*X[j,j].real)).lower() for i,j in combinations(range(4),2))
                if dmin>arb('.073')**2:
                    counts[2]+=1;continue
            except (ValueError,ZeroDivisionError):pass
            if k>=18:
                failed.append(D);break
            m=(l+r)/2;stack.extend([(l,m,k+1),(m,r,k+1)])
    return counts,failed
def exact():
    ctx.prec=160
    for n in (101,242):
        x=acb(0,acb.zeta_zero(n).imag*(arb(3)/2).log()).exp().real
        s=invert(x)
        out,failed=planar(projector(s,x),hamilton(x),s,x,allsets)
        print(n,out,failed,flush=True)
        assert not failed
exact()
def whole():
    ctx.prec=128
    stack=[(arb('3.084'),arb('3.103'),allsets,0)]
    total=[0,0,0];leaves=0;maxdepth=0
    while stack:
        l,r,ds,k=stack.pop()
        s=l.union(r);x=cosine(r).union(cosine(l))
        try:
            out,failed=planar(projector(s,x),hamilton(x),s,x,ds)
        except (ValueError,ZeroDivisionError):
            out,failed=[0,0,0],ds
        leaves+=len(ds)-len(failed)
        total=[a+b for a,b in zip(total,out)]
        if failed:
            assert k<21,(k,l,r,failed)
            m=(l+r)/2;stack.extend([(l,m,failed,k+1),(m,r,failed,k+1)])
        maxdepth=max(k,maxdepth)
    print("whole band",leaves,total,maxdepth,flush=True)
whole()
