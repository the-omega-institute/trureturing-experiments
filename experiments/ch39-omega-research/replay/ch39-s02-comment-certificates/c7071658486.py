"""Validated one-loop unbroken SM from 1 TeV Table 2 center, using Taylor enclosures."""
from flint import arb,acb,acb_mat,ctx
from itertools import combinations
from pathlib import Path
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

ctx.prec=192
I=acb_mat([[int(i==j) for j in N]for i in N])
N3=range(3)
def adj(X): return X.conjugate().transpose()
def fixed(u):return acb_mat([[u[i]*int(i==j) for j in N]for i in N])
def coefficients(x,n):
    U,D,le,g=x
    us,ds,es,gs=[U],[D],[le],[g]
    hu,hd,he,gg=[],[],[],[]
    for k in range(n):
        A=sum((us[j]*adj(us[k-j]) for j in range(k+1)),acb_mat(3,3))
        B=sum((ds[j]*adj(ds[k-j]) for j in range(k+1)),acb_mat(3,3))
        L2=[sum(es[j][i]*es[k-j][i] for j in range(k+1)) for i in N]
        G2=[sum(gs[j][i]*gs[k-j][i] for j in range(k+1)) for i in N];gg.append(G2)
        T=3*(A.trace().real+B.trace().real)+sum(L2)
        delta=(A-B)*arb('1.5');g1,g2,g3=G2
        c=T-arb('2.25')*g2
        hu.append(delta+(c-arb('.85')*g1-8*g3)*I)
        hd.append(-delta+(c-arb('.25')*g1-8*g3)*I)
        he.append([c-arb('2.25')*g1+arb('1.5')*v for v in L2])
        den=k+1
        us.append(sum((hu[j]*us[k-j] for j in range(den)),acb_mat(3,3))/den)
        ds.append(sum((hd[j]*ds[k-j] for j in range(den)),acb_mat(3,3))/den)
        es.append([sum(he[j][i]*es[k-j][i] for j in range(den))/den for i in N])
        gs.append([b*sum(gg[j][i]*gs[k-j][i] for j in range(den))/den for i,b in enumerate([arb('4.1'),-arb(19)/6,arb(-7)])])
    return list(zip(us,ds,es,gs))

def add(x,y,h):
    return (x[0]+h*y[0],x[1]+h*y[1],[a+h*b for a,b in zip(x[2],y[2])],[a+h*b for a,b in zip(x[3],y[3])])
def scalars(x):
    return [w for a in x[:2] for z in a.entries() for w in [z.real,z.imag]]+x[2]+x[3]
def step(x,h,degree):
    pad=arb(0,arb('.05'))
    tube=tuple(acb_mat([[a[i,j]+acb(pad,pad) for j in N]for i in N]) for a in x[:2])+tuple([q+pad for q in v] for v in x[2:])
    # Picard inclusion into this tube for every point on the step.
    U,D,_,g=tube
    # Off-diagonal interval inflation cancels poorly for the down sector.
    trace_delta=sum(abs(z)**2 for z in U.entries())-sum(abs(z)**2 for z in D.entries())
    slope=6*(trace_delta-arb(3)/5*g[0]**2)/(16*arb.pi()**2)
    assert slope>0, slope
    global least_slope,greatest_slope
    least_slope=min(least_slope,slope.lower())
    greatest_slope=max(greatest_slope,slope.upper())
    coeff=coefficients(tube,degree)
    reachable=add(x,coeff[1],arb(0).union(h))
    assert all(b.contains(a) for a,b in zip(scalars(reachable),scalars(tube)))
    # Taylor's theorem: the last coefficient may be evaluated anywhere in the tube.
    poly=coefficients(x,degree-1)
    bound=coeff[degree]
    for j in range(degree-1,-1,-1):bound=add(poly[j],bound,h)
    return bound
def observables(x):
    ws=[];ys=[]
    for Y in x[:2]:
        A=Y*adj(Y)
        e1=A.trace().real
        e2=sum(abs(Y[i,k]*Y[j,l]-Y[i,l]*Y[j,k])**2 for i,j in PAIR for k,l in PAIR)
        e3=abs(Y.det())**2
        def char(q):return ((q-e1)*q+e2)*q-e3
        bounds=[arb(0),(e3/e2*e2/e1).sqrt(),(e2/e1*e1).sqrt(),2*e1]
        W=acb_mat(3,3)
        for idx,sgn in enumerate((1,-1,1)):
            lo,hi=bounds[idx:idx+2];assert sgn*char(lo)<0<sgn*char(hi)
            def edge(low):
                a,b=lo,hi
                for _ in range(170):
                    m=(a+b)/2;v=sgn*char(m)
                    if (v.upper() if low else v.lower())<0:a=m
                    else:b=m
                return a if low else b
            lam=edge(True).union(edge(False));ys.append(lam.sqrt())
            T=A-lam*I
            for i in N:
                minor=acb_mat([[T[a,b] for b in N if b!=i]for a in N if a!=idx])
                W[i,idx]=(-1)**(i+idx)*minor.det()
            norm=sum(abs(W[i,idx])**2 for i in N).sqrt()
            assert norm>0
            for i in N:W[i,idx]/=norm
        ws.append(W)
    V=adj(ws[0])*ws[1]
    s13=abs(V[0,2]);c13=(1-s13**2).sqrt();s12=abs(V[0,1])/c13;s23=abs(V[1,2])/c13
    z=V[0,1]*V[1,2]*(V[0,2]*V[1,1]).conjugate()/(s12*s23*s13*c13**2)+s12*s23*s13
    return ys+[s12.asin(),s23.asin(),s13.asin(),z.arg()]
center=[arb(row.split()[0]) for row in table]
u,d,V=input_data(center)
x=(fixed(u),acb_mat(V)*fixed(d),list(map(arb,['.0000028227','.00059465','.010101'])),list(map(arb,['.467453','.63811','1.0583'])))
least_slope,greatest_slope=arb(10),arb(0)
prev=1
for col,scale in enumerate([1,3,10,100]):
    if scale!=prev:
        h=(arb(scale)/prev).log()/(16*arb.pi()**2*32)
        for _ in range(32): x=step(x,h,14)
    obs=observables(x)
    pulls=[(v-arb(row.split()[2*col]))/arb(row.split()[2*col+1]) for v,row in zip(obs,table)]
    assert all(abs(p)<arb('.221') for p in pulls)
    print(scale,'maximum marginal half-widths',max(abs(p).upper() for p in pulls).str(12),'largest pull enclosure radius',max(p.rad() for p in pulls).str(7),flush=True)
    ratio=abs(x[0].det()/x[1].det())**2
    print("detA/detB",scale,ratio.str(13),flush=True)
    prev=scale
print("uniform slope interval",least_slope.str(10),greatest_slope.str(10))
