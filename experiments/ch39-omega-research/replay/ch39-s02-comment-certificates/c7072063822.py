from itertools import combinations
from flint import arb,acb,acb_mat,ctx
ctx.prec=256
def cosine(s):
    return (-s*s+2*s+3-3/(s+1))/2

def invert(x):
    l,r=arb('3.084'),arb('3.103')
    assert cosine(r)<x<cosine(l)
    for _ in range(640):
        m=(l+r)/2
        if cosine(m)>x:l=m
        elif cosine(m)<x:r=m
        else:break
    return l.union(r)
def gaplist(n):
    x=acb(0,acb.zeta_zero(n).imag*(arb(3)/2).log()).exp().real
    s=invert(x);r=(-1+(25+16*x).sqrt())/2
    d=((1-s)**2+8*x/s).sqrt()
    vals=sorted([arb(-1),r,-1-r,s,(1-s+d)/2,(1-s-d)/2],key=float)
    return sorted([b-a for a,b in combinations(vals,2)],key=float)
def system(G,x):
    a=x[:8];w=x[8:]
    C=[[((g*t).cos()) for t in a]for g in G]+[[arb(1)]*8]
    D=[[-g*(g*t).sin()*v for t,v in zip(a,w)]for g in G]+[[arb(0)]*8]
    F=acb_mat([[sum(row[i]*w[i] for i in range(8))-int(j==15)] for j,row in enumerate(C)])
    return F,acb_mat([a+b for a,b in zip(D,C)])
def prove(n,guess):
    G=gaplist(n)
    x=list(map(arb,guess))
    for j in range(4):
        f,J=system(G,x)
        step=J.solve(f)
        x=[(a-b.real).mid() for a,b in zip(x,step.entries())]
    R=arb('1e-42');box=[v+arb(0,R) for v in x]
    f,J=system(G,x)
    Jinv=J.inv()
    Y=acb_mat([[Jinv[i,j].real.mid() for j in range(16)]for i in range(16)])
    _,Jbox=system(G,box)
    I=acb_mat([[int(i==j) for j in range(16)]for i in range(16)])
    M=I-Y*Jbox;err=Y*f
    L=max(sum(abs(M[i,j]) for j in range(16)).upper() for i in range(16))
    assert L<1 and max(abs(q).upper() for q in err.entries())+L*R<R
    a,w=box[:8],box[8:]
    assert a[0]>0 and all(a[i]<a[i+1] for i in range(7)) and min(w)>0
    A=acb_mat([[(g*t).cos() for t in a]for g in G]+[[1]*8])
    S=acb_mat([[(g*t).sin() for t in a]for g in G])
    assert abs((A.transpose()*A).det())>0 and abs((S.transpose()*S).det())>0
    # Solve q(a_i)=q'(a_i)=0 for the first seven support points; q(a_8)=0
    # follows from the primal moments and w_8>0.
    rows=[[(g*t).cos() for g in G]for t in a[:7]]+[[-g*(g*t).sin() for g in G]for t in a[:7]]
    rows.append([1]+[0]*14)
    C=acb_mat(rows).solve(acb_mat([[0]]*14+[[1]]))
    c=[v.real for v in C.entries()]
    if sum(c)<0:c=[-v for v in c]
    def val(t,k):
        if k==0:return sum(v*(g*t).cos() for v,g in zip(c,G))
        if k==1:return -sum(v*g*(g*t).sin() for v,g in zip(c,G))
        return -sum(v*g*g*(g*t).cos() for v,g in zip(c,G))
    bound2=sum(abs(v)*g*g for v,g in zip(c,G))
    bound3=sum(abs(v)*g**3 for v,g in zip(c,G))
    # Exact positive curvature in neighborhoods of the seven interior minima,
    # and negative slope at the right endpoint.
    cut=[];domains=[];left=arb(0)
    for i,t in enumerate(a):
        r=arb('.012')
        while True:
            lo=(t.lower()-r).mid();hi=(t.upper()+r).mid()
            if (val(t,2)-bound3*2*r>0 if i<7 else val(t,1)+bound2*2*r<0):break
            r/=2
            assert r>arb('1e-10')
        assert left<lo
        domains.append((left,lo))
        left=hi
        cut.append(r)
    leaves=0
    while domains:
        l,r=domains.pop()
        m=(l+r)/2;h=(r-l)/2
        if val(m,0)-abs(val(m,1))*h-bound2*h*h/2>0:
            leaves+=1
        else:
            assert h>arb('1e-11')
            domains.extend([(l,m),(m,r)])
    print(n,"optimal full window",(2*a[-1]).str(32),"minimum merged weight",min(w).str(10),"positive cells",leaves,"contraction",L.str(4),flush=True)

for number,seed in {101: ['0.70521697823828022', '1.4948635109831188', '2.3832938319074661', '3.4400869995723329', '4.797984030266659', '5.878646020848743', '7.5194033796066018', '9.472868317928917', '0.21720169351605237', '0.12217280534040942', '0.14190713681668415', '0.18835720605472717', '0.12320396852034655', '0.097413573807917889', '0.08329462264651287', '0.026448993297349663'], 242: ['0.73547572995595245', '1.5406000783575198', '2.3963245950383771', '3.4283714163304779', '4.8192246222274093', '5.8768856168674448', '7.5412753815899274', '9.5026735442142787', '0.22394227227457558', '0.1162548155912109', '0.13029836752905052', '0.19316973348811498', '0.12278066003822848', '0.099349062974025709', '0.086640518931174429', '0.027564569173619328']}.items():
    prove(number,seed)
