"""Direct mass/CKM evaluation for three prime phases and 12 directed arcs."""
from flint import acb,arb,arb_series,ctx

ctx.prec=240


def sector(p,q,xi):
    deficit=arb(1)/144
    a=(1-xi)/48**2
    y=p*(1+xi)
    x=q*(1-xi)
    k2=a*(1-deficit)*(1-xi**2)/2
    def char(z):
        return (z-a)*(z-y)*(z-x)-k2*(p*(z-x)+q*(z-y))
    assert 0<x<y
    eigenvalues=[]
    eigenvectors=[]
    bounds=[arb(0),x,y,a+x+y]
    for i in range(3):
        left,right=bounds[i:i+2]
        direction=(-1)**i
        assert direction*char(left)<0<direction*char(right)
        for _ in range(152):
            mid=(left+right)/2
            F=direction*char(mid)
            if F<0:left=mid
            else:
                assert F>0
                right=mid
        lam=left.union(right)
        raw=[arb(1),(k2*p).sqrt()/(lam-y),(k2*q).sqrt()/(lam-x)]
        norm=sum(v*v for v in raw).sqrt()
        eigenvectors.append([v/norm for v in raw])
        eigenvalues.append(lam)
    L,E,H=eigenvalues
    return (E/H).sqrt(),(L/E).sqrt(),eigenvectors


def observables(c,angle):
    mean=sum(c)/3
    cen=[v-mean for v in c]
    length=sum(v*v for v in cen).sqrt()
    t=arb(6).sqrt()*sum((v/length)**3 for v in cen)
    p,q=(1+t)/2,(1-t)/2
    mu,fu,up=sector(p,q,-c[0])
    md,fd,down=sector(p,q,-c[1])
    phase=acb(0,angle).exp()
    def entry(i,j):
        u,v=up[i],down[j]
        return u[0]*v[0]*phase+u[1]*v[1]+u[2]*v[2]
    us,cb,ub,cs=entry(0,1),entry(1,2),entry(0,2),entry(1,1)
    s13=abs(ub);c13=(1-s13*s13).sqrt()
    s12,s23=abs(us)/c13,abs(cb)/c13
    quartet=us*cb*(ub*cs).conjugate()
    delta=(quartet/(s12*s23*s13*c13*c13)+s12*s23*s13).arg()
    return [mu,fu,md,fd,s12,s23,s13,delta],quartet.imag


boxes=[('.003','.010'),('.001','.010'),('.017','.021'),('.040','.060'),
       ('.220','.230'),('.038','.044'),('.0034','.0042'),('1.05','1.35')]
def verify(c,angle):
    values,J=observables(c,angle)
    for v,(lo,hi) in zip(values,boxes,strict=True):
        assert arb(lo)<v<arb(hi)
    return values,J


ctx.prec=110
ctx.cap=1
lo=arb('12989495.95788165');hi=arb('12989495.957931845')
Z=lambda v:arb_series([v],1).riemann_siegel_z()[0]
zl,zr=Z(lo),Z(hi)
print('root signs',zl.str(10),zr.str(10),flush=True)
assert zl*zr<0
n=lo.zeta_nzeros();m=hi.zeta_nzeros()
print('count',n,m,flush=True)
assert n.is_exact() and m.is_exact() and m-n==1
idx=int(m.unique_fmpz());print('index',idx,flush=True)
ctx.prec=240
height=acb.zeta_zero(idx).imag
assert lo<height<hi
angles=[height*arb(i).log() for i in (2,3,5)]
v,J=verify([z.cos() for z in angles],angles[1]-angles[0])
print('height',height.str(22),flush=True)
for arg in v+[J]:print(arg.str(18))
