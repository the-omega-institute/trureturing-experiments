"""Conditional 1 TeV example. Run with Python 3 and python-flint."""
from flint import acb, arb, ctx
ctx.prec=200
A=arb(8)/(9*48**2)
eu=(arb(5)/12**3+arb(1)/12**4)/6
ed=(arb(1)/12+arb(26)/12**2)/27
vis=arb(15)/16
def interval_root(F,lo,hi):
    assert F(lo)<0<F(hi)
    def side(lower):
        a,b=lo,hi
        for _ in range(145):
            m=(a+b)/2
            z=F(m)
            if (z.upper() if lower else z.lower())<0: a=m
            else:b=m
        return a if lower else b
    return side(True).union(side(False))
def sector(p,q,xi,eps,heavy):
    a=A*(1-xi); x=q*(1-xi); y=p*(1+xi)
    g=a*(1-eps)*(1-xi**2)/2
    tr=a+x+y
    b=x*y+a*(p*(1+xi)**2+q*(1-xi)**2+eps*(1-xi*xi))/2
    det=eps*a*x*y
    def char(z):return z*(b+z*(z-tr))-det
    L=interval_root(char,arb(0),arb('.000001'))
    E=interval_root(lambda z:-char(z),arb('.000001'),arb('.01'))
    gap=interval_root(lambda z:z*(y+z-a-g*q/(y+z-x))-g*p,arb(0),arb('.1'))
    H=y+gap
    assert 0<L<x<E<y<H or (0<L<x<E<y and gap>0)
    out=[]
    for lam,dy in [(L,L-y),(E,E-y),(H,gap)]:
        v=[arb(1),(g*p).sqrt()/dy,(g*q).sqrt()/(lam-x)]
        norm=sum(z*z for z in v).sqrt()
        out.append([z/norm for z in v])
    return [heavy*(lam/H).sqrt() for lam in (L,E)],out
def observables(alpha,D,r):
    c2=alpha.cos();c3=(alpha+D).cos()
    assert c3>c2
    c5=c2+r*(c3-c2)
    assert -1<c5<1
    s=1-r+r*r;t=(1+r)*(2-r)*(1-2*r)/(2*s*s.sqrt())
    q=27*r**2*(1-r)**2/(8*s**3*(1+t))
    p=1-q
    m1,U=sector(p,q,-vis*c2,eu,arb('.8616'))
    m2,W=sector(p,q,-vis*c3,ed,arb('.01401'))
    phase=acb(0,2*D).exp()
    def entry(i,j):
        u,w=U[i],W[j]
        return u[0]*w[0]*phase+u[1]*w[1]+u[2]*w[2]
    us,cb,ub,cs=entry(0,1),entry(1,2),entry(0,2),entry(1,1)
    s13=abs(ub);c13=(1-s13*s13).sqrt()
    s12,s23=abs(us)/c13,abs(cb)/c13
    quartet=us*cb*(ub*cs).conjugate()
    delta=(quartet/(s12*s23*s13*c13*c13)+s12*s23*s13).arg()
    return m1+m2+[s12.asin(),s23.asin(),s13.asin(),delta],quartet.imag,c3-c2,c5
centers=list(map(arb,['.00000615','.00311','.0000135','.000268','.22704','.04275','.00377','1.139']))
widths=list(map(arb,['.00000014','.00005','.0000002','.000003','.00082','.00042','.00008','.023']))
def test(alpha,D,r):
    out,J,g,c5=observables(alpha,D,r)
    ratio=[abs(value-mean)/width for value,mean,width in zip(out,centers,widths)]
    assert all(z<1 for z in ratio) and J>0
    return out,J,g,c5,ratio

from flint import arb_series

lo,hi=arb('6538116079.080585'),arb('6538116079.081643')
def hardy(h):return arb_series([h],1).riemann_siegel_z()[0]
ctx.prec=190;ctx.cap=1
fl,fr=hardy(lo),hardy(hi)
assert fl*fr<0
print('Hardy signs',fl.str(12),fr.str(12),flush=True)
a,b=lo,hi
for _ in range(43):
    m=(a+b)/2;z=hardy(m)
    if not (z>0 or z<0):break
    if (z>0)==(fl>0):a=m
    else:b=m
h=a.union(b);theta=[h*arb(p).log() for p in (2,3,5)]
c=[x.cos() for x in theta];r=(c[2]-c[0])/(c[1]-c[0])
out,J,g,c5,ratios=test(theta[0],theta[1]-theta[0],r)
print('certified ordinate',h.str(28),'r',r.str(17),flush=True)
print('outputs',*[x.str(19) for x in out+[J]],flush=True)
print('largest marginal displacement',max(z.upper() for z in ratios).str(13),flush=True)
n0,n1=lo.zeta_nzeros(),hi.zeta_nzeros()
assert n0.is_exact() and n1.is_exact() and n1-n0==1
print('exact positive-ordinate index',n1.unique_fmpz(),flush=True)

point=list(map(arb,['3.06689281','3.95042193','-.00130941689']))
radii=list(map(arb,['1e-5','1e-5','1e-8']))
box=[z+arb(0,w) for z,w in zip(point,radii)]
values,J,g,c5,frac=test(*box)
bound=16*radii[0]*radii[1]*radii[2]*g/(2*arb.pi())**3
assert bound>arb('1.12e-19')
assert max(z.upper() for z in frac)<arb('.96')
print('phase-volume bound',bound.lower().str(14))
