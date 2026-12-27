from math import prod
from flint import arb, acb, arb_mat, arb_series, arb_poly, ctx
import json
from pathlib import Path


def moments(tick_count):
    def xi(s):
        t=arb_series([s,1],prec=3)
        return t*(t-1)/2*(-t*arb.pi().log()/2).exp()*(t/2).gamma()*t.zeta()
    center=xi(arb(1)/2)
    ref=[arb(1)]
    for j in range(1,tick_count+1):
        x=xi(arb(1)/2+j)
        ref.append(x[1]*center[0]/(2*j*x[0]*center[2]))
    z=arb_poly([0,1])
    ticks=range(1,tick_count+1)
    basis=[prod(z+k*k for k in ticks)]+[z*prod(z+k*k for k in ticks if k!=j) for j in ticks]
    mom=arb_mat([[f[k] for k in range(tick_count+1)] for f in basis]).solve(arb_mat([[v] for v in ref]))
    return [mom[k,0] for k in range(tick_count+1)],ref


def run(prec,ids):
    ctx.cap,ctx.prec,ctx.threads=3,prec,1
    M,T=moments(3)
    nodes=[acb.zeta_zero(i).imag**2 for i in ids]
    a,p,q=nodes
    c=arb_mat([[M[0],M[1]],[M[1],M[2]]]).solve(arb_mat([[-M[2]],[-M[3]]]))
    d=(c[1,0]**2-4*c[0,0]).sqrt()
    h,k=(-c[1,0]-d)/2,(-c[1,0]+d)/2
    gauss=[(k*M[0]-M[1])/(k-h),(M[1]-h*M[0])/(k-h)]
    assert all(w>0 for w in gauss)
    assert all((sum(w*z**j for w,z in zip(gauss,[h,k]))-M[j]).contains(0) for j in range(4))
    s0=(a/h)
    assert p < k*s0 < q
    G=arb_poly([-a*p*q*M[0],(a*p+a*q+p*q)*M[1],-(a+p+q)*M[2],M[3]])
    # Calculate in u=s/s0-1 for stable sign and monotonicity checks.
    g=G(arb_poly([s0,s0]))
    assert g[0]<0
    upper=arb(1)/4096
    while g(upper)<0: upper*=2
    assert g(upper)>0 and g.derivative()(arb(0).union(upper))>0
    lo,hi=arb(0),upper
    for _ in range(95):
        mid=(lo+hi)/2
        if g(mid)>0: hi=mid
        else:
            assert g(mid)<0
            lo=mid
    s=s0*(1+lo.union(hi))
    assert G(s).contains(0)
    w=[]
    for i,v in enumerate(nodes):
        f,j=[z for l,z in enumerate(nodes) if l!=i]
        weight=(s*s*M[2]-(f+j)*s*M[1]+f*j*M[0])/((v-f)*(v-j))
        w.append(weight*prod(v/s+t*t for t in (1,2,3)))
    assert all(v>0 for v in w)
    assert (sum(w)-1).contains(0)
    for j in (1,2,3):
        assert (sum(wi*v/(v+j*j*s) for wi,v in zip(w,nodes))-T[j]).contains(0)
    print('precision',prec,'sites',ids,'continuous lower scale',s0.sqrt().str(20),
          'discrete minimum',s.sqrt().str(20),'increase',(s.sqrt()-s0.sqrt()).str(16))
    print('positive clock masses',[v.str(16) for v in w])
    print('next tick F4',sum(wi*v/(v+16*s) for wi,v in zip(w,nodes)).str(18))
    return [s.sqrt(),*w]


def main():
    evidence=json.loads(Path('scan.json').read_text())
    hits=list(map(int,evidence['hits']))
    ids=(8359,max(n for n in hits if n<=33406),min(n for n in hits if n>=33407))
    ordered=sorted(evidence['counts'])
    assert all(l[0]+l[1]==r[0] for l,r in zip(ordered,ordered[1:]))
    assert ordered[0][0]<=ids[1] and ids[2]<ordered[-1][0]+ordered[-1][1]
    print('examined',sum(v[2] for v in ordered),'indices from',ordered[0][0],'through',ordered[-1][0]+ordered[-1][1]-1,
          'three-mode candidates',sum(v[3] for v in ordered),'full solves',sum(v[4] for v in ordered))
    a,b=run(192,ids),run(256,ids)
    assert all(x.overlaps(y) for x,y in zip(a,b))


if __name__=='__main__': main()
