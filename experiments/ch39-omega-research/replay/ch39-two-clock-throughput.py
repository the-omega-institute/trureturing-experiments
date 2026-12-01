"""Two exact radial times under optimal selection from the inverse-square prior."""
from flint import acb, arb, arb_mat, arb_series, ctx


def certify():
    ctx.prec, ctx.cap = 128, 3

    def xi(s):
        return s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()

    s=arb_series([arb(1)/2,1],prec=3)
    z=xi(s)
    mass=z[2]/z[0]

    def moment(a):
        v=xi(s+a)
        return 1-v[1]/(2*a*mass*v[0])

    t1,t2=moment(1),moment(2)
    def residual(y):
        return y.atan()/(1-t1)-(2*y).atan()/(2*(1-t2))
    left,right=arb(".03"),arb(".1")
    assert residual(left)<0<residual(right)
    for _ in range(80):
        mid=(left+right)/2
        if residual(mid)<0:
            left=mid
        else:
            assert residual(mid)>0
            right=mid
    edge=left.union(right)
    total=edge.atan()/(1-t1)
    reserve=total-edge
    assert reserve>0
    print("inverse radius, escaped mass, coefficient",edge.str(16), reserve.str(16),
          (total/(2*arb.pi()*mass)).str(16))
    assert 1/(1+edge**2) - (1-t1)/(1-t2)/(1+4*edge**2)>0
    a_ref,b_ref=1-t1,1-t2
    limiting=arb_mat([[a_ref,b_ref],
        [1/(1+edge**2),1/(1+4*edge**2)]]).solve(arb_mat([[-1],[0]])).entries()
    assert -sum(limiting)>0 and limiting[0]*4+limiting[1]>0
    first=acb.zeta_zero(1).imag
    first_weight=1/(mass*first**2)
    def features(a,h):
        return a*a/(a*a+h*h)-t1,4*a*a/(4*a*a+h*h)-t2
    for a in (2,10,30,100,1000):
        u,v=features(a,first)
        tail=1-first_weight
        # Address only the first label separately. All remaining labels start selected.
        e1=moment(a)-t1-first_weight*u
        e2=moment(2*a)-t2-first_weight*v
        excess=u*e2-v*e1
        assert excess>0
        i=2
        done=False
        while not done:
            for z in acb.zeta_zeros(i,256):
                h=z.imag
                w=1/(mass*h*h)
                x,y=features(a,h)
                q=u*y-v*x
                tail-=w
                e1-=w*x
                excess-=w*q
                if excess>0:
                    i+=1
                    continue
                assert excess<0 and q>0
                boundary_mass=-excess/q
                first_mass=-(e1+boundary_mass*x)/u
                assert 0<first_mass<first_weight and 0<boundary_mass<w
                lam=arb_mat([[u,v],[x,y]]).solve(arb_mat([[-1],[-1]])).entries()
                assert 1-lam[0]*t1-lam[1]*t2>0
                print("A, edge label, first pass rate, edge pass rate, optimum",a,i,
                      (first_mass/first_weight).str(14),(boundary_mass/w).str(14),
                      (tail+first_mass+boundary_mass).str(16))
                done=True
                break
            assert i<40000


if __name__ == "__main__":
    certify()
