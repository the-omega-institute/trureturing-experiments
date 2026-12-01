"""Certify the limiting budget of a finite radial Bernoulli detector."""
from flint import arb, arb_mat, arb_series, ctx


def certify():
    ctx.prec,ctx.cap=160,3
    s=arb_series([arb(1)/2,1],prec=3)
    def xi(x):
        return x*(x-1)/2*(-x*arb.pi().log()/2).exp()*(x/2).gamma()*x.zeta()
    z=xi(s)
    mass=z[2]/z[0]
    def target(j):
        v=xi(s+j)
        return 1-v[1]/(2*j*mass*v[0])
    t=target(1)
    v=4*t-target(2)
    half=arb(1)/2
    assert half/312<t<half/311

    def transformed(x):
        return 12*x*x/(1+3*x)

    def row(m,k):
        a=k+half
        x=a/m
        moment=a*(a+1)/(m*(m+1))
        partial=arb(0)
        for j in range(12):
            previous=partial
            partial+=12*(-3)**j*moment
            moment*=(a+2+j)/(m+2+j)
        return x,partial.union(previous)
    m=556
    x0,g0=row(m,0)
    x1,g1=row(m,1)
    slope=(g1-g0)/(x1-x0)
    def line(x):
        return g0+slope*(x-x0)
    assert line(t)>v
    x2,g2=row(m,2)
    assert g2>line(x2)
    for k in range(3,m+1):
        x=(k+half)/m if k<m else arb(1)
        assert transformed(x)>line(x)
    print("556 separating gap", (line(t)-v).str(15))
    cols=[[1,*row(557,k)] for k in range(3)]
    w=arb_mat(cols).transpose().solve(arb_mat([[1],[t],[v]])).entries()
    assert all(p>0 for p in w)
    print("557 limiting posterior mixture at counts 0,1,2", [p.str(15) for p in w])


if __name__ == "__main__":
    certify()
