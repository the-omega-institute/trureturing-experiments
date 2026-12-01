"""Optimal inverse-square acceptance for a single xi clock and its high-scale limit."""
from flint import acb, arb, arb_series, ctx


def xi(series):
    return (series * (series-1)/2 * (-series*arb.pi().log()/2).exp()
            * (series/2).gamma() * series.zeta())


def certify():
    ctx.prec, ctx.cap = 128, 3
    center = arb_series([arb(1)/2, 1], prec=3)
    expansion = xi(center)
    mass = expansion[2]/expansion[0]

    def reference_moment(scale):
        value = xi(center+scale)
        return 1-value[1]/(2*scale*mass*value[0])

    target = reference_moment(1)
    left, right = arb(".01"), arb(".2")
    def residual(y):
        return 1-y.atan()/y-target
    assert residual(left) < 0 < residual(right)
    for _ in range(80):
        mid = (left+right)/2
        if residual(mid)<0:
            left = mid
        else:
            assert residual(mid)>0
            right = mid
    edge = left.union(right)
    leading = edge/(2*arb.pi()*mass)
    print("limiting inverse radius and leading throughput",edge.str(16),leading.str(16))
    scales = [2, 10, 30, 100, 1000]
    # Each state is the surviving mass and its excess first deficit above target.
    tails = {scale:(arb(1), reference_moment(scale)-target) for scale in scales}
    assert all(excess>0 for _,excess in tails.values())
    index = 1
    while tails:
        for z in acb.zeta_zeros(index,256):
            weight = 1/(mass*z.imag**2)
            for scale in list(tails):
                survival, excess = tails[scale]
                deficit = scale**2/(z.imag**2+scale**2)
                survival -= weight
                excess -= weight*(deficit-target)
                if excess>0:
                    tails[scale] = survival, excess
                    continue
                assert excess<0 and deficit>target
                retained = -excess/(deficit-target)
                assert 0<retained<weight
                optimum = survival+retained
                assert 0<optimum<1
                print("scale, boundary label, boundary acceptance, optimum",scale,index,
                      (retained/weight).str(15),optimum.str(15))
                del tails[scale]
            index += 1
        assert index<32768


if __name__ == "__main__":
    certify()
