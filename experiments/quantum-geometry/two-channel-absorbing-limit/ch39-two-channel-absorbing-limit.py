"""Replay wrapped reflection phases and absorbing transport limit."""

from cmath import exp
from math import floor, log, pi, sin


def primitive(x, epsilon):
    length=1-epsilon
    periods=floor(x/2)
    rest=min(x-2*periods,1)
    def pl(z):
        return z*(log(z)-1)
    if epsilon==0:
        core=rest*(log(rest)-1) if rest else 0.
        return -periods+core
    cycle=(pl(1)-pl(epsilon))/length
    return periods*cycle+(pl(epsilon+length*rest)-pl(epsilon))/length


def integral(f,a,b,cells):
    step=(b-a)/cells
    return step*sum(f(a+(i+.5)*step) for i in range(cells))


def packet(r):
    return sin(pi*r/2)**2 if 0<=r<=2 else 0.


def pairing(delta,source_time,epsilon):
    length=1-epsilon
    theta=.7
    def integrand(r):
        distance=r+delta/length
        wraps=floor(distance/2)
        out=distance-2*wraps
        phase=length*(primitive(distance,epsilon)-primitive(r,epsilon))
        if wraps:
            phase+=wraps*theta+(wraps*source_time+length*wraps*(wraps+1)-wraps*length*r)*log(epsilon)
        return packet(out)*packet(r)*exp(1j*phase)
    # Split at the finitely many wrap boundaries to resolve the integrands.
    edges=[0.]+[x for n in range(20) if 0<(x:=2*n-delta/length)<2]+[2.]
    return sum(integral(integrand,a,b,30000) for a,b in zip(edges,edges[1:]))


def limit(delta):
    if delta>=2:
        return 0j
    return integral(lambda r: packet(r+delta)*packet(r)*
                    exp(1j*(primitive(r+delta,0)-primitive(r,0))),0.,2-delta,30000)


def main():
    for delta in (.6,1.8,2.4,4.3):
        target=limit(delta)
        errors=[]
        for k in (16,64,256,512):
            value=pairing(delta,.2,exp(-k).real)
            errors.append(abs(value-target))
        assert errors[-1]<.01 and errors[-1]<errors[0]
        edge=max(0.,2-delta)
        # Antiderivative of sin(pi*r/2)^4. Verify the two separately
        # integrated masses against the analytic survival/defect identity.
        survives=3*edge/8-sin(pi*edge)/(2*pi)+sin(2*pi*edge)/(16*pi)
        lost=.75-survives
        assert abs(integral(lambda r:packet(r)**2,0.,edge,30000)-survives)<1e-9
        assert abs(integral(lambda r:packet(r)**2,edge,2.,30000)-lost)<1e-9
        print(f"delta={delta:g}: weak-error={errors[-1]:.7g}, exact-hit mass≈{lost:.7g}")
    print("wrapped-path cancellation and surviving norm checks passed")


if __name__=="__main__":
    main()
