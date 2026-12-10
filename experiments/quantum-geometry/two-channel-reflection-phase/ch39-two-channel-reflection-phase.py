"""Replay constant reflection twists and a varying-phase reflected packet."""

from cmath import exp
from math import log, pi, sin, sqrt


def integrate(function, lower, upper, cells):
    step = (upper-lower)/cells
    return step*sum(function(lower+(i+.5)*step) for i in range(cells))


def constant_twists():
    theta = .7
    for power in (1, 3, 5):
        epsilon = exp(-2*pi*power).real
        assert abs(exp(1j*(theta+0*log(epsilon)))-exp(1j*theta)) < 1e-12
    for target in (.2, 2.4):
        for n in (1, 2, 3):
            epsilon = exp(theta-target-2*pi*n).real
            # Gamma=-1 for gamma+=(1), gamma-=(2).
            effective = theta-log(epsilon)
            assert abs(exp(1j*effective)-exp(1j*target)) < 1e-12
    print("equal shifts cancel and unequal shifts attain both selected twists")


def reflected_packet():
    a, b, end = .1, .2, .4
    cells = 20000
    def packet(r):
        return sin(pi*(r-a)/(b-a))**2
    def primitive(x):
        return x*(log(x)-1)
    norm2 = integrate(lambda r: packet(r)**2, a,b,cells)
    errors = []
    for k in (16,64,256,512):
        epsilon = exp(-k).real
        # Incoming label r hits epsilon at r-epsilon and exits
        # in the positive channel at end-r+2epsilon.
        def amplitude(r):
            x = end-r+2*epsilon
            phase = (r-epsilon)*log(epsilon)+primitive(x)-primitive(epsilon)
            return exp(1j*phase)*packet(r)
        actual_norm2 = integrate(lambda r: abs(amplitude(r))**2,a,b,cells)
        assert abs(actual_norm2-norm2)<1e-12
        # A fixed unit-norm-independent smooth test in outgoing coordinate.
        overlap = integrate(lambda r: amplitude(r)*sin(pi*(end-r+2*epsilon)),
                            a,b,cells)
        errors.append(abs(overlap))
        print(f"log(1/epsilon)={k}: norm²={actual_norm2:.9g} overlap={abs(overlap):.9g}")
    assert errors[-1]<errors[0]*.02
    assert errors[-1]<1e-4
    print("norm preserved and representative fixed-test pairing decays")


if __name__=="__main__":
    constant_twists()
    reflected_packet()
