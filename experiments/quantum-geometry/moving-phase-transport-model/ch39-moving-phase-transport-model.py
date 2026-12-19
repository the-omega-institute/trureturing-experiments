"""Replay the logarithmic dynamic twist and moving-phase norm scaling."""

from cmath import exp
from math import cos, floor, log, pi, sin


def packet(x):
    return sin(pi*x)**2


def translated(x, shift, phase, lower=0.):
    length=1-lower
    wraps=floor((x-shift-lower)/length)
    sample=x-shift-wraps*length
    return exp(1j*wraps*phase)*packet(sample)


def midpoint(f,lower,upper,steps):
    step=(upper-lower)/steps
    return step*sum(f(lower+(i+.5)*step) for i in range(steps))


def cutoff_twists():
    theta=.7
    shift=.36
    for phase in (.2,2.4):
        errors=[]
        for n in (1,2,3):
            epsilon=exp(theta-phase-2*pi*n).real
            effective=theta-log(epsilon)
            assert abs(exp(1j*effective)-exp(1j*phase))<1e-12
            def error(x):
                if x<epsilon:
                    finite=packet(x)
                else:
                    finite=translated(x,shift,effective,epsilon)
                return abs(finite-translated(x,shift,phase))**2
            errors.append(midpoint(error,0.,1.,20000))
        assert errors[-1]<errors[0] and errors[-1]<1e-8
        print(f"target phase={phase:g}: translation squared errors {errors}")
    difference=midpoint(lambda x:abs(translated(x,shift,.2)-
                                          translated(x,shift,2.4))**2,0.,1.,20000)
    assert difference>.05
    print(f"distinct limiting twists: squared difference {difference:.8g}")


def phase_norm():
    for h in (1/32,1/128,1/512,1/2048):
        # The rescaled integral equals the squared norm divided by |h|.
        # The omitted remainder beyond 400 is between zero and 4/400.
        integrand=lambda r:4*sin(r/2)**2/r**2
        value=midpoint(integrand,h,400.,100000)
        assert abs(value-pi)<.05
        print(f"h={h:.7g}: rescaled mass {value:.8g}, asymptotic pi")


if __name__=='__main__':
    cutoff_twists()
    phase_norm()
