"""One radial-period visibility for reciprocal, white-noise classical feedback."""
from cmath import exp as cexp, phase
from math import cos, exp, pi, sqrt

from sudden_ramsey import ROOTS, shell_scale


def displace(z, angle, displacement):
    return z+displacement, angle+(displacement*z.conjugate()).imag


def evolve(z, angle, t, g):
    # H = N+g(a+a†) = D(-g) N D(g)-g².
    z, angle = displace(z, angle, g)
    z, angle = displace(z*cexp(-1j*t), angle+g*g*t, -g)
    return z, angle


def clock_amplitude(g, kick_time, kick):
    endpoints = []
    for coupling in (0, g):
        z, angle = evolve(0j, 0, kick_time, coupling)
        z, angle = displace(z, angle, -1j*kick/sqrt(2))
        endpoints.append(evolve(z, angle, 2*pi-kick_time, coupling))
    (z0, a0), (z1, a1) = endpoints
    return cexp(1j*(a1-a0) - (abs(z0)**2+abs(z1)**2)/2 + z0.conjugate()*z1)


def replay(g, rates, steps=2000):
    # Integrate independent momentum impulses; the unitary phases come from
    # oscillator evolution, not from substituting the analytic response kernel.
    attenuation = 0.0
    heating = 0.0
    dt = 2*pi/steps
    for j in range(steps):
        t = (j+0.5)*dt
        clean = clock_amplitude(g, t, 0)
        kicked = clock_amplitude(g, t, 0.25)
        response = phase(kicked/clean) / 0.25
        assert abs(abs(clean)-1) < 1e-12
        assert abs(abs(response)-sqrt(2)*g*(1-cos(2*pi-t))) < 1e-11
        clock, radius = rates(t)
        assert clock*radius >= 2*g*g*(1-1e-14)
        attenuation += dt*(clock+response**2*radius)/2
        heating += dt*radius/2
    return exp(-attenuation), heating


def main():
    spring, _, frequency = shell_scale(ROOTS[3])
    g2 = (1e-22)**2/(2*1e-19*spring*frequency)
    kappa2 = 2*g2
    constant, cost = replay(sqrt(g2), lambda t: (kappa2*sqrt(1.5), sqrt(2/3)))
    limit = exp(-2*pi*kappa2)
    assert abs(constant - exp(-kappa2*pi*sqrt(6))) < 1e-12
    print(f'Constant optimal rates: visibility {constant:.9f}, added quanta {cost:.4f}')
    print(f'Time-dependent upper limit: {limit:.9f}')
    for floor in (0.2, 0.05, 0.01):
        def rates(t):
            response = max(1-cos(2*pi-t), floor)
            return kappa2*response, 1/response
        visible, added = replay(sqrt(g2), rates)
        assert constant < visible < limit
        print(f'Floor {floor:.2f}: visibility {visible:.9f}, added quanta {added:.4f}')


if __name__ == '__main__':
    main()
