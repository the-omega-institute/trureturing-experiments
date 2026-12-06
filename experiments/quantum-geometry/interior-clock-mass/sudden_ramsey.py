"""Ramsey coherence after a sudden clock mass step in a fixed shell well."""
from cmath import exp as cexp
from decimal import Decimal as D
from fractions import Fraction
from math import cos, pi, prod, sin, sqrt

from replay import ROOTS, adm, coefficients, decimal


def driven_amplitude(theta, coupling):
    """Remove the known fixed-radius clock phase and the common zero-point term."""
    return cexp(coupling**2 * (cos(theta) - 1 + 1j * (theta - sin(theta))))


def number_evolution(coupling, levels, steps, initial=None):
    """Compare the driven and freely evolving arms over one radial orbit."""
    if initial is None:
        initial = [1+0j] + [0j]*(levels-1)
    if len(initial) != levels or abs(sum(abs(z)**2 for z in initial) - 1) > 1e-10:
        raise ValueError("the initial radial vector must have unit norm on the specified levels")
    state = list(initial)
    link = [coupling*sqrt(n) for n in range(levels + 1)]
    step = 2*pi/steps
    samples = {}

    def velocity(v):
        padded = [0j] + v + [0j]
        return [-1j*(n*v[n] + link[n]*padded[n] + link[n+1]*padded[n+2])
                for n in range(levels)]

    for i in range(1, steps+1):
        a = velocity(state)
        b = velocity([v + step*x/2 for v, x in zip(state, a)])
        c = velocity([v + step*x/2 for v, x in zip(state, b)])
        d = velocity([v + step*x for v, x in zip(state, c)])
        state = [v + step*(a0 + 2*b0 + 2*c0 + d0)/6
                 for v, a0, b0, c0, d0 in zip(state, a, b, c, d)]
        if i % (steps//4) == 0:
            theta = i*step
            samples[i//(steps//4)] = sum(
                z.conjugate()*cexp(1j*n*theta)*state[n] for n, z in enumerate(initial)
            )
    assert abs(sum(abs(z)**2 for z in state)-1) < 1e-8
    return samples


def shell_scale(k):
    dx_dload, _, _ = coefficients(k)
    spring = float(-1/dx_dload)
    mass = 2/(1+float(k))
    inertia = mass*(4/(1-float(k)**2)**2)**2
    return spring, inertia, sqrt(spring/inertia)


def potential_residual(k, half_width, load):
    """Uniform bound on E(k+x,μ)−E(k,μ)−Cx²/2−μx for this well."""
    gaps = [k-other for other in ROOTS if other != k]
    slope = prod(gaps)
    # u(k+x) = slope*x*P(x), with P(x) = product(1+x/gap).
    poly = [Fraction(1)]
    for gap in gaps:
        shifted = [0] + [coefficient/gap for coefficient in poly]
        poly = [a+b for a, b in zip(poly+[0], shifted)]
    excess = sum(abs(a)*half_width**i for i, a in enumerate(poly) if i)
    u_bound = abs(slope)*half_width*(1+excess)
    assert 0 < k-half_width < k+half_width < 1
    assert 2/(1+k-half_width)+u_bound**2 < 2
    # R>2 and m<2 bound the quadratic-in-load remainder at each radius.
    return (k*slope**2*half_width**2*excess*(2+excess) + half_width*u_bound**2
            + u_bound**4/4 + load*u_bound**2/2 + 2*load**2)


def main():
    load, h = 1e-22, 1e-19
    spring, inertia, omega = shell_scale(ROOTS[3])
    width = sqrt(h/(2*inertia*omega))
    coupling = load*width/(h*omega)
    excursion = 2*load/spring
    span = excursion + 6*width
    window = Fraction(515, 10**8)
    assert span < float(window)
    k = decimal(ROOTS[3])
    md = D(str(load))
    # Sample the actual stationary junction on both sides of the prepared packet.
    residuals = []
    for m in (D(0), md):
        for i in range(-20, 21):
            x = D(str(span))*i/20
            predicted = D(str(spring))*x*x/2 + m*x
            residuals.append(float(abs(adm(k+x, m)-adm(k, m)-predicted)))
    bound = potential_residual(ROOTS[3], window, Fraction(1, 10**22))
    assert max(residuals) <= float(bound)
    phase_bound = float(bound)*2*pi/(h*omega)
    # Two nearby dividing surfaces provide a barrier lower bound by continuity.
    shoulder = D(1)/112
    barrier = min(float(adm(k+s*shoulder, md)-adm(k, md)) for s in [-1, 1])
    radial_energy = h*omega/2 + load**2/(2*spring)
    assert barrier > 1e6 * radial_energy

    coarse = number_evolution(coupling, 16, 512)
    fine = number_evolution(coupling, 24, 1024)
    for j in range(1, 5):
        theta = j*pi/2
        target = driven_amplitude(theta, coupling)
        assert abs(fine[j]-target) < 1e-8 and abs(fine[j]-coarse[j]) < 1e-7
        print(f"Branch 3 at {j}/4 cycle: visibility {abs(fine[j]):.8f}, "
              f"P(X+) {(1+fine[j].real)/2:.8f}, P(Y+) {(1+fine[j].imag)/2:.8f}")

    print(f"Spring {spring:.9g}, inertia {inertia:.9g}, exterior frequency {omega:.9g}")
    print(f"Width {width:.9g}, maximum displacement {excursion:.9g}, coupling² {coupling**2:.9g}")
    print(f"Loaded shoulder height {barrier:.9g}, radial excitation plus zero point {radial_energy:.9g}")
    print(f"Uniform window potential bound in one-cycle phase units {phase_bound:.8g}")

    # Compare branches at the *same* exterior time (branch 3's half-period).
    spring0, _, omega0 = shell_scale(ROOTS[0])
    theta0 = pi*omega0/omega
    g0 = load/sqrt(2*h*spring0*omega0)
    print(f"Branch 0 visibility at branch 3 half-period {abs(driven_amplitude(theta0, g0)):.10f}")


if __name__ == "__main__":
    main()
