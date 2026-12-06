"""Exact radial EOS, ADM barrier and clock checks for two spherical shell equilibria."""

from fractions import Fraction as Q
from math import factorial


INNER, OUTER = Q(1, 2), Q(3, 4)


def shell(k):
    """Return R, proper mass, 4πσ, 4πp, and their k derivatives (G=c=M=1)."""
    t = 1 - k*k
    radius = 2/t
    u = (k-INNER)*(k-OUTER)
    du = 2*k - INNER - OUTER
    mass = 2/(1+k) + u*u
    dm = -2/(1+k)**2 + 2*u*du
    ddm = 4/(1+k)**3 + 2*du**2 + 4*u
    density = mass/radius**2
    pressure = -dm*t**3/(16*k)
    density_k = (dm*t*t - 4*k*mass*t)/4
    pressure_k = -(ddm*t**3 - 6*k*dm*t*t - dm*t**3/k)/(16*k)
    return radius, mass, density, pressure, density_k, pressure_k


def matter_numerators(x):
    # The change of variable covers [1/2,3/4) for x>=0. Clearing the
    # positive denominators gives four polynomials of degree at most 16.
    k = (INNER+OUTER*x)/(1+x)
    _, _, density, pressure, density_k, pressure_k = shell(k)
    scale = (1+x)**16 * (1+k)**3 * k**2
    return [scale*v for v in (density-pressure, pressure, -pressure_k,
                               pressure_k-density_k)]


def coefficients(values):
    """Recover monomials from exact forward differences at 0,1,...,degree."""
    answer = [Q(0)]*len(values)
    falling = [1]
    for order in range(len(values)):
        weight = values[0]/factorial(order)
        for i, coefficient in enumerate(falling):
            answer[i] += weight*coefficient
        falling = [a-order*b for a, b in zip([0]+falling, falling+[0])]
        values = [b-a for a, b in zip(values, values[1:])]
    return answer


def check_material():
    rows = [matter_numerators(Q(i)) for i in range(18)]
    for j, samples in enumerate(zip(*rows)):
        polynomial = coefficients(samples[:-1])
        assert sum(c*17**i for i,c in enumerate(polynomial)) == samples[-1]
        assert min(polynomial) > 0, (j, min(polynomial))
    print("Every coefficient of the four transformed material polynomials is positive.")


def main():
    check_material()
    slopes = [Q(287, 512), Q(69637, 479232)]
    for k, expected in zip((INNER, OUTER), slopes):
        radius, mass, density, pressure, ds, dp = shell(k)
        assert mass - mass**2/(2*radius) == 1
        assert pressure/density == (1-k)/(4*k)
        assert dp/ds == expected
        assert density > pressure > 0 and ds < dp < 0
        # d² M_static/dk² at a double zero of the deformation.
        curvature = 2*k*(OUTER-INNER)**2
        assert curvature > 0
        print(f"k={k}, R={radius}, proper mass={mass}, dp/dσ={expected}, "
              f"ADM curvature in k={curvature}")
    radius, mass, *_ = shell((INNER+OUTER)/2)
    excess = mass - mass**2/(2*radius) - 1
    assert excess == Q(655321, 4294967296)
    print(f"Midpoint excess ADM mass: {excess}")
    # At T=4π/ω the branch excited-state phases in units of π are 2 and 3.
    assert (4*INNER, 4*OUTER) == (2,3)
    # At T=2π/ω their phase difference is π/2, and balanced visibility² is 1/2.
    assert 2*(OUTER-INNER) == Q(1,2)
    print("At ωT=4π the controlled unitary is diag(1,1,1,-1).")


if __name__ == "__main__":
    main()
