"""Certify a finite-radius tide for compact subluminal free-streaming branches."""

from collections import defaultdict
from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path
from runpy import run_path


ZERO = (Q(0), Q(0))
TARGETS = ((3, 0, 2), (1, 2, 2))


def interval(value, radius=0):
    return Q(value-radius), Q(value+radius)


def add(*intervals):
    return tuple(sum(bounds) for bounds in zip(*intervals))


def scale(bounds, factor):
    return tuple(sorted(factor*edge for edge in bounds))


def square(bounds):
    lo, hi = bounds
    return min(lo*lo, hi*hi) if lo*hi > 0 else Q(0), max(lo*lo, hi*hi)


def kernel_derivative(position, velocity, multiply, binomial):
    """Enclose the fifth derivative multiplied by the positive sqrt(q0)."""
    speed_squared = add(*(square(component) for component in velocity))
    contraction = add(*(multiply(x, v) for x, v in zip(position, velocity)))
    one_minus_speed = add(interval(1), scale(speed_squared, -1))
    distance_squared = add(*(square(component) for component in position))
    quadratic = add(square(contraction), multiply(one_minus_speed, distance_squared))
    assert quadratic[0] > 0

    # Expand the kernel quadratic at r+a*e1+b*e2+c*v.
    va, vb, vc = velocity
    ra, rb, _ = position
    coefficients = {
        (1, 0, 0): scale(add(multiply(one_minus_speed, ra), multiply(va, contraction)), 2),
        (0, 1, 0): scale(add(multiply(one_minus_speed, rb), multiply(vb, contraction)), 2),
        (0, 0, 1): scale(contraction, 2),
        (2, 0, 0): add(interval(1), scale(add(square(vb), square(vc)), -1)),
        (0, 2, 0): add(interval(1), scale(add(square(va), square(vc)), -1)),
        (0, 0, 2): speed_squared,
        (1, 1, 0): scale(multiply(va, vb), 2),
        (1, 0, 1): scale(va, 2),
        (0, 1, 1): scale(vb, 2),
    }
    reciprocal = (1/quadratic[1], 1/quadratic[0])
    coefficients = {key: multiply(value, reciprocal) for key, value in coefficients.items()}

    powers = {(0, 0, 0): interval(1)}
    derivative = ZERO
    for order in range(1, 6):
        following = defaultdict(lambda: ZERO)
        for a, left in powers.items():
            for b, right in coefficients.items():
                key = tuple(i+j for i, j in zip(a, b))
                if any(all(i <= j for i, j in zip(key, target)) for target in TARGETS):
                    following[key] = add(following[key], multiply(left, right))
        powers = following
        for target in TARGETS:
            prefix = binomial(Q(-1, 2), order)*prod(map(factorial, target))
            derivative = add(derivative, scale(powers[target], prefix))
    return derivative, quadratic


def main():
    folder = Path(__file__).resolve().parent
    continuum = run_path(str(folder / "ch39-retarded-continuum-certificate.py"))
    phase = run_path(str(folder / "ch39-retarded-shear-phase.py"))
    kinetic = run_path(str(folder / "ch39-compact-vlasov-shear.py"))
    ward = run_path(str(folder / "ch39-compact-ward-density.py"))
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    multiply, binomial = phase["product_interval"], continuum["generalized_binomial"]
    w = Q(1, 4)
    center = (interval(w), ZERO, ZERO)
    axial = (interval(1), ZERO, ZERO)
    axis_value, quadratic = kernel_derivative(axial, center, multiply, binomial)
    assert axis_value == interval(-60*w*w*(1+w*w)) == interval(Q(-255, 64))
    assert quadratic == interval(1)

    radius = 40
    half_width = Q(1, 4000)
    velocity = (interval(w, half_width), interval(0, half_width), interval(0, half_width))
    assert sum(max(square(component)) for component in velocity) < 1
    # At t=0 divide r by R. At t=R divide r by (1-w)R.
    normalized_width = (half_width+half_width/radius)/(1-w)
    assert normalized_width >= half_width/radius
    position = (interval(1, normalized_width), interval(0, normalized_width),
                interval(0, normalized_width))
    derivative, quadratic = kernel_derivative(position, velocity, multiply, binomial)
    root_low, root_high = Q(99, 100), Q(101, 100)
    assert root_low**2 < quadratic[0] <= quadratic[1] < root_high**2
    tide = scale(multiply(derivative, (1/root_high, 1/root_low)), Q(-1, 2))
    assert 1 < tide[0] <= tide[1] < 3

    # Reuse the positive compact envelope, rescaling three spatial and two
    # velocity derivatives for this localized position and velocity box.
    symbols = kinetic["stress_symbols"](ward, retarded)
    assert symbols[2, 3] == {(3, 0, 0): 1, (1, 2, 0): 1}
    old_bound = kinetic["profile_envelope"](symbols, retarded["bump_derivative_terms"])
    energy_amplitude = old_bound/(2*kinetic["VELOCITY_SCALE"]**2*half_width**5)
    assert energy_amplitude == 3809280*4000**5
    bump_mass = continuum["bump_moment"](0)
    assert bump_mass == Q(65536, 109395)
    mass = (half_width*bump_mass)**6
    assert mass > 0
    print(f"central normalized fifth derivative {axis_value[0]}")
    print("positive normalized tide factor lies strictly between 1 and 3 on the box")
    print(f"at R={radius}, t=0, polynomial-bump branch contrast exceeds {float(mass/radius**6):.8g}")
    print("along t=R, R>=40, the contrast is bounded above and below by positive multiples of R^-6")


if __name__ == "__main__":
    main()
