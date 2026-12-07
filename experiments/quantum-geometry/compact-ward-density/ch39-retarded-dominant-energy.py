"""Add a common static density to a compact conserved tidal stress pair."""

from fractions import Fraction as Q
from itertools import product
from math import comb, fsum, isqrt, prod
from pathlib import Path
from runpy import run_path


def monomial_ceiling(linear, remaining):
    """Rational upper bound for |x|**linear * (1-x*x)**remaining."""
    assert linear >= 0 and remaining >= 0
    if linear == remaining == 0:
        return Q(1001, 1000)
    degree = linear+2*remaining
    squared_maximum = Q(linear, degree)**linear * Q(2*remaining, degree)**(2*remaining)
    units = 1000
    scaled_floor = squared_maximum.numerator*units**2//squared_maximum.denominator
    return Q(isqrt(scaled_floor)+1, units)


def spatial_profile(x):
    return max(0, 1-x*x)**5


def row_bounds(symbols, axes, bump_terms, maximum_chain):
    time = [sum(abs(c)*monomial_ceiling(p, r) for c, p, r in bump_terms(order))
            for order in range(4)]
    space = [sum(abs(c)*monomial_ceiling(p, r-5) for c, p, r in bump_terms(order))
             for order in range(4)]

    def monomial_bound(exponents):
        time_order, axial, first_screen, second_screen = exponents
        assert time_order == 0 and axial+first_screen+second_screen == 3
        axial_bound = sum(comb(axial, k)*maximum_chain**k*time[k]*space[axial-k]
                          for k in range(axial+1))
        return axial_bound*space[first_screen]*space[second_screen]

    return tuple(sum(abs(c)*monomial_bound(exponents)
                     for col in axes for exponents, c in symbols[row, col].items())
                 for row in axes)


def component_at(symbol, point, argument, chain, bump_terms):
    def derivative(x, order):
        return sum(c*x**p*(1-x*x)**r for c, p, r in bump_terms(order))

    def monomial(exponents):
        _, axial, first_screen, second_screen = exponents
        axial_value = sum(comb(axial, k)*(-chain)**k*derivative(argument, k)
                          *derivative(point[0], axial-k) for k in range(axial+1))
        return axial_value*derivative(point[1], first_screen)*derivative(point[2], second_screen)

    return sum(c*monomial(exponents) for exponents, c in symbol.items())


def static_cross_tide(radius, density_scale):
    """Check the mixed derivative of the static density potential on a symmetric grid."""
    count = 8
    grid = tuple(Q(2*i+1-count, count) for i in range(count))
    samples = []
    for y1, y2, y3 in product(grid, grid[count//2:], grid):
        distance_squared = (radius-y1)**2+y2*y2+y3*y3
        numerator = density_scale*prod(spatial_profile(y) for y in (y1, y2, y3))*y2*y3
        reflected = density_scale*prod(spatial_profile(y) for y in (y1, -y2, y3))*(-y2)*y3
        assert numerator == -reflected
        factor = -3*radius/(4*float(distance_squared)**2.5)
        samples.extend((factor*float(numerator), factor*float(reflected)))
    return fsum(samples)*(2/count)**3


def main():
    folder = Path(__file__).resolve().parent
    ward = run_path(str(folder / "ch39-compact-ward-density.py"))
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    continuum = run_path(str(folder / "ch39-retarded-continuum-certificate.py"))
    phases = run_path(str(folder / "ch39-retarded-shear-phase.py"))
    tracefree_stress = retarded["tracefree_stress"]
    terms = retarded["bump_derivative_terms"]
    add, scale, delta = (ward[name] for name in ("add", "scale", "delta"))
    axes = ward["AXES"]
    shear = Q(1, 1000)
    impulse = {(0, 0, 0, 0): Q(1)}

    def increase_power(poly, axis):
        return {tuple(n+(i == axis) for i, n in enumerate(powers)): coefficient
                for powers, coefficient in poly.items()}

    def pulled_derivative(poly, axis):
        if axis == 1:
            return add(delta(poly, axis), scale(delta(poly, 0), -shear))
        return delta(poly, axis)

    symbols = tracefree_stress(ward, impulse, increase_power)
    sheared = tracefree_stress(ward, impulse, pulled_derivative)
    assert not add(*(sheared[i, i] for i in axes))
    assert all(sheared[i, j] == sheared[j, i] for i, j in product(axes, repeat=2))
    assert all(not add(*(pulled_derivative(sheared[i, j], i) for i in axes)) for j in axes)

    density_scale = 8160
    bounds = row_bounds(symbols, axes, terms, 1+abs(shear))
    assert all(0 <= bound < density_scale for bound in bounds)
    point = (Q(3, 4), Q(0), Q(0))
    value = component_at(symbols[2, 3], point, Q(-1, 4), 1+shear, terms)
    amplitude_lower = abs(value)/prod(map(spatial_profile, point))
    assert amplitude_lower == Q(2490661981220829381, 2748779069440000) > 906

    radius, phase = 40, Q(-5, 16)
    common_tide = static_cross_tide(radius, density_scale)
    assert common_tide == 0
    reading, = phases["reading_polynomials"](radius, (phase,), continuum)
    sheared_reading = phases["at_shear"](reading, shear)
    lower, upper = phases["readout_interval"](sheared_reading, Q(0), Q(0))
    assert 265 < lower <= upper < 273
    assert Q("538.80270109908") < 2*lower <= 2*upper < Q("538.80270109910")
    pulse = retarded["scaled_retarded_cross"]
    tide = -0.5*pulse(radius, float(phase), 40, potential_shear=float(shear), time_order=2)
    completed = (common_tide+tide, common_tide-tide)
    assert abs(completed[0]-completed[1]-float(lower+upper)) < 2e-6

    print(f"whole-cube row sums bounded by {tuple(float(bound) for bound in bounds)}")
    print(f"common density amplitude {density_scale}, minimum required amplitude >= {amplitude_lower}")
    print(f"static cross tide {common_tide}, branch continuum contrast in (538.80270109908, 538.80270109910)")
    print(f"R=40 midpoint branch contrast {completed[0]-completed[1]:.9f}")


if __name__ == "__main__":
    main()
