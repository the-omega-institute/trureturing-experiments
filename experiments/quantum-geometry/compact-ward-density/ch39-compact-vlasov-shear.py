"""Exact moment comparison for compact continuous-velocity free transport."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, prod
from pathlib import Path
from runpy import run_path


VELOCITY_SCALE = 4
ZERO = (0, 0, 0)


def coordinates(*axes):
    return tuple(axes.count(i) for i in range(1, 4))


def bump_coefficients(power):
    return tuple((-1)**(j//2)*comb(power, j//2) if j % 2 == 0 else 0
                 for j in range(2*power+1))


@cache
def transported_axis_integral(x, time, spatial, velocity, moment):
    """Integrate one axis over the overlap of the spatial and velocity supports."""
    shift = time/VELOCITY_SCALE
    if not shift:
        if abs(x) >= 1:
            return Q(0)
        low, high = Q(-1), Q(1)
    else:
        ends = sorted(((x-1)/shift, (x+1)/shift))
        low, high = max(Q(-1), ends[0]), min(Q(1), ends[1])
        if low >= high:
            return Q(0)
    # Substitute x-shift*u and integrate against u**moment times the velocity factor.
    shifted = tuple((-shift)**k*sum(coefficient*comb(j, k)*x**(j-k)
                                   for j, coefficient in enumerate(spatial) if j >= k)
                    for k in range(len(spatial)))
    total = Q(0)
    for i, a in enumerate(shifted):
        for j, b in enumerate(velocity):
            if a and b:
                degree = i+j+moment+1
                total += a*b*(high**degree-low**degree)/degree
    return total/VELOCITY_SCALE**(moment+1)


def stress_symbols(ward, retarded):
    def increase_power(poly, axis):
        return {tuple(power+(i == axis) for i, power in enumerate(key)): value
                for key, value in poly.items()}

    impulse = {(0, 0, 0, 0): Q(1)}
    symbols = retarded["tracefree_stress"](ward, impulse, increase_power)
    assert all(key[0] == 0 and sum(key) == 3 for symbol in symbols.values() for key in symbol)
    return {ij: {key[1:]: value for key, value in symbol.items()} for ij, symbol in symbols.items()}


def profile_envelope(symbols, bump_terms):
    # A spatial factor keeps at least five powers, and a velocity factor at least six.
    for order in range(4):
        assert all(remaining >= 5 for _, _, remaining in bump_terms(order))
    for order in range(3):
        assert all(remaining >= 6 for _, _, remaining in bump_terms(order))
    bounds = tuple(sum(abs(coefficient) for coefficient, _, _ in bump_terms(order))
                   for order in range(4))
    return Q(VELOCITY_SCALE**2, 2)*sum(
        abs(coefficient)*prod(bounds[order] for order in (*powers, *coordinates(i, j)))
        for (i, j), symbol in symbols.items() for powers, coefficient in symbol.items()
    )


def check_moments(symbols, bumps, envelope):
    g_terms = tuple((powers, coordinates(i, j), coefficient*Q(VELOCITY_SCALE**2, 2))
                    for (i, j), symbol in symbols.items()
                    for powers, coefficient in symbol.items())
    witness = None
    for time, point in ((Q(0), (Q(1, 2), Q(0), Q(0))),
                        (Q(1, 2), (Q(1, 2), Q(1, 8), Q(-1, 5))),
                        (Q(1), (Q(1), Q(0), Q(0))),
                        (Q(-1), (Q(1), Q(0), Q(0))),
                        (Q(1), (Q(2), Q(0), Q(0)))):
        def product_integral(dx, dv, moment):
            return prod(transported_axis_integral(x, time, bumps[a], bumps[b], power)
                        for x, a, b, power in zip(point, dx, dv, moment))

        def signed_moment(moment):
            return sum(coefficient*product_integral(dx, dv, moment)
                       for dx, dv, coefficient in g_terms)

        assert signed_moment(ZERO) == 0
        assert all(signed_moment(coordinates(i)) == 0 for i in range(1, 4))
        for (i, j), symbol in symbols.items():
            expected = sum(coefficient*product_integral(dx, ZERO, ZERO)
                           for dx, coefficient in symbol.items())
            difference = signed_moment(coordinates(i, j))
            assert difference == expected
            if time == 0 and (i, j) == (2, 3):
                witness = difference
        if abs(time) == 1 and point[0] == 1:
            # Both branches have this common nonzero flux. At x1=1, overlap
            # restricts the sign of v1 to the sign of t.
            spatial, velocity = bump_coefficients(5), bump_coefficients(6)
            common_flux = envelope*prod(
                transported_axis_integral(x, time, spatial, velocity, i == 0)
                for i, x in enumerate(point)
            )
            assert time*common_flux > 0
        if point[0] == 2:
            assert all(signed_moment(coordinates(i, j)) == 0 for i in range(1, 4)
                       for j in range(1, 4))
    assert witness == Q(-17179869184, 1795828623875)
    return witness


def main():
    folder = Path(__file__).resolve().parent
    ward = run_path(str(folder / "ch39-compact-ward-density.py"))
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    continuum = run_path(str(folder / "ch39-retarded-continuum-certificate.py"))
    bumps = continuum["bump_polynomials"]()
    symbols = stress_symbols(ward, retarded)
    bound = profile_envelope(symbols, retarded["bump_derivative_terms"])
    envelope = bound/2
    assert Q(3, VELOCITY_SCALE**2) < 1
    witness = check_moments(symbols, bumps, envelope)
    print(f"positive branch envelope amplitude {envelope}")
    print(f"exact t=0 cross stress difference at (1/2,0,0) {witness}")
    print("density and flux differences vanish, and common flux is nonzero at moving edges")
    print("all signed stress moments match the free-streamed potential at the replay points")


if __name__ == "__main__":
    main()
