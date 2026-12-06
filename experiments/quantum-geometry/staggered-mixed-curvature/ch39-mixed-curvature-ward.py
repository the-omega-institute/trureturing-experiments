"""Exact pointwise and resonant checks for the period-four mixed curvature coupling."""

from fractions import Fraction
from itertools import product


PERIOD = 4
X, Y = 0, 1
VERTEX, X_EDGE, Y_EDGE, FACE = (0, 0), (1, 0), (0, 1), (1, 1)
HALF = Fraction(1, 2)


def sample(parity, values):
    """Store each sample at its doubled coordinate on the periodic half grid."""
    return {
        (2 * x + parity[X], 2 * y + parity[Y]): Fraction(values(x, y))
        for x, y in product(range(PERIOD), repeat=2)
    }


def shift(site, axis, offset):
    moved = list(site)
    moved[axis] = (moved[axis] + offset) % (2 * PERIOD)
    return tuple(moved)


def difference(field, axis, spacings):
    """Evaluate the centered difference at the midpoint of consecutive input sites."""
    return {
        shift(site, axis, 1): (field[shift(site, axis, 2)] - value) / spacings[axis]
        for site, value in field.items()
    }


def combine(*terms):
    """Add weighted fields sampled on the same parity class."""
    sites = terms[0][1].keys()
    assert all(field.keys() == sites for _, field in terms)
    return {site: sum(weight * field[site] for weight, field in terms) for site in sites}


def pair(first, second):
    assert first.keys() == second.keys()
    return sum(value * second[site] for site, value in first.items())


def curvature(metric, spacings):
    h_xx, h_xy, h_yy = metric
    return combine(
        (1, difference(difference(h_xy, Y, spacings), X, spacings)),
        (-HALF, difference(difference(h_xx, Y, spacings), Y, spacings)),
        (-HALF, difference(difference(h_yy, X, spacings), X, spacings)),
    )


def gauge_variation(xi_x, xi_y, spacings):
    return (
        combine((2, difference(xi_x, X, spacings))),
        combine((1, difference(xi_y, X, spacings)), (1, difference(xi_x, Y, spacings))),
        combine((2, difference(xi_y, Y, spacings))),
    )


def adjoint_source(scalar_product, spacings):
    ds_x = difference(scalar_product, X, spacings)
    ds_y = difference(scalar_product, Y, spacings)
    # The symmetric tensor pairing counts the xy component twice.
    return (
        combine((-HALF, difference(ds_y, Y, spacings))),
        combine((HALF, difference(ds_y, X, spacings))),
        combine((-HALF, difference(ds_x, X, spacings))),
    )


def divergence(source, spacings):
    j_xx, j_xy, j_yy = source
    return (
        combine((1, difference(j_xx, X, spacings)), (1, difference(j_xy, Y, spacings))),
        combine((1, difference(j_xy, X, spacings)), (1, difference(j_yy, Y, spacings))),
    )


def tensor_pair(source, metric):
    j_xx, j_xy, j_yy = source
    h_xx, h_xy, h_yy = metric
    return pair(j_xx, h_xx) + 2 * pair(j_xy, h_xy) + pair(j_yy, h_yy)


def check_pointwise():
    spacings = (Fraction(4), Fraction(3))
    xi_x = sample(X_EDGE, lambda x, y: Fraction((x + 2 * y) ** 2 - 3 * y, 5))
    xi_y = sample(Y_EDGE, lambda x, y: Fraction(x * y * (x - y) + 2 * x, 7))
    metric = (
        sample(VERTEX, lambda x, y: Fraction(x * y + 2 * x, 3)),
        sample(FACE, lambda x, y: Fraction(x * x * y - 3 * y, 5)),
        sample(VERTEX, lambda x, y: Fraction(x * (x + y), 7)),
    )
    phi = sample(VERTEX, lambda x, y: Fraction(2 * x - y + 1, 3))
    chi = sample(VERTEX, lambda x, y: Fraction(x * y + 2, 5))
    scalar_product = {site: phi[site] * chi[site] for site in phi}

    variation = gauge_variation(xi_x, xi_y, spacings)
    assert all(any(component.values()) for component in variation)
    original = curvature(metric, spacings)
    assert any(original.values())
    transformed = tuple(
        combine((1, component), (1, change)) for component, change in zip(metric, variation)
    )
    assert curvature(transformed, spacings) == original

    source = adjoint_source(scalar_product, spacings)
    assert all(any(component.values()) for component in source)
    pairing = pair(scalar_product, original)
    assert pairing != 0
    assert tensor_pair(source, metric) == pairing
    assert tensor_pair(source, variation) == 0

    ward_x, ward_y = divergence(source, spacings)
    assert ward_x.keys() == xi_x.keys()
    assert ward_y.keys() == xi_y.keys()
    assert not any(ward_x.values())
    assert not any(ward_y.values())
    # Both cancellations include a genuine nonvanishing term.
    assert any(difference(source[0], X, spacings).values())
    assert any(difference(source[2], Y, spacings).values())
    print(f"Period four: all {len(original)} curvature values are gauge invariant.")
    print(f"Adjoint pairing = {pairing}. Both Ward divergences vanish at all 32 edge sites.")


def phase_cosine(momentum, weights, mass_square):
    half_sine_squares = (0, HALF, 1, HALF)
    return 1 - 2 * (
        mass_square
        + sum(weight * half_sine_squares[index % PERIOD] for index, weight in zip(momentum, weights))
    )


def check_resonant_fixture():
    # Momentum indices are signed multiples of pi/2, with zero z components.
    heavy, light, output = (0, 1, 0), (2, -1, 0), (2, 0, 0)
    assert tuple(p + q for p, q in zip(heavy, light)) == output
    weights = (Fraction(1, 16), Fraction(1, 8), Fraction(1, 8))
    mass_heavy, mass_light = Fraction(105, 256), Fraction(7, 64)
    assert 0 < mass_light < mass_heavy
    assert mass_heavy + sum(weights) == Fraction(185, 256) < 1
    cosine_tt = phase_cosine(output, weights, 0)
    cosine_light = phase_cosine(light, weights, mass_light)
    cosine_heavy = phase_cosine(heavy, weights, mass_heavy)
    assert cosine_tt == Fraction(7, 8) > HALF
    # The TT angle lies in (0, pi/3), so the doubled and tripled angles lie in (0, pi).
    assert cosine_light == 2 * cosine_tt**2 - 1 == Fraction(17, 32)
    assert cosine_heavy == 4 * cosine_tt**3 - 3 * cosine_tt == Fraction(7, 128)

    quarter_turns = ((1, 0), (0, 1), (-1, 0), (0, -1))

    def product_at(x, y):
        heavy_re, heavy_im = quarter_turns[(heavy[X] * x + heavy[Y] * y) % PERIOD]
        light_re, light_im = quarter_turns[(light[X] * x + light[Y] * y) % PERIOD]
        assert heavy_re * light_im + heavy_im * light_re == 0
        return heavy_re * light_re - heavy_im * light_im

    scalar_product = sample(VERTEX, product_at)
    plane = sample(VERTEX, lambda x, y: (-1) ** x)
    assert scalar_product == plane

    # Physical spacings are (4, sqrt(8), sqrt(8)). Every y difference
    # below has zero numerator, as checked with unit y spacing.
    spacings = (Fraction(4), Fraction(1))
    assert not any(difference(plane, Y, spacings).values())
    # The conjugate outgoing plus tensor has yy=plane and zz=-plane
    # before unit normalization. Curvature uses only the xy plane.
    metric = (sample(VERTEX, lambda x, y: 0), sample(FACE, lambda x, y: 0), plane)
    response = curvature(metric, spacings)
    assert response == combine((Fraction(1, 8), plane))
    source = adjoint_source(scalar_product, spacings)
    assert not any(source[0].values())
    assert not any(source[1].values())
    assert source[2] == response
    assert all(not any(component.values()) for component in divergence(source, spacings))

    coefficient = pair(scalar_product, response) / PERIOD**2
    assert coefficient == tensor_pair(source, metric) / PERIOD**2 == Fraction(1, 8)
    assert coefficient**2 / 2 == Fraction(1, 128)
    print("Strict-CFL resonance: E_heavy = 3G and E_light = 2G.")
    print("Unit plus TT coefficient = 1/(8 sqrt(2)) from curvature and adjoint pairings.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_pointwise()
    check_resonant_fixture()
