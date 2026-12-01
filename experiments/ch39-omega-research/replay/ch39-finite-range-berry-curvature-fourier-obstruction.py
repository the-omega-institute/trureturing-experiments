"""Exact Laurent-polynomial checks for the nearest-neighbor Berry example."""

from fractions import Fraction
import json


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for mode, coefficient in polynomial.items():
            result[mode] = result.get(mode, 0) + coefficient
    return {mode: coefficient for mode, coefficient in result.items() if coefficient}


def scale(polynomial, factor):
    return {mode: factor * coefficient for mode, coefficient in polynomial.items()}


def multiply(left, right):
    result = {}
    for (i, j), a in left.items():
        for (k, l), b in right.items():
            mode = i + k, j + l
            result[mode] = result.get(mode, 0) + a * b
    return {mode: coefficient for mode, coefficient in result.items() if coefficient}


def evaluate(polynomial, z, w):
    return sum(coefficient * z**i * w**j for (i, j), coefficient in polynomial.items())


def first_euler_derivative(polynomial):
    return {(i, j): i * coefficient for (i, j), coefficient in polynomial.items() if i}


def wrap_on_grid(polynomial, winding, grid_size):
    return add(*(
        {((winding * i) % grid_size, j % grid_size): coefficient}
        for (i, j), coefficient in polynomial.items()
    ))


def main():
    z_plus = {(1, 0): 1, (-1, 0): 1}
    z_minus = {(1, 0): 1, (-1, 0): -1}
    w_plus = {(0, 1): 1, (0, -1): 1}
    w_minus = {(0, 1): 1, (0, -1): -1}
    z_component = add(z_plus, w_plus, {(0, 0): -2})

    # The scaled Pauli vector 2d is (-i z_minus, -i w_minus, z_component).
    norm_squared_times_four = add(
        multiply(z_component, z_component),
        scale(multiply(z_minus, z_minus), -1),
        scale(multiply(w_minus, w_minus), -1),
    )
    assert norm_squared_times_four == add(
        {(0, 0): 4},
        scale(multiply(add({(0, 0): 2}, scale(z_plus, -1)),
                       add({(0, 0): 2}, scale(w_plus, -1))), 2),
    )
    # The scaled angular derivative vectors are (z_plus, 0, i z_minus)
    # and (0, w_plus, i w_minus). Their cross product is dotted with 2d.
    triple_product_times_eight = add(
        scale(multiply(multiply(z_minus, z_minus), w_plus), -1),
        scale(multiply(z_plus, multiply(w_minus, w_minus)), -1),
        multiply(multiply(z_plus, w_plus), z_component),
    )
    assert triple_product_times_eight == add(
        scale(z_plus, 4), scale(w_plus, 4),
        scale(multiply(z_plus, w_plus), -2),
    )

    # The real zeros of both sines are exactly these four corners. At a
    # north-pole preimage, dividing by the positive norm preserves orientation.
    one = Fraction(1)
    north_preimages = []
    for z in (one, -one):
        for w in (one, -one):
            assert evaluate(z_minus, z, w) == evaluate(w_minus, z, w) == 0
            mass = evaluate(z_component, z, w) / 2
            if mass > 0:
                jacobian_sign = evaluate(multiply(z_plus, w_plus), z, w) / 4
                north_preimages.append((str(z), str(w), int(jacobian_sign)))
    assert north_preimages == [("1", "1", 1)]

    # At w = -1, a simple zero of |d|^2 away from z = 0 and a nonzero
    # triple product give a third-order pole of the squared curvature.
    poles = {}
    for z, expected_euler_derivative in ((Fraction(1, 2), 3), (Fraction(2), -3)):
        norm_squared = evaluate(norm_squared_times_four, z, -one) / 4
        euler_derivative = evaluate(
            first_euler_derivative(norm_squared_times_four), z, -one
        ) / 4
        triple_product = evaluate(triple_product_times_eight, z, -one) / 8
        assert (norm_squared, euler_derivative, triple_product) == (
            0, expected_euler_derivative, Fraction(3, 2)
        )
        poles[str(z)] = {
            "euler_derivative_of_norm_squared": str(euler_derivative),
            "pole_order_of_squared_curvature": 3,
            "triple_product": str(triple_product),
        }

    corner_values = {}
    for z, norm, expected in ((one, 1, Fraction(1, 2)), (-one, 3, Fraction(-1, 18))):
        assert evaluate(norm_squared_times_four, z, -one) == 4 * norm**2
        curvature = evaluate(triple_product_times_eight, z, -one) / (16 * norm**3)
        assert curvature == expected
        corner_values[str(z)] = str(curvature)

    # Compare the second factor of the four-band model for k3 windings 3
    # and 16 in the quotient by z^13 - 1 and w^13 - 1.
    for polynomial in (z_minus, w_minus, z_component):
        assert wrap_on_grid(polynomial, 3, 13) == wrap_on_grid(polynomial, 16, 13)
    degree = sum(entry[2] for entry in north_preimages)
    print(json.dumps({
        "chern_number_of_lower_band": degree,
        "curvature_at_w_minus_one": corner_values,
        "four_band_grid_alias": {
            "grid_side": 13,
            "identical_sampled_hamiltonians": True,
            "minimum_ground_band_gap": 2,
            "second_factor_windings": [3, 16],
            "first_chern_class_square_integrals": [2 * degree**2 * j for j in (3, 16)],
        },
        "minimum_two_band_gap": 2,
        "north_pole_preimages_z_w_sign": north_preimages,
        "squared_curvature_poles_at_w_minus_one": poles,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
