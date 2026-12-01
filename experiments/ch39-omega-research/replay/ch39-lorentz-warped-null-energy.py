"""Replay the warped null-Ricci identities on exact metric derivatives."""

import json
from dataclasses import dataclass
from fractions import Fraction
from itertools import product


BASE = range(2)
ZERO = Fraction(0)
ONE = Fraction(1)
ZERO_GRADIENT = (ZERO, ZERO)
ZERO_HESSIAN = (ZERO_GRADIENT, ZERO_GRADIENT)


@dataclass(frozen=True)
class Jet:
    """A scalar value and its first two coordinate derivatives at a point."""

    value: Fraction
    gradient: tuple = ZERO_GRADIENT
    hessian: tuple = ZERO_HESSIAN

    def affine(self, scale, shift=0):
        return Jet(
            scale * self.value + shift,
            tuple(scale * entry for entry in self.gradient),
            tuple(tuple(scale * entry for entry in row) for row in self.hessian),
        )

    def power(self, exponent):
        slope = exponent * self.value ** (exponent - 1)
        second = exponent * (exponent - 1) * self.value ** (exponent - 2)
        return Jet(
            self.value**exponent,
            tuple(slope * entry for entry in self.gradient),
            tuple(
                tuple(slope * self.hessian[i][j] + second * self.gradient[i] * self.gradient[j]
                      for j in BASE)
                for i in BASE
            ),
        )

    def times(self, other):
        return Jet(
            self.value * other.value,
            tuple(self.gradient[i] * other.value + self.value * other.gradient[i] for i in BASE),
            tuple(
                tuple(
                    self.hessian[i][j] * other.value + self.value * other.hessian[i][j]
                    + self.gradient[i] * other.gradient[j] + self.gradient[j] * other.gradient[i]
                    for j in BASE
                )
                for i in BASE
            ),
        )


def geometry(diagonal):
    """Differentiate the Christoffel symbols of a diagonal metric."""
    indices = range(len(diagonal))

    def first(a, i, j):
        return diagonal[i].gradient[a] if a in BASE and i == j else ZERO

    def second(a, b, i, j):
        return diagonal[i].hessian[a][b] if a in BASE and b in BASE and i == j else ZERO

    gamma = {}
    derivative = {}
    for i, j, k in product(indices, repeat=3):
        denominator = 2 * diagonal[i].value
        gamma[i, j, k] = (first(j, i, k) + first(k, i, j) - first(i, j, k)) / denominator
        for a in indices:
            numerator_derivative = second(a, j, i, k) + second(a, k, i, j) - second(a, i, j, k)
            denominator_derivative = 2 * first(a, i, i)
            derivative[a, i, j, k] = (
                numerator_derivative - denominator_derivative * gamma[i, j, k]
            ) / denominator

    ricci = tuple(
        tuple(
            sum(derivative[i, i, j, k] - derivative[k, i, i, j] for i in indices)
            + sum(gamma[i, i, l] * gamma[l, j, k] - gamma[i, k, l] * gamma[l, i, j]
                  for i, l in product(indices, repeat=2))
            for k in indices
        )
        for j in indices
    )
    return gamma, ricci


def hessian(gamma, scalar):
    return tuple(
        tuple(scalar.hessian[i][j] - sum(gamma[k, i, j] * scalar.gradient[k] for k in BASE)
              for j in BASE)
        for i in BASE
    )


def null_ricci(base, warp):
    """Compare both two-dimensional formulas to the full four-dimensional Ricci tensor."""
    warp_squared = warp.power(2)
    optical = base.times(warp.power(-2))
    _, ricci = geometry((base, base, warp_squared.affine(-1), warp_squared))
    assert ricci[2][3] == ricci[3][2] == 0
    assert ricci[2][2] == -ricci[3][3]
    for i, a in product(BASE, (2, 3)):
        assert ricci[i][a] == ricci[a][i] == 0

    # For a null vector (e,v), eta(v,v) = -optical(e,e).
    projected = tuple(
        tuple(ricci[i][j] + (i == j) * optical.value * ricci[2][2] for j in BASE)
        for i in BASE
    )
    base_gamma, base_ricci = geometry((base, base))
    warp_hessian = hessian(base_gamma, warp)
    laplacian = sum(warp_hessian[i][i] for i in BASE) / base.value
    gradient_squared = sum(entry**2 for entry in warp.gradient) / base.value
    fiber_factor = laplacian / warp.value + gradient_squared / warp_squared.value

    optical_gamma, optical_ricci = geometry((optical, optical))
    reciprocal_warp = warp.power(-1)
    reciprocal_hessian = hessian(optical_gamma, reciprocal_warp)
    for i, j in product(BASE, repeat=2):
        assert projected[i][j] == (
            base_ricci[i][j] - 2 * warp_hessian[i][j] / warp.value
            + (i == j) * base.value * fiber_factor
        )
        assert projected[i][j] == (
            optical_ricci[i][j] + 2 * reciprocal_hessian[i][j] / reciprocal_warp.value
        )
    return projected, base_ricci[0][0] / base.value, optical_ricci[0][0] / optical.value


def verify_examples():
    # At (0,1), g_C = (dx^2+dy^2)/(4 y^2) and f = 1+x^2+2(y-1)^2 nearby.
    y = Jet(ONE, (ZERO, ONE))
    hyperbolic = y.power(-2).affine(Fraction(1, 4))
    minimum = Jet(ONE, hessian=((2, 0), (0, 4)))
    hyperbolic_null, curvature, _ = null_ricci(hyperbolic, minimum)
    assert curvature == -4
    assert hyperbolic_null == ((1, 0), (0, -3))
    hyperbolic_unit_null = [hyperbolic_null[i][i] / hyperbolic.value for i in BASE]
    assert hyperbolic_unit_null == [4, -12]

    # On the torus, the optical metric is dx^2+dy^2 and f = 2+cos(x).
    torus_values = []
    for location, warp, expected in (
        ("pi", Jet(ONE, hessian=((1, 0), (0, 0))), -2),
        ("0", Jet(Fraction(3), hessian=((-1, 0), (0, 0))), Fraction(2, 3)),
        ("pi/2", Jet(Fraction(2), (-ONE, ZERO)), 1),
    ):
        projected, _, optical_curvature = null_ricci(warp.power(2), warp)
        assert optical_curvature == 0, location
        assert projected == ((expected, 0), (0, 0)), location
        torus_values.append(projected[0][0])
    constant_warp = Jet(Fraction(3, 2))
    constant_torus, curvature, optical_curvature = null_ricci(constant_warp.power(2), constant_warp)
    assert (constant_torus, curvature, optical_curvature) == (ZERO_HESSIAN, 0, 0)

    # Stereographic coordinates on the unit optical sphere. The off-axis point
    # exercises mixed second derivatives and first derivatives in both directions.
    sphere_coefficients = []
    for x, y_coordinate in ((ZERO, ZERO), (Fraction(1, 2), Fraction(1, 3))):
        one_plus_radius_squared = Jet(
            1 + x**2 + y_coordinate**2, (2 * x, 2 * y_coordinate), ((2, 0), (0, 2))
        )
        optical = one_plus_radius_squared.power(-2).affine(4)
        reciprocal_warp = one_plus_radius_squared.power(-1).affine(1, Fraction(1, 2))
        warp = reciprocal_warp.power(-1)
        projected, curvature, optical_curvature = null_ricci(optical.times(warp.power(2)), warp)
        coefficient = (2 - reciprocal_warp.value) / reciprocal_warp.value
        assert curvature == Fraction(3, 4) and optical_curvature == 1
        assert coefficient > 0
        assert projected == ((coefficient * optical.value, 0), (0, coefficient * optical.value))
        sphere_coefficients.append(projected[0][0] / optical.value)
    assert sphere_coefficients == [Fraction(1, 3), Fraction(75, 121)]

    # The CD(0,1) threshold example at tanh(r)=1/2.
    sech_squared = Jet(Fraction(3, 4), (Fraction(-3, 4), ZERO), ((Fraction(-3, 8), 0), (0, 0)))
    # Adding a constant to the potential leaves its curvature tensor unchanged.
    weight = Jet(ZERO, (Fraction(-1, 2), ZERO), ((Fraction(-3, 4), 0), (0, 0)))
    gamma, ricci = geometry((Jet(ONE), sech_squared))
    weight_hessian = hessian(gamma, weight)
    assert ricci[0][0] == Fraction(1, 2)
    threshold_values = []
    for effective_dimension, expected in ((1, ((0, 0), (0, Fraction(9, 16)))),
                                          (0, ((Fraction(-1, 8), 0), (0, Fraction(9, 16))))):
        weighted = tuple(
            tuple(ricci[i][j] + weight_hessian[i][j]
                  + weight.gradient[i] * weight.gradient[j] / (2 - effective_dimension) for j in BASE)
            for i in BASE
        )
        assert weighted == expected, effective_dimension
        threshold_values.append(weighted[0][0])

    return {
        "hyperbolic_minimum_unit_null_ricci": [str(value) for value in hyperbolic_unit_null],
        "flat_optical_torus_null_ricci_x_at_pi_0_and_pi_over_2": [str(value) for value in torus_values],
        "constant_warp_flat_torus_null_ricci": str(constant_torus[0][0]),
        "round_optical_sphere_coefficients": [str(value) for value in sphere_coefficients],
        "threshold_example_radial_ricci_N1_and_N0": [str(value) for value in threshold_values],
    }


if __name__ == "__main__":
    print(json.dumps(verify_examples(), indent=2, sort_keys=True))
