"""Replay exact Einstein and radial identities for the prescribed flux sector."""

import json
from fractions import Fraction
from itertools import product


def multiply(left, right):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*right))
        for row in left
    )


def contraction(form, cometric):
    """Return F h^(-1) F^T with all tensors in marked coordinates."""
    return multiply(multiply(form, cometric), tuple(zip(*form)))


def pairing(tensor, left, right):
    return sum(left[i] * tensor[i][j] * right[j] for i, j in product(range(4), repeat=2))


def tensor_checks():
    beta = ((0, 0, 1, 0), (0, 0, 0, 0), (-1, 0, 0, 0), (0, 0, 0, 0))
    complex_structure = ((0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))
    flavor = ((0, 2, 3, 5), (-2, 0, -5, 3), (-3, 5, 0, 7), (-5, -3, -7, 0))
    spatial_gradients = ((2, -3, 5, -7), (3, 2, 7, 5))
    scalar = multiply(tuple(zip(*spatial_gradients)), spatial_gradients)
    checked = 0
    for a, d, b, c in product(
        (1, 2, 3), (1, 2, 4), (-2, -1, 0, 1, 2), (-2, -1, 0, 1, 2)
    ):
        determinant = a * d - b * b - c * c
        if determinant <= 0:
            continue
        cometric = ((a, 0, b, -c), (0, a, c, b), (b, c, d, 0), (-c, b, 0, d))
        real_z = tuple(row[0] for row in cometric)
        imag_z = tuple(-row[1] for row in cometric)
        weak_stress = contraction(beta, cometric)
        flavor_stress = contraction(flavor, cometric)
        for tensor in (flavor_stress, scalar):
            j_pullback = multiply(multiply(tuple(zip(*complex_structure)), tensor),
                                  complex_structure)
            assert j_pullback == tensor
            assert pairing(tensor, real_z, real_z) == pairing(tensor, imag_z, imag_z)
            assert pairing(tensor, real_z, imag_z) == 0
        assert weak_stress[0][0] - weak_stress[1][1] == d
        assert pairing(weak_stress, real_z, real_z) - pairing(
            weak_stress, imag_z, imag_z
        ) == a * determinant
        assert pairing(weak_stress, real_z, imag_z) == 0
        # Fold in tr(I_2) and omit the common positive factor (3 pi)^2/g^2.
        weak_trace = 2 * sum(
            weak_stress[i][j] * cometric[i][j] for i, j in product(range(4), repeat=2)
        )
        weak_density = a * d - b * b
        assert weak_trace == 4 * weak_density
        checked += 1
    assert checked > 0
    return {
        "positive_rational_Hermitian_cometrics": checked,
        "weak_magnetic_tensor_on_Z_Z_in_units_of_2_times_3pi_squared_over_g_squared": (
            "a(ad-b^2-c^2)"
        ),
        "weak_magnetic_internal_trace_in_units_of_density": 4,
    }


def trace_reversal():
    external, internal, trace, reversed_external, reversed_internal = [], [], [], [], []
    for density, kinetic, potential in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        t_ext = -(density + kinetic + potential)
        t_int = 4 * density + 2 * kinetic + 4 * t_ext
        t_all = 4 * t_ext + t_int
        external.append(t_ext)
        internal.append(t_int)
        trace.append(t_all)
        reversed_external.append(Fraction(t_ext) - Fraction(t_all, 6))
        reversed_internal.append(Fraction(t_int) - Fraction(4 * t_all, 6))
    assert external == [-1, -1, -1]
    assert internal == [0, -2, -4]
    assert trace == [-4, -6, -8]
    assert reversed_external == [Fraction(-1, 3), 0, Fraction(1, 3)]
    assert reversed_internal == [Fraction(8, 3), 2, Fraction(4, 3)]
    return {
        "coefficient_order": ["magnetic_density", "scalar_kinetic_density", "potential"],
        "stress_trace": trace,
        "reversed_exterior_coefficient": list(map(str, reversed_external)),
        "reversed_interior_trace": list(map(str, reversed_internal)),
    }


def radial_checks():
    # Square shape, e^2=4, chi=24, g^2=9, v^2=pi/3 and lambda_H=g^2/4.
    # Use pi^2 units for every energy and derivative.
    p, chi, flavor_factor = 12, 24, Fraction(1)
    weak_magnetic, weak_potential = Fraction(1), Fraction(1, 4)
    flavor_threshold = Fraction(p, chi)
    weak_threshold = Fraction(2)
    assert flavor_threshold < weak_threshold
    assert weak_magnetic + weak_threshold**2 * weak_potential == 2 * weak_magnetic

    flavor_magnetic = flavor_factor * (Fraction(p * p, 2) - 27)
    flavor_normal_potential = flavor_factor * Fraction(chi * chi, 2)
    normal_flavor_derivative = (
        -4 * flavor_magnetic / flavor_threshold**5
        - 2 * flavor_normal_potential / flavor_threshold**3
    )
    vortex_derivative = flavor_factor * (108 - 3 * chi * p * flavor_threshold)
    vortex_derivative /= flavor_threshold**5
    assert normal_flavor_derivative == vortex_derivative < 0

    weak_left_slope = -4 * weak_magnetic / weak_threshold**5
    weak_left_slope -= 2 * weak_potential / weak_threshold**3
    weak_right_slope = -8 * weak_magnetic / weak_threshold**5
    assert (weak_left_slope, weak_right_slope) == (Fraction(-3, 16), Fraction(-1, 4))

    sample_radii = tuple(Fraction(x) for x in ("1/4", "1/2", "1", "2", "3", "8"))
    matter_terms = []
    for r in sample_radii:
        excess = max(p - chi * r, Fraction(0))
        flavor = flavor_factor * (chi * r * p - 27 + excess**2 / 2)
        normal_weak = weak_magnetic + weak_potential * r**2
        weak = min(normal_weak, 2 * weak_magnetic)
        matter_terms.append((flavor + weak) / r**4)
    for i, j in product(range(len(sample_radii)), repeat=2):
        if j <= i:
            continue
        t = sample_radii[i] / sample_radii[j]
        first, second = matter_terms[i], matter_terms[j]
        assert t**4 * first <= second < t**2 * first
        assert second <= t**2 * first - (t**2 - t**4) * weak_magnetic / sample_radii[i]**4
    return {
        "example_units": "pi^2",
        "example_flavor_area_threshold": str(flavor_threshold),
        "example_weak_area_threshold": str(weak_threshold),
        "example_flavor_endpoint_derivative": str(vortex_derivative),
        "example_weak_left_and_right_slopes": [str(weak_left_slope), str(weak_right_slope)],
        "example_radii_and_matter_potential": [
            [str(radius), str(energy)] for radius, energy in zip(sample_radii, matter_terms)
        ],
    }


def main():
    return {"tensor": tensor_checks(), "trace_reversal": trace_reversal(), "radial": radial_checks()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2))
