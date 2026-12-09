"""Replay the Gaussian point-profile norm and its translation scalings."""

from itertools import product
from math import ceil, cos, exp, factorial, fsum, gamma, isclose, pi, sin, sqrt


REGULARITY = 5
NORM_POWER = 2 * REGULARITY + 3
POINT = (0.3, -0.4, 0.2)
CYLINDER_MODES = ((1, 0, 0), (1, 1, 0), (2, 0, 1))


def squared_length(vector):
    return sum(coordinate**2 for coordinate in vector)


def scaled_lattice_norm(epsilon, cutoff):
    """Compute epsilon^(2s+3) times the squared Cameron–Martin norm."""
    coordinates = tuple(epsilon * n for n in range(-cutoff, cutoff + 1))
    moments = [
        epsilon * fsum(x**(2 * order) * exp(-x*x) for x in coordinates)
        for order in range(REGULARITY + 1)
    ]
    # Expand (epsilon^2 + x^2 + y^2 + z^2)^s and factor the three lattice sums.
    terms = []
    for x_order in range(REGULARITY + 1):
        for y_order in range(REGULARITY - x_order + 1):
            for z_order in range(REGULARITY - x_order - y_order + 1):
                constant_order = REGULARITY - x_order - y_order - z_order
                coefficient = factorial(REGULARITY) // (
                    factorial(constant_order) * factorial(x_order)
                    * factorial(y_order) * factorial(z_order)
                )
                terms.append(
                    coefficient * epsilon**(2 * constant_order)
                    * moments[x_order] * moments[y_order] * moments[z_order]
                )
    return fsum(terms)


def verify_lattice_factorization():
    epsilon, cutoff = 0.5, 12
    direct = epsilon**NORM_POWER * fsum(
        (1 + square)**REGULARITY * exp(-epsilon**2 * square)
        for k in product(range(-cutoff, cutoff + 1), repeat=3)
        for square in (squared_length(k),)
    )
    assert isclose(direct, scaled_lattice_norm(epsilon, cutoff), rel_tol=1e-14)


def cylinder_coordinates(epsilon):
    # Standardize the real cosine and sine coordinates by their Gaussian widths.
    coordinates = [1.0]
    for k in CYLINDER_MODES:
        square = squared_length(k)
        phase = sum(momentum * coordinate for momentum, coordinate in zip(k, POINT))
        scale = (1 + square)**(REGULARITY / 2) * exp(-epsilon**2 * square / 2)
        coordinates.extend((sqrt(2) * scale * cos(phase), sqrt(2) * scale * sin(phase)))
    expected = 1 + 2 * fsum(
        (1 + squared_length(k))**REGULARITY * exp(-epsilon**2 * squared_length(k))
        for k in CYLINDER_MODES
    )
    assert isclose(fsum(value*value for value in coordinates), expected, rel_tol=1e-14)
    return coordinates


def check_translation_limits():
    constant = 2 * pi * gamma(REGULARITY + 1.5)
    print(f"Gaussian continuum norm constant K_{REGULARITY}={constant:.12g}")
    previous_ratio = float('inf')
    for exponent in range(1, 7):
        epsilon = 2.0**(-exponent)
        scaled_norm = scaled_lattice_norm(epsilon, ceil(10 / epsilon))
        refined = scaled_lattice_norm(epsilon, ceil(12 / epsilon))
        assert isclose(scaled_norm, refined, rel_tol=1e-13)
        ratio = refined / constant
        assert 1 < ratio < previous_ratio
        previous_ratio = ratio
        coordinates = cylinder_coordinates(epsilon)

        # Scale the critical displacement to limiting norm 2, then shift its
        # power of epsilon by +1 and -1 for the two adjoining regimes.
        base = 2 * epsilon**(NORM_POWER / 2) / sqrt(constant)
        overlaps, cylinder_amplitudes = [], []
        for relative_power in (1, 0, -1):
            amplitude = base * epsilon**relative_power
            norm_squared = 4 * ratio * epsilon**(2 * relative_power)
            displacement = [amplitude * coordinate for coordinate in coordinates]
            fixed_norm_squared = fsum(value*value for value in displacement)
            tail_norm_squared = norm_squared - fixed_norm_squared
            assert tail_norm_squared > 0
            vacuum_overlap = exp(-norm_squared / 8)
            tail_overlap = exp(-tail_norm_squared / 8)
            fixed_vacuum = exp(-fixed_norm_squared / 8)
            assert isclose(vacuum_overlap, fixed_vacuum * tail_overlap, rel_tol=2e-13)

            # The matrix element of a standardized first Hermite vector is
            # the fixed vacuum overlap times (1 - displacement_j^2 / 4).
            linear_amplitude = fixed_vacuum * (1 - displacement[1]**2 / 4)
            overlaps.append(vacuum_overlap)
            cylinder_amplitudes.append(linear_amplitude * tail_overlap)
        vacuum_text = ", ".join(f"{value:.8g}" for value in overlaps)
        cylinder_text = ", ".join(f"{value:.8g}" for value in cylinder_amplitudes)
        print(f"epsilon={epsilon:.6g}, norm ratio={ratio:.9g}, vacuum [{vacuum_text}], "
              f"cylinder [{cylinder_text}]")

    assert abs(ratio - 1) < 3e-4
    leading_relative_correction = REGULARITY / (REGULARITY + 0.5)
    assert isclose(
        (ratio - 1) / epsilon**2, leading_relative_correction, rel_tol=1e-3
    )
    for values in (overlaps, cylinder_amplitudes):
        assert values[0] > 0.999
        assert isclose(values[1], exp(-0.5), rel_tol=2e-4)
        assert abs(values[2]) < 1e-200
    print(f"natural critical log vacuum overlap tends to {-constant / 8:.10g}")


def check_resolvent_norm():
    # Evaluate a standard Gaussian after scaling its argument by L/2.
    position = 0.4 + 1.1j
    cutoff, panels = 12, 16384
    step = 2 * cutoff / panels
    grid = tuple(-cutoff + index * step for index in range(panels + 1))
    weights = tuple(
        step / 3 * (1 if index in (0, panels) else 4 if index % 2 else 2)
        * exp(-value*value / 2) / sqrt(2 * pi)
        for index, value in enumerate(grid)
    )
    previous_norm = float('inf')
    for cameron_martin_norm in (0, 2, 16, 64):
        resolvents = tuple(
            1 / (cameron_martin_norm * value / 2 - position) for value in grid
        )
        mean = complex(
            fsum(weight * value.real for weight, value in zip(weights, resolvents)),
            fsum(weight * value.imag for weight, value in zip(weights, resolvents)),
        )
        squared_norm = fsum(
            weight * abs(value)**2 for weight, value in zip(weights, resolvents)
        )
        assert isclose(squared_norm, mean.imag / position.imag, rel_tol=2e-13)
        if cameron_martin_norm == 0:
            assert abs(mean + 1 / position) < 1e-13
            assert isclose(squared_norm, abs(mean)**2, rel_tol=2e-13)
        else:
            assert squared_norm > abs(mean)**2
        assert squared_norm < previous_norm
        previous_norm = squared_norm
        print(f"L={cameron_martin_norm}, squared resolvent norm={squared_norm:.9g}, "
              f"squared weak scalar={abs(mean)**2:.9g}")


if __name__ == "__main__":
    verify_lattice_factorization()
    check_translation_limits()
    check_resolvent_norm()
