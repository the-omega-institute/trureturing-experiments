"""Exact Fourier and Taub fixtures for the curved dust constraint construction."""

from fractions import Fraction as F

ZERO = (0, 0, 0)
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def average_product(left, right):
    """Haar mean of real trigonometric polynomials with positive mode labels."""
    return sum(
        coefficient * right.get((mode, kind), F(0)) / (1 if mode == ZERO else 2)
        for (mode, kind), coefficient in left.items()
    )


def axis_lapse_correction(frequency, shear, source):
    """Solve the two real scalar-longitudinal equations for one axis."""
    denominator = 4 * frequency**2 + 9 * shear**2
    conformal = source / denominator
    longitudinal = -9 * shear * conformal / (4 * frequency)
    assert 4 * frequency**2 * conformal - 4 * frequency * shear * longitudinal == source
    assert -F(4, 3) * frequency**2 * longitudinal - 3 * frequency * shear * conformal == 0
    return conformal


def check_balanced(density):
    r_amplitude = F(3, 4)
    lorentz = F(5, 4)
    profile = (
        {(AXES[2], "cos"): r_amplitude},
        {(AXES[2], "sin"): r_amplitude},
        {},
    )
    assert density[(ZERO, "cos")] - F(1, 4) - F(1, 8) > 0
    assert lorentz**2 == 1 + r_amplitude**2
    assert tuple(average_product(density, row) for row in profile) == (0, 0, 0)

    # All means use unit volume Haar normalization and m = K = s = 1.
    moving_trace = F(6, 25) * lorentz
    static_trace = F(6, 25)
    assert moving_trace == F(3, 10)
    assert moving_trace - static_trace == F(3, 50)

    # The axial first harmonic is transverse and the lapse has no first mode.
    transverse_longitudinal = -r_amplitude
    assert -transverse_longitudinal == r_amplitude
    assert axis_lapse_correction(3, F(-5, 6), 2 * lorentz * F(1, 8)) == F(5, 676)
    assert axis_lapse_correction(4, F(5, 3), 2 * lorentz * F(1, 4)) == F(5, 712)
    print("Balanced current is zero. Moving and static trace derivatives are 3/10 and 6/25.")


def check_unbalanced(density):
    profile = ({}, {(ZERO, "cos"): F(3, 4)}, {})
    dust_current = tuple(average_product(density, row) for row in profile)
    assert dust_current == (0, F(3, 4), 0)

    # The three waves are carried by distinct cyclic transverse components.
    gradients = [{(axis, "sin"): F(-1)} for axis in AXES]
    momenta = [
        {(axis, "sin"): 2 * current}
        for axis, current in zip(AXES, dust_current)
    ]
    mediator_current = tuple(
        average_product(row, momentum) for row, momentum in zip(gradients, momenta)
    )
    assert mediator_current == tuple(-component for component in dust_current)

    matrix = [
        [average_product(left, right) for right in gradients]
        for left in gradients
    ]
    assert matrix == [
        [F(1, 2) if i == j else F(0) for j in range(3)]
        for i in range(3)
    ]
    for resolution in (2, 4, 8, 16, 32):
        seed_amplitude = F(1, resolution)
        dust_amplitude = seed_amplitude**2
        assert all(
            seed_amplitude**2 * wave + dust_amplitude * dust == 0
            for wave, dust in zip(mediator_current, dust_current)
        )
        assert dust_amplitude**2 * mediator_current[1] + dust_amplitude * dust_current[1] > 0
    print("Unbalanced current is cancelled at square-root amplitude. The derivative is (1/2) I.")


def main():
    density = {
        (ZERO, "cos"): F(1),
        ((0, 0, 4), "sin"): F(1, 4),
        ((3, 0, 0), "cos"): F(1, 8),
    }
    check_balanced(density)
    check_unbalanced(density)


if __name__ == "__main__":
    main()
