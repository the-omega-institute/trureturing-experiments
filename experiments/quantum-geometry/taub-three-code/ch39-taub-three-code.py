"""Rational checks of the quadratic volume-clock controlled sign."""

from fractions import Fraction
from itertools import product


def check_phases(index: int) -> None:
    # The torus lattice has spacing 1/4. In units of pi, the quadratic
    # term of the hold is -x m²/3 and the cubic term is m³/6.
    baseline_occupation = 6 * index + 3
    baseline_momentum = Fraction(1, 4)
    baseline_energy = 2 * baseline_occupation * baseline_momentum
    code_momentum = Fraction(1, 2)
    gap = 2 * code_momentum
    assert gap == 1 and baseline_energy == 3 * index + Fraction(3, 2)
    assert baseline_occupation * (baseline_momentum - baseline_momentum) == 0
    assert code_momentum + (-code_momentum) == 0

    x = baseline_energy / gap
    one_code_coefficient = -x / 3 + Fraction(1, 6)
    for bits in product(range(2), repeat=3):
        weight = sum(bits)
        pair_count = weight * (weight - 1) // 2
        triple = bits[0] * bits[1] * bits[2]
        calibrated_phase = -x * weight**2 / 3 + Fraction(weight**3, 6)
        calibrated_phase -= one_code_coefficient * weight
        assert calibrated_phase == -2 * index * pair_count + triple
        assert calibrated_phase % 2 == triple

    # Bounds measured in multiples of pi. The residual interval runs
    # from the negative sum of the two bounds to zero.
    taylor_bound = Fraction(5 * 3**4, 48) / x
    shape_bound = 2 * x * (1 / x**2)
    centered_phase_bound = (taylor_bound + shape_bound) / 2
    assert centered_phase_bound == Fraction(167, 32) / x
    print(f"x={x}: centered phase bound {centered_phase_bound} pi")


def check_target_entanglement() -> None:
    left = (1, 1, 1, 1)
    right = (1, 1, 1, -1)
    overlap = Fraction(sum(a * b for a, b in zip(left, right)), 4)
    assert overlap == Fraction(1, 2)
    eigenvalues = ((1 + overlap) / 2, (1 - overlap) / 2)
    assert eigenvalues == (Fraction(3, 4), Fraction(1, 4))
    assert eigenvalues[0] * eigenvalues[1] == Fraction(3, 16)


if __name__ == "__main__":
    for n in (0, 1, 12, 128):
        check_phases(n)
    check_target_entanglement()
