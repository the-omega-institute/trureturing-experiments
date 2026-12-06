"""Certify the local phase mixture and finite-budget coherent Ramsey crossover."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def check_triangle():
    visibility = Q(4, 5)
    loss = 1 - visibility
    vertex_real = 2 * visibility - 1
    vertex_imag = Q(4, 5)
    assert vertex_real**2 + vertex_imag**2 == 1
    assert vertex_imag**2 == 4 * visibility * loss

    # The relative phase is twice arctan(t), with rational coordinates.
    tangent = Q(1, 20)
    angle_lower = 2 * (tangent - tangent**3 / 3)
    angle_upper = 2 * tangent
    assert angle_upper**2 <= loss / 16
    cosine = (1 - tangent**2) / (1 + tangent**2)
    sine_magnitude = 2 * tangent / (1 + tangent**2)
    assert cosine**2 + sine_magnitude**2 == 1

    reference = (Q(1, 2), Q(1, 4), Q(1, 4))
    for sine in (-sine_magnitude, Q(0), sine_magnitude):
        chosen_cosine = cosine if sine else Q(1)
        center = Q(1, 2) - visibility * (1 - chosen_cosine) / (2 * loss)
        imbalance = visibility * sine / vertex_imag
        weights = center, (1 - center + imbalance) / 2, (1 - center - imbalance) / 2
        assert min(weights) > 0 and sum(weights) == 1
        assert weights[0] + (weights[1] + weights[2]) * vertex_real == visibility * chosen_cosine
        assert (weights[1] - weights[2]) * vertex_imag == visibility * sine
        chi_squared = sum((weight - origin)**2 / origin for weight, origin in zip(weights, reference))
        assert chi_squared == 4 * (center - Q(1, 2))**2 + 2 * imbalance**2
        if sine:
            assert 0 < chi_squared < angle_lower**2 / loss
        else:
            assert weights == reference and chi_squared == 0
    print("The three phase channels reproduce the noisy channel and certify the entropy majorant.")


def check_budget(visibility, per_setting, expected_block, expected_limited):
    confidence_parameter = 16
    localization_limit = per_setting // (1024 * (confidence_parameter + 1))
    assert localization_limit >= 1
    loss = 1 - visibility
    contrast_limit = int(1 / (2 * loss)) if loss else localization_limit
    max_block = min(localization_limit, contrast_limit)
    stages = max_block.bit_length() - 1
    largest_block = 1 << stages
    assert max_block // 2 < largest_block <= max_block
    assert largest_block == expected_block
    assert (contrast_limit < localization_limit) == expected_limited
    assert 1 - largest_block * loss >= Q(1, 2)
    # e > 2 gives a rational sufficient bound on the localization and
    # refinement failure probabilities at forty settings.
    assert Q(320 + 160, 2**confidence_parameter) < Q(1, 20)

    localization = 256 * sum((confidence_parameter + stages - j) * 2**j for j in range(stages + 1))
    assert localization == 256 * (
        (2 * confidence_parameter + 2) * largest_block - (confidence_parameter + stages + 2)
    )
    assert localization <= 512 * (confidence_parameter + 1) * largest_block <= per_setting / 2
    repetitions = per_setting // (4 * largest_block)
    refinement = 2 * repetitions * largest_block
    assert refinement <= per_setting / 2
    assert localization + refinement <= per_setting
    assert repetitions >= 256 * (confidence_parameter + 1)
    assert Q(2 * confidence_parameter, repetitions) <= Q(1, 64)
    if expected_limited:
        assert largest_block <= 1 / (2 * loss) < 2 * largest_block
    else:
        assert largest_block <= localization_limit < 2 * largest_block

    mode = "contrast limited" if expected_limited else "budget limited"
    print(f"v={visibility}: {mode}, M={largest_block}, refinement blocks per quadrature={repetitions}.")


def main():
    check_triangle()
    budget = 1 << 24
    check_budget(Q(1) - Q(1, 2**30), budget, 512, False)
    check_budget(Q(63, 64), budget, 32, True)
    check_budget(Q(1), budget, 512, False)
    check_budget(Q(1, 2), budget, 1, True)

    ramsey = run_path(str(
        Path(__file__).resolve().parent.parent
        / "ramsey-timelike-curvature/ch39-ramsey-timelike-curvature.py"
    ))
    for scale in (Q(1, 64), Q(1, 128)):
        lower, upper = ramsey["proper_time_bounds"](scale)
        assert 7 * scale**3 < scale - upper <= scale - lower < 9 * scale**3
    print("The two exact timelike scales retain the cubic proper-time signal.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
