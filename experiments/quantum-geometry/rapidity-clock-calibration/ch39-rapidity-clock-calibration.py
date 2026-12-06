"""Certify the sharp bounded-error calibration with rational marked tangents."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


calibration = run_path(str(
    Path(__file__).resolve().parents[1]
    / "parallel-clock-calibration"
    / "ch39-parallel-clock-calibration.py"
))
bilinear = calibration["bilinear"]


def check():
    metric = ((0, 0, 0, -1), (0, 1, 0, 0), (0, 0, 1, 0), (-1, 0, 0, 0))
    observer = (Fraction(1, 2), 0, 0, 1)
    axis = (-Fraction(1, 2), 0, 0, 1)
    cosh, sinh = Fraction(5, 4), Fraction(3, 4)
    assert bilinear(metric, observer, observer) == -1
    assert bilinear(metric, axis, axis) == 1
    assert bilinear(metric, observer, axis) == 0

    tangents = [
        tuple(cosh * u + sign * sinh * e for u, e in zip(observer, axis))
        for sign in (-1, 1)
    ]
    assert tangents == [(1, 0, 0, Fraction(1, 2)), (Fraction(1, 4), 0, 0, 2)]
    for tangent in tangents:
        assert bilinear(metric, tangent, tangent) == -1
        assert bilinear(metric, observer, tangent) == -cosh
    low, high = (tangent[3] ** 2 for tangent in tangents)
    assert (low, high) == (Fraction(1, 4), 4)

    alpha, beta, error = 2, Fraction(1, 4), Fraction(1, 20)
    delta_beta = 2 * error / (high - low)
    delta_alpha = (high + low) * error / (high - low)
    assert (delta_alpha, delta_beta) == (Fraction(17, 300), Fraction(2, 75))
    assert delta_alpha - delta_beta * low == error
    assert delta_alpha - delta_beta * high == -error

    for direction in (-1, 1):
        alternate_alpha = alpha + direction * delta_alpha
        alternate_beta = beta + direction * delta_beta
        assert alternate_alpha > 0
        assert min(alternate_alpha - alternate_beta * x for x in (low, high)) > 0
        left, right = (alternate_alpha - alternate_beta * x for x in (low, high))
        assert (left, right) == (
            alpha - beta * low + direction * error,
            alpha - beta * high - direction * error,
        )
        assert (left - right) / (high - low) == alternate_beta
        assert (high * left - low * right) / (high - low) == alternate_alpha

    # The interpolant takes values in [-error, error] for every allowed sensitivity.
    assert -delta_beta == -2 * error / (high - low)
    print(f"Opposed boosts give sharp alpha error {delta_alpha} and beta error {delta_beta}.")


if __name__ == "__main__":
    check()
