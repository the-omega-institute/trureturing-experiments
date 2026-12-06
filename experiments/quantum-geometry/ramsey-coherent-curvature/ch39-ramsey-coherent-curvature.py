"""Replay the coherent clock budget and phase unwrapping with rational bounds."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


ramsey = run_path(str(
    Path(__file__).resolve().parents[1]
    / "ramsey-timelike-curvature"
    / "ch39-ramsey-timelike-curvature.py"
))


def atan_bounds(x, terms):
    partial = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    successor = partial + (-1) ** terms * x ** (2 * terms + 1) / (2 * terms + 1)
    return min(partial, successor), max(partial, successor)


def pi_bounds():
    # Machin's identity and alternating-series enclosures.
    a_lo, a_hi = atan_bounds(Fraction(1, 5), 11)
    b_lo, b_hi = atan_bounds(Fraction(1, 239), 4)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


def phase_lift(measured, predicted):
    """Select a nearest lift of a circular angle in turns."""
    return measured + round(predicted - measured)


def check():
    largest_stage = 20
    confidence_parameter = 16
    confidence_failure = Fraction(1, 20)
    # e > 2 gives a conservative bound for the geometric sum.
    assert Fraction(320, 2**confidence_parameter) < confidence_failure
    blocks = [32 * (confidence_parameter + largest_stage - j) for j in range(largest_stage + 1)]
    count = 2 * sum(repetitions * 2**j for j, repetitions in enumerate(blocks))
    assert count == 64 * (
        (2 * confidence_parameter + 2) * 2**largest_stage
        - confidence_parameter - largest_stage - 2
    )

    lower_pi, upper_pi = pi_bounds()
    assert 3 < lower_pi < upper_pi < Fraction(22, 7)
    h = Fraction(1, 64)
    for scale, distinguishing_block in ((h, 2**16), (h / 2, 2**19)):
        lower_time, upper_time = ramsey["proper_time_bounds"](scale)
        phase_lo, phase_hi = lower_time - scale, upper_time - scale
        assert -9 * scale**3 < phase_lo < phase_hi < -7 * scale**3

        # The single-block trace distance is increasing on this subinterval.
        assert Fraction(7, 4) < -distinguishing_block * phase_hi
        assert -distinguishing_block * phase_lo < Fraction(9, 4) < lower_pi
        assert ramsey["sine_bounds"](Fraction(7, 8))[0] > Fraction(3, 4)

        theta_lo = phase_lo / (2 * lower_pi)
        theta_hi = phase_hi / (2 * upper_pi)
        midpoint = (theta_lo + theta_hi) / 2
        estimate = None
        for stage in range(largest_stage + 1):
            block_size = 2**stage
            perturbation = Fraction((-1) ** stage, 32)
            signal = midpoint * block_size + perturbation
            assert max(abs(signal - endpoint * block_size) for endpoint in (theta_lo, theta_hi)) < Fraction(1, 12)
            circular = phase_lift(signal, 0)
            estimate = circular if estimate is None else phase_lift(circular, 2 * estimate)
            assert estimate == signal
        assert circular != estimate
        if scale == h / 2:
            assert circular > 0
        recovered = estimate / 2**largest_stage
        radius = Fraction(1, 12 * 2**largest_stage)
        assert recovered - radius < theta_lo < theta_hi < recovered + radius < 0
        print(f"Scale {scale} unwraps the aliased largest-block angle and certifies a negative phase.")

    print(f"Clock count per setting {count}. Confidence at least 95% under the stipulated phase model.")


if __name__ == "__main__":
    check()
