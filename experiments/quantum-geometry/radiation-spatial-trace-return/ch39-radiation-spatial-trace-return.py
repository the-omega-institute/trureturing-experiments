"""Exact fixtures for the late free-mode equation and Cauchy jump."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


PINS = (
    ("wick.md", "651868452487283c291a4e6d645f2c96d21b44e833bdd9505543d580dee57daf"),
    ("stress.md", "55420161ce11a5e14bf9e92c8420e77f6570c1ecfb31aef267de445aae706f01"),
)


def main(arguments):
    paths = tuple(map(Path, arguments)) if arguments else tuple(
        Path(__file__).resolve().parent / "pinned" / name for name, _ in PINS
    )
    if len(paths) != len(PINS):
        raise SystemExit("Supply the pinned spatial Wick and off-pulse stress READMEs.")
    for path, (_, expected) in zip(paths, PINS):
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit(f"{path} does not match the pinned source.")

    # At t=4, use B=2t^3−3t+1 to verify the radial time conjugation.
    t = Q(4)
    value = 2 * t**3 - 3 * t + 1
    first, second = 6 * t**2 - 3, 12 * t
    divided = value / t
    divided_first = first / t - value / t**2
    divided_second = second / t - 2 * first / t**2 + 2 * value / t**3
    assert divided_second + 2 * divided_first / t == 12
    for k in (Q(0), Q(3, 2)):
        assert divided_second + 2 * divided_first / t + k**2 * divided == (second + k**2 * value) / t
        # Write B=F/t and f=B/t, suppressing the fixed factor A^-2.
        off_pulse_energy = 3 * divided / t**2 + 3 * divided_first / t + k**2 * divided
        assert off_pulse_energy == (3 * first + k**2 * t * value) / t**2
        # The logarithmic derivative of the Gaussian solution is -k²t/3.
        # Evaluate the ODE on its exact local value and logarithmic slope.
        gaussian_value = Q(7, 5)
        gaussian_slope = -k**2 * t * gaussian_value / 3
        physical_value = gaussian_value / t
        physical_slope = gaussian_slope / t - gaussian_value / t**2
        assert 3 * physical_value / t**2 + 3 * physical_slope / t + k**2 * physical_value == 0

    # A derivative-free ODE check at zero frequency: vanishing in the
    # limit first forces the affine slope to zero, then the constant.
    zero_frequency_modes = ((Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(-2)))
    for constant, slope in zero_frequency_modes:
        at_t = constant + slope * t
        at_2t = constant + slope * 2 * t
        assert (at_2t - at_t) / t == slope
        assert 2 * at_t - at_2t == constant

    # For a compact polynomial density near q, subtract its value at q.
    # The remainder is odd on the symmetric interval, so its jump density
    # cancels exactly at reflection-paired samples. The constant jump has
    # factor -2i epsilon / ((q-s)^2+epsilon^2).
    center, epsilon = Q(2), Q(1, 16)
    for displacement in (Q(1, 4), Q(1, 8)):
        def jump_imaginary_part(point):
            density = 3 + 2 * (point - center)
            return -2 * epsilon * density / ((point - center)**2 + epsilon**2)

        paired = jump_imaginary_part(center + displacement) + jump_imaginary_part(center - displacement)
        assert paired == -12 * epsilon / (displacement**2 + epsilon**2)
    assert jump_imaginary_part(center) * epsilon == -6
    print("pinned inputs, late trace and energy equations, and Cauchy jump sign passed")


if __name__ == "__main__":
    main(sys.argv[1:])
