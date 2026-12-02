"""Certify the sharp Fourier degree for the two fixed native difference clocks."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
CLOCK_SOURCE = "ch39-two-fixed-mass-actual-zeros.py"
CLOCK_SHA256 = "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"
FLAVOR_SOURCE = "ch39-two-gauge-zeros-minimal-flavor-character.py"
DEGREE = 254897
ANGLE = ".02380213024"
TOLERANCE = ".001"
ERROR_CAPS = {
    1665780304: (".000998647", ".000609971"),
    2852211511: (".000440956", ".000269287"),
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def main():
    ctx.prec, ctx.cap, ctx.threads = 256, 3, 1
    require(sha256((HERE / CLOCK_SOURCE).read_bytes()).hexdigest() == CLOCK_SHA256,
            "fixed actual-zero certificate digest")
    zeros = run_path(str(HERE / CLOCK_SOURCE))["ZEROS"]
    require(tuple(row[0] for row in zeros) == tuple(ERROR_CAPS), "fixed ordinals")
    difference_boxes = {
        ordinal: arb(difference[0]).union(arb(difference[1]))
        for ordinal, _, _, _, difference, _ in zeros
    }

    model = run_path(str(HERE / FLAVOR_SOURCE))
    probability, cp, reference, amplitude, _ = model["flavor_model"]()
    require(0 < amplitude < 1 and -1 < reference < 1, "six-face coordinates")
    reference_u, reference_j = probability(reference)[0], cp(reference)
    require(reference_u > 0 and reference_j > 0, "nonzero positive reference readings")
    print(f"A={amplitude.str(22)}, c_ref={reference.str(22)}")
    print(f"U_ref={reference_u.str(22)}, J_ref={reference_j.str(22)}")

    # Reuse the published largest-root projection and check its U slope on all cells.
    for i in range(512):
        cell = (arb(i) / 256 - 1).union(arb(i + 1) / 256 - 1)
        require(probability(cell)[1] < -arb(".000912273"), f"U slope on cell {i}")

    # The written comparison proof reduces every smaller degree to this one
    # coordinate bound. The ratio uses the exact decimal endpoint of the first box.
    first_difference = zeros[0][4]
    endpoint = max(abs(Fraction(value)) for value in first_difference)
    angle = Fraction(ANGLE)
    ratio = angle / endpoint
    require(Fraction("254896.64") < ratio < DEGREE and 0 < angle < Fraction(1, 2),
            "strict degree cutoff in exact rational arithmetic")
    two_pi = 2 * arb.pi()
    boundary = amplitude * (two_pi * arb(ANGLE)).cos()
    boundary_deviation = probability(boundary)[0] / reference_u - 1
    require(boundary_deviation < -arb(".0010006829"), "U excludes the lower degrees")
    print(f"angle/|d|_max={(arb(ratio.numerator) / ratio.denominator).str(22)}")
    print(f"cutoff U/U_ref-1={boundary_deviation.str(22)} < -.0010006829")

    for ordinal, difference in difference_boxes.items():
        coordinate = amplitude * (two_pi * DEGREE * difference).cos()
        require(-1 < coordinate < 1, f"coordinate at {ordinal}")
        errors = (abs(probability(coordinate)[0] / reference_u - 1),
                  abs(cp(coordinate) / reference_j - 1))
        caps = ERROR_CAPS[ordinal]
        require(all(error < arb(cap) < arb(TOLERANCE)
                    for error, cap in zip(errors, caps, strict=True)),
                f"full difference-clock box at {ordinal}")
        print(f"{ordinal}: degree*|d|={(DEGREE * abs(difference)).str(18)}")
        print(f"  U relative error {errors[0].str(17)} < {caps[0]}")
        print(f"  J relative error {errors[1].str(17)} < {caps[1]}")
    print(f"sharp degree = {DEGREE}")


if __name__ == "__main__":
    main()
