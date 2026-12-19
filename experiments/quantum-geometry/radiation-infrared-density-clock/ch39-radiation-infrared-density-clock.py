"""Replay the density-clock coefficients and the rank of the source moments."""

from fractions import Fraction as F
from hashlib import sha256
import math
from pathlib import Path
import sys


def verify_moment_rank():
    # Use A=2 and three radii with rational quarter-power proper times.
    rows = []
    for root in map(F, (3, 5, 7)):
        source = root**2
        prefactor = -2 / root
        b0 = prefactor * (F(2, 5) + F(1, 360) / source**3)
        b2 = prefactor * (F(2, 5) * source**2 - F(1, 3) + F(1, 360) / source)
        rows.append((16 * root + b0, root, b2))
    (a, b, c), (d, e, f), (g, h, i) = rows
    determinant = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    assert determinant != 0

    first = [rows[1][0], -rows[0][0], F(0)]
    second = [rows[2][0], F(0), -rows[0][0]]
    outputs = []
    for weights in (first, second):
        actual = [sum(weight * row[col] for weight, row in zip(weights, rows, strict=True))
                  for col in range(3)]
        assert actual[0] == 0
        outputs.append(actual[1:])
    assert outputs[0][0] * outputs[1][1] != outputs[0][1] * outputs[1][0]


def verify_clock():
    start, amplitude, subleading, mass = 1.0, 1.3, -0.37, 0.23

    def moments(time):
        first = mass - amplitude / time - (2 / 3) * subleading / time**1.5
        second = amplitude * math.log(time / start) + 2 * subleading * (1 - time**-0.5)
        return first, second

    def clock(time):
        first, second = moments(time)
        return second - time * first

    for time in (13.0, 70.0, 400.0):
        expansion = mass / (2 * time) - amplitude / (2 * time**2)
        actual = moments(time)[0] / (2 * time)
        assert math.isclose(time**2.5 * (actual - expansion), -subleading / 3, abs_tol=1e-11)
        normalized_time = clock(time) + mass * time - amplitude * math.log(time / start)
        assert math.isclose(normalized_time, amplitude + 2 * subleading
                            - (4 / 3) * subleading / math.sqrt(time), abs_tol=1e-12)
        factor = 3
        delta = clock(factor * time) - clock(time) + mass * (factor - 1) * time
        predicted = amplitude * math.log(factor)
        assert math.isclose((delta - predicted) * math.sqrt(time),
                            (4 / 3) * subleading * (1 - 1 / math.sqrt(factor)), abs_tol=1e-12)


def main():
    root = Path(__file__).resolve().parent.parent
    paths = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 3 else [
        root / "radiation-compatible-clock" / "README.md",
        root / "radiation-exact-compatible-decay" / "README.md",
    ]
    for path, digest in zip(paths, ("424ab2d02294967a5f1dd7e8c2f02b3595f4decf9318aca6c56ce6aa046bd28d", "3ad72e4495ff3579d47834c77cb7b1a8fcd6b6ba633e2dcac6099eba56a0b9bb"), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_moment_rank()
    verify_clock()
    print("Independent density-clock moments and late elapsed-time coefficients passed")


if __name__ == "__main__":
    main()
