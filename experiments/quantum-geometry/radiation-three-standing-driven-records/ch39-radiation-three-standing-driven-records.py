"""Verify exact adjoint-shift reciprocity and finite record composition."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

COMPARISON_SHA = "4b3e2132a346d54b7d2d82f371c1b74e00ef0e8e424d44d7bd36b27704433653"


def inner(left, right):
    return sum(a.conjugate() * b for a, b in zip(left, right, strict=True))


def residual(real_generator, drift, shift_sign, state, derivative):
    return [
        sum((c + shift_sign * 1j * d) * val
            for c, d, val in zip(real_row, drift_row, state, strict=True)) - 1j * dt
        for real_row, drift_row, dt in zip(real_generator, drift, derivative, strict=True)
    ]


def check_cross_reciprocity():
    # Distinct, time-dependent physical reference paths. The matrices are
    # Hermitian and do not commute. All integer components and products
    # fit in the exactly represented binary integer range.
    count = 0
    for time, shift, direction in product(range(-3, 4), (1, 2, 3), (-1, 1)):
        real_generator = ((time, 2j), (-2j, 3))
        drift = ((shift + 2, 1 + 1j), (1 - 1j, shift + 3))
        incoming = (1 + 1j * time**2, 2 * time - 1j)
        incoming_derivative = (2j * time, 2)
        outgoing = (2 + time + 1j, direction * time**2 - 3j * time)
        outgoing_derivative = (1, 2 * direction * time - 3j)
        inc_residual = residual(real_generator, drift, 1, incoming, incoming_derivative)
        out_residual = residual(real_generator, drift, -1, outgoing, outgoing_derivative)
        actual = inner(inc_residual, outgoing) - inner(incoming, out_residual)
        expected = 1j * (inner(incoming_derivative, outgoing) + inner(incoming, outgoing_derivative))
        assert actual == expected
        # A same-sign test would leave an uncanceled damping pairing.
        wrong = residual(real_generator, drift, -1, incoming, incoming_derivative)
        assert inner(wrong, outgoing) - inner(incoming, out_residual) != expected
        count += 1
    print("exact opposite-shift residual identities and same-sign controls", count)


def main():
    parser = ArgumentParser(description=__doc__)
    comparison = Path(__file__).resolve().parent.parent / "radiation-coupled-physical-records"
    parser.add_argument("--comparison", type=Path,
                        default=comparison / "ch39-radiation-coupled-physical-records.py")
    args = parser.parse_args()
    check_cross_reciprocity()
    assert sha256(args.comparison.read_bytes()).hexdigest() == COMPARISON_SHA
    run_path(str(args.comparison))["comparison"]()


if __name__ == "__main__":
    main()
