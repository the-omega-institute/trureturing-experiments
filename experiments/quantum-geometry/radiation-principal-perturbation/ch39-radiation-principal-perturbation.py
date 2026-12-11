"""Replay null-packet scaling for variable principal coefficients."""

from cmath import log as complex_log
from fractions import Fraction
from hashlib import sha256
from math import log
from pathlib import Path
import sys


def H(z, c=3.0, mu=1.0):
    return 1 / (0.5 * z * complex_log(z / (mu * mu)) - c)


def verify_translated_symbol():
    a, n = Fraction(2), 128
    examples = (
        (Fraction(1, 5), Fraction(2, 5), 1),
        (Fraction(-7, 10), Fraction(3, 10), -1),
        (Fraction(11, 10), Fraction(-4, 5), 1),
    )
    for tau, k, theta in examples:
        base = (a**2 - tau**2 + k**2, 2 * a * tau)
        increment = (theta * k - tau, a)
        shifted = (a**2 - (tau + n)**2 + (k + n * theta)**2, 2 * a * (tau + n))
        assert shifted == tuple(z + 2 * n * b for z, b in zip(base, increment, strict=True))


def verify_null_witness():
    a = 2.0
    b = 1j * a
    previous_error = 1.0
    wave_amplitudes = []
    for n in (2**12, 2**24, 2**48, 2**96):
        z = a * a + 2 * n * b
        multiplier = H(z)
        scaled = n * log(n) * multiplier * b
        error = abs(scaled - 1)
        assert error < previous_error
        previous_error = error

        # The pure time second derivative produces order n/log(n);
        # the wave principal part cancels the leading null contribution.
        weighted_time = abs((a + 1j * n)**2 * multiplier * b)
        assert abs(weighted_time * log(n) / n - 1) <= 2 * error
        wave_amplitudes.append(abs(z * multiplier * b))
    assert previous_error < 0.04
    assert all(later < earlier for earlier, later in zip(wave_amplitudes, wave_amplitudes[1:]))


def verify_classification():
    # Axial null directions identify the diagonal and time-space coefficients.
    # A rational direction in a coordinate plane tests the remaining mixed term.
    unit_directions = (
        (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1),
        (Fraction(3, 5), Fraction(4, 5), 0),
    )
    for x, y, z in unit_directions:
        assert 1 - x*x - y*y - z*z == 0
    assert any(2 * x != 0 for x, _, _ in unit_directions)
    assert any(x*x - y*y != 0 for x, y, _ in unit_directions)
    assert any(2 * x * y != 0 for x, y, _ in unit_directions)


def main():
    root = Path(__file__).resolve().parent.parent
    paths = [Path(argument) for argument in sys.argv[1:]]
    sources = (
        ("radiation-frozen-spacetime-response", "2913037103ed635fe8cb8c6d6ece2d36a9ef19ec6693899f159aafb5ef655658"),
        ("radiation-near-null-regularity", "8b96c5ff7b2d25bbd64ff26c56a3a6b1bbd087c4fd88dee88324257ca6961ddf"),
    )
    if not paths:
        paths = [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_translated_symbol()
    verify_null_witness()
    verify_classification()
    print("Translated null packet, logarithmic response and null-cone classification passed")


if __name__ == "__main__":
    main()
