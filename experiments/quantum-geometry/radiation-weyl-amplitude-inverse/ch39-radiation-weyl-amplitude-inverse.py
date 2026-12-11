"""Replay variance bias, product deconvolution, and exact band separation."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def verify_weighted_products():
    # Integer indices here represent log2 of positive magnitudes.
    mark_masses = {0: Fraction(1, 4), 2: Fraction(1, 8)}
    mark_zero_mass = Fraction(5, 8)
    envelope_volumes = {-1: Fraction(3, 4), 1: Fraction(1, 10)}
    expected = defaultdict(Fraction)
    for mark_exponent, mark_mass in mark_masses.items():
        for envelope_exponent, volume in envelope_volumes.items():
            product_exponent = mark_exponent + envelope_exponent
            expected[product_exponent] += Fraction(4)**product_exponent * mark_mass * volume

    mark_bias = {i: p * Fraction(4)**i for i, p in mark_masses.items()}
    envelope_bias = {i: v * Fraction(4)**i for i, v in envelope_volumes.items()}
    convolution = defaultdict(Fraction)
    for i, mass in mark_bias.items():
        for j, weight in envelope_bias.items():
            convolution[i + j] += mass * weight
    assert dict(convolution) == dict(expected)

    # Deconvolve this atomic fixture, combining the coincident products.
    minimum = min(envelope_bias)
    residual = dict(convolution)
    recovered = {}
    while residual:
        left = min(residual)
        exponent = left - minimum
        mass = residual[left] / envelope_bias[minimum]
        recovered[exponent] = mass / Fraction(4)**exponent
        for index, weight in envelope_bias.items():
            key = exponent + index
            pending = residual.get(key, Fraction(0)) - mass * weight
            if pending:
                residual[key] = pending
            else:
                residual.pop(key, None)

    assert recovered == mark_masses
    assert 1 - sum(recovered.values()) == mark_zero_mass


def verify_first_visible_amplitude():
    cutoff, width = Fraction(3), Fraction(2)
    envelope = ((Fraction(2), Fraction(1, 3)), (Fraction(-3, 2), Fraction(7, 8)))
    maximum = max(abs(value) for value, _ in envelope)
    threshold = cutoff / maximum

    def positive_lobe(argument):
        x = abs(argument) - cutoff
        return x**2 * (width - x)**2 if 0 < x < width else Fraction(0)

    def difference(amplitude):
        return sum(volume * positive_lobe(amplitude * value) for value, volume in envelope)

    assert difference(0) == difference(threshold / 2) == difference(threshold) == 0
    for excess in (Fraction(1, 128), Fraction(1, 32), Fraction(1, 2)):
        assert threshold + excess < (cutoff + width) / maximum
        assert difference(threshold + excess) > 0
        assert difference(-threshold - excess) == difference(threshold + excess)


def main():
    root = Path(__file__).resolve().parent.parent
    pins = {
        "radiation-clustering-weyl-indeterminacy": "a63b98a013e5bb72c9fd6aa9fec80180c41f0591adb60dcfb7d4278152742601",
        "radiation-nongaussian-weyl-moment-indeterminacy": "0b747641b2115f5a5e3e83273e6fa1713b3b6fd5c6cdd43f6c9f562c965b9f98",
    }
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / "README.md" for slug in pins]
    for path, expected in zip(paths, pins.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_weighted_products()
    verify_first_visible_amplitude()
    print("Variance bias, zero-atom recovery, and exact amplitude threshold passed")


if __name__ == "__main__":
    main()
