"""Replay the source correction, flat prefix and proper cutoff fixtures."""

from fractions import Fraction
from hashlib import sha256
from math import exp
from pathlib import Path
import sys


def verify_source_corrections():
    for amplitude in (Fraction(1, 2), Fraction(1, 8), Fraction(1, 32)):
        base_multiplier, multiplier_order_one = Fraction(3), Fraction(-2, 3)
        base_source, source_order_one = Fraction(-5, 7), Fraction(9, 5)
        multiplier = base_multiplier + amplitude * multiplier_order_one
        source = base_source + amplitude * source_order_one
        residual = amplitude * (multiplier * source - base_multiplier * base_source)
        clock_error = amplitude * multiplier * (source - base_source)
        normalization_error = amplitude * (multiplier - base_multiplier) * base_source
        assert residual == clock_error + normalization_error
        assert clock_error != 0 and normalization_error != 0
        assert abs(residual) <= 6 * amplitude**2


def verify_flat_prefix():
    exponent = 12
    maximum = exponent**exponent * exp(-exponent)
    for radius in (0.02, 0.04, 0.08, 0.125, 0.5):
        onset_factor = exp(-1 / radius)
        assert onset_factor * radius**(-exponent) <= maximum
        for fraction in (0.1, 0.4, 0.9):
            earlier = radius * fraction
            if radius <= 1 / exponent:
                assert exp(-1 / earlier) * earlier**(-exponent) < onset_factor * radius**(-exponent)
        amplitude = 1 / (4 * maximum)
        error = amplitude**2 * onset_factor**2 * radius**(-exponent)
        assert -amplitude * onset_factor + error < -amplitude * onset_factor / 2


def verify_moving_endpoint():
    onset, deadline = Fraction(3), Fraction(5)

    def integrated_scale(time, amplitude):
        return (time**2 - onset**2) / 2 - amplitude * (time - onset)**5 / 5

    proper_cutoff = integrated_scale(deadline, 0)
    for sign in (-1, 1):
        amplitude = sign * Fraction(1, 1000)
        direction = Fraction(sign, 100)
        first_value = integrated_scale(deadline, amplitude)
        second_value = integrated_scale(deadline + direction, amplitude)
        assert min(first_value, second_value) < proper_cutoff < max(first_value, second_value)
        assert (first_value < proper_cutoff) == (sign > 0)


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        'radiation-proper-clock-reconstruction': 'd2c066cc4d9cffc5dd2dc2c2871e270bd6839770d8fe23e3077eeb3f644415c8',
        'radiation-nonlinear-causal-constraint': '88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641',
        'radiation-exact-background-growth': '163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c',
    }
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / 'README.md' for slug in sources]
    for path, digest in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_source_corrections()
    verify_flat_prefix()
    verify_moving_endpoint()
    print('Both source terms, flat prefix and proper cutoff signs passed')


if __name__ == '__main__':
    main()
