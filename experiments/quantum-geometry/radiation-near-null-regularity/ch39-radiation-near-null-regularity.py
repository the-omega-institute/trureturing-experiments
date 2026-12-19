"""Replay null and non-null multiplier scalings of the frozen inverse."""

from hashlib import sha256
from math import log, sqrt
from pathlib import Path
import sys


def response_size(a, c, tau, radius):
    z_real = a * a + radius * radius - tau * tau
    z_imag = 2 * a * tau
    magnitude = sqrt(z_real * z_real + z_imag * z_imag)
    logarithm = log(2 + magnitude)
    return 1 / ((1 + magnitude) * logarithm)


def verify_frequency_scaling():
    a, c = 2.0, 3.0
    previous_null = 0.0
    previous_nonnull = 0.0
    for n in (32, 64, 128, 256, 512):
        null = response_size(a, c, n, n)
        nonnull = response_size(a, c, n, 0)
        assert null < previous_null or previous_null == 0
        assert nonnull < previous_nonnull or previous_nonnull == 0
        previous_null, previous_nonnull = null, nonnull
        # Null packet |z| is O(n), time packet |z| is O(n^2).
        assert null * n * log(n) > 0.01
        assert nonnull * n * n * log(n) > 0.01


def verify_wave_factor():
    a, c = 2.0, 3.0
    for n in (32, 128, 512):
        null = response_size(a, c, n, n)
        nonnull = response_size(a, c, n, 0)
        null_wave = n * null
        nonnull_wave = n * n * nonnull
        assert 0 < null_wave < 2
        assert 0 < nonnull_wave < 2


def main():
    root = Path(__file__).resolve().parent.parent
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "radiation-frozen-spacetime-response" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == "2913037103ed635fe8cb8c6d6ece2d36a9ef19ec6693899f159aafb5ef655658"
    verify_frequency_scaling()
    verify_wave_factor()
    print("Null-packet one-derivative/log loss and off-cone two-derivative scaling passed")


if __name__ == "__main__":
    main()
