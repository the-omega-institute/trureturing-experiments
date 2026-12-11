"""Replay the onset law and the finite-order smoothing of an oscillatory lag."""

from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


def convolution(left, right):
    result = [Fraction(0)] * (len(left) + len(right) - 1)
    for position, value in enumerate(left):
        for offset, weight in enumerate(right):
            result[position + offset] += value * weight
    return result


def verify_onsets():
    profiles = (
        ([0, 0, 1, -2, 1], [0, 3, 1]),
        ([0, 2, -4, 2], [0, 0, 0, -1, 2]),
        ([0, 0, -3, 1, 2], [0, 0, -2, 2]),
    )
    for left, right in profiles:
        left_onset = next(index for index, value in enumerate(left) if value)
        right_onset = next(index for index, value in enumerate(right) if value)
        onset = left_onset + right_onset
        combined = convolution(left, right)
        assert all(value == 0 for value in combined[:onset])
        assert combined[onset] == left[left_onset] * right[right_onset]


def sampled_observation(frequency, readout_time, intervals=16384):
    # Use a polynomial envelope with eight vanishing endpoint jets.
    lower, upper = 0.3, 0.8
    spacing = (upper - lower) / intervals

    def integrand(lag):
        position = (lag - lower) / (upper - lower)
        envelope = max(0.0, 4 * position * (1 - position))**9
        delay = max(readout_time - lag, 0)
        trajectory = delay**9 * math.exp(-delay)
        return envelope * math.cos(frequency * lag) * trajectory

    odd = math.fsum(integrand(lower + index * spacing) for index in range(1, intervals, 2))
    even = math.fsum(integrand(lower + index * spacing) for index in range(2, intervals, 2))
    return spacing * (4 * odd + 2 * even) / 3


def verify_smoothing():
    times = (0.5, 0.72, 1.1, 1.4, 1.6)
    frequencies = (240, 480, 960)
    magnitudes = [
        max(abs(sampled_observation(frequency, time)) for time in times)
        for frequency in frequencies
    ]
    assert magnitudes[0] < 1e-9
    assert magnitudes[1] < magnitudes[0] / 32
    assert magnitudes[2] < magnitudes[1] / 32
    # The modulation itself attains magnitude one at a frequency-dependent
    # point near the center, where the envelope stays close to one.
    for frequency in frequencies:
        lag = math.pi * round(0.55 * frequency / math.pi) / frequency
        position = (lag - 0.3) / 0.5
        assert (4 * position * (1 - position))**9 * abs(math.cos(frequency * lag)) > 0.98


def main():
    root = Path(__file__).resolve().parent.parent
    paths = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 3 else [
        root / "radiation-infrared-anomaly-cancellation" / "README.md",
        root / "radiation-exact-background-growth" / "README.md",
    ]
    hashes = (
        "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62",
        "163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c",
    )
    for path, expected in zip(paths, hashes, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_onsets()
    verify_smoothing()
    print("Exact causal-onset and oscillatory smoothing checks passed")


if __name__ == "__main__":
    main()
