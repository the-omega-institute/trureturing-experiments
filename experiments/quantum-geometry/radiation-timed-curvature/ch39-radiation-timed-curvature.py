#!/usr/bin/env python3
"""Replay the time-band window and near-null Sobolev estimates."""

from fractions import Fraction
from math import pi, sin


def union_of_windows(spatial_frequency, half_width):
    if spatial_frequency <= half_width:
        return [(-spatial_frequency - half_width, spatial_frequency + half_width)]
    return [(-spatial_frequency - half_width, -spatial_frequency + half_width),
            (spatial_frequency - half_width, spatial_frequency + half_width)]


def temporal_power(temporal_frequency, duration):
    # Unitary Fourier power of 1/sqrt(T) times the indicator of a T-length interval.
    argument = temporal_frequency * duration / 2
    sinc = sin(argument) / argument if argument else 1.0
    return duration * sinc**2 / (2 * pi)


def check_windows():
    for duration in (0.5, 1.0, 3.0):
        half_width = pi / (4 * duration)
        for center in (0, half_width / 2, half_width, 2 * half_width, 10 * half_width):
            windows = union_of_windows(center, half_width)
            length = sum(right - left for left, right in windows)
            assert length <= 4 * half_width + 1e-12
            mass = 0.0
            for left, right in windows:
                step = (right - left) / 1000
                mass += step * sum(temporal_power(left + (i + 0.5) * step, duration) for i in range(1000))
            assert 0.0 < mass < 0.5
    print("The normalized time-band profile passes overlapping and disjoint cone-window checks.")


def check_multiplier():
    gap = Fraction(3, 4)
    axis = [Fraction(0), gap / 2, gap, gap * 2, Fraction(20)]
    for temporal in axis:
        for spatial in axis:
            if abs(temporal - spatial) < gap:
                continue
            weight = abs(temporal**2 - spatial**2) / (temporal**2 + spatial**2)
            assert weight >= gap / (gap + 2 * spatial)
    for frequency in map(Fraction, (10, 100, 1000)):
        for offset in (-1, 1):
            temporal = frequency + offset
            weight = abs(temporal**2 - frequency**2) / (temporal**2 + frequency**2)
            assert Fraction(1, 2) <= frequency * weight <= 2
    print("The rational multiplier bound holds outside the cone windows and loses one derivative on both sides.")


if __name__ == "__main__":
    check_windows()
    check_multiplier()
