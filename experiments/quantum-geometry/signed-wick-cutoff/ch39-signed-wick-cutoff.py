#!/usr/bin/env python3
"""Exact finite-section resolvents for the signed Wick smearing 2 cos x."""

from fractions import Fraction


def scaled_solutions(maximum):
    """After rotating by i^(n-1), solve the real homogeneous recurrence."""
    homogeneous = [Fraction(0), Fraction(1)]
    left_source = [Fraction(1), Fraction(0)]
    for n in range(1, maximum):
        homogeneous.append(homogeneous[n - 1] + homogeneous[n] / n**2)
        left_source.append(left_source[n - 1] + left_source[n] / n**2)
    return homogeneous, left_source


def check_cutoff(cutoff, homogeneous, left_source):
    endpoint = cutoff + 1
    first = left_source[endpoint] / homogeneous[endpoint]
    rotated = [first * homogeneous[n] - left_source[n] for n in range(endpoint + 1)]
    assert rotated[0] == -1 and rotated[endpoint] == 0
    for n in range(1, endpoint):
        assert rotated[n + 1] - rotated[n - 1] == rotated[n] / n**2
    # The coefficient in the original Fourier basis is i^n * rotated[n] / n.
    squared_norm = sum((rotated[n] / n)**2 for n in range(1, endpoint))
    assert squared_norm == first
    return first


def main():
    homogeneous, left_source = scaled_solutions(258)
    even_floor = Fraction(0)
    odd_ceiling = Fraction(1)
    for even_cutoff in (2, 4, 16, 64, 256):
        even = check_cutoff(even_cutoff, homogeneous, left_source)
        odd = check_cutoff(even_cutoff + 1, homogeneous, left_source)
        assert even_floor < even < odd < odd_ceiling
        assert odd - even > Fraction(1, 64)
        endpoint = even_cutoff + 1
        assert (odd - even) * homogeneous[endpoint] * homogeneous[endpoint + 1] == 1
        even_floor = even
        odd_ceiling = odd
        print(f"N={even_cutoff:3d}, {even_cutoff + 1:3d}: diagonal imaginary parts "
              f"{float(even):.9f}, {float(odd):.9f}")


if __name__ == "__main__":
    main()
