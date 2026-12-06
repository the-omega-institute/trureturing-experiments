"""Certify the first closed-mode RMS threshold with rational arithmetic."""

from fractions import Fraction
from math import pi, sin, sqrt


def weight(n, r):
    return (n * n - r) * (n * n - r + 4)


def secular_interval(r, last):
    """Tail enclosure for odd harmonics, valid on 9/4 <= r <= 3."""
    assert Fraction(9, 4) <= r <= 3 and last >= 5 and last % 2 == 1
    partial = sum(n * n / weight(n, r) for n in range(1, last + 1, 2))
    center = partial + Fraction(1, 2 * (last + 1))
    error = Fraction(1, 3 * last**3)
    return center - error, center + error


def finite_witness(r, last):
    """Eliminate the first odd coefficient to impose both velocity conditions."""
    tail = {n: n / weight(n, r) for n in range(3, last + 1, 2)}
    coeff = {1: -sum(n * value for n, value in tail.items()), **tail}
    assert sum(n * value for n, value in coeff.items()) == 0
    phase = sum((r - n * n) * value**2 for n, value in coeff.items())
    energy = sum(((r - n * n) * value)**2 for n, value in coeff.items())
    assert 4 * phase > energy > 0
    return coeff, 4 * phase / energy


def time_replay(r, coeff):
    # Midpoint integration on a complete sine grid resolves all products here.
    phase = 0.0
    energy = 0.0
    samples = 256
    assert max(coeff) < samples
    for k in range(samples):
        s = (k + 0.5) / samples
        terms = [(n, v * sin(n * pi * s)) for n, v in coeff.items()]
        position = sum(term for n, term in terms)
        force = pi**2 * sum((r - n * n) * term for n, term in terms)
        phase += force * position
        energy += force**2
    return 4 * pi**2 * phase / energy


if __name__ == "__main__":
    lower = Fraction("2.5935724")
    upper = Fraction("2.5935725")
    assert secular_interval(lower, 1023)[1] < 0
    assert secular_interval(upper, 1023)[0] > 0
    print(f"Certified first endpoint {float(lower):.7f} < r < {float(upper):.7f}")
    print(f"Natural periods per window, approximately {sqrt(float(lower + upper) / 2)/2:.8f}")

    r = Fraction(11, 4)
    coeff, ratio = finite_witness(r, 95)
    numerical = time_replay(float(r), {n: float(v) for n, v in coeff.items()})
    assert abs(float(ratio) - numerical) < 1e-12
    print(f"Both endpoint velocities vanish. At r={r}, RMS ratio {numerical:.12f}")
