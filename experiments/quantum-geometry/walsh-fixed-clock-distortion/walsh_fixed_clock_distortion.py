"""Certify fixed-distortion clock pairs and enclose their information rates."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


def atanh_over_radius(radius_squared, terms=384):
    """Enclose atanh(r) / r by a positive power series in r squared."""
    assert 0 <= radius_squared < 1
    term, lower = Fraction(1), Fraction(0)
    for index in range(terms):
        lower += term / (2 * index + 1)
        term *= radius_squared
    tail = term / ((2 * terms + 1) * (1 - radius_squared))
    return lower, lower + tail


def outward_decimal(interval, places=10):
    scale = 10**places
    lower = interval[0] * scale
    upper = interval[1] * scale
    lower_units = lower.numerator // lower.denominator
    upper_units = -(-upper.numerator // upper.denominator)
    assert 0 <= lower_units <= upper_units
    return "[" + ", ".join(
        f"{units // scale}.{units % scale:0{places}d}" for units in (lower_units, upper_units)
    ) + "]"


def verify(screen_offset, clock):
    Gaussian = clock["Gaussian"]
    adjoint, congruence = clock["adjoint"], clock["congruence"]
    determinant, hermitian, shear = clock["determinant"], clock["hermitian"], clock["shear"]

    base = hermitian(Fraction(1), Gaussian(), Fraction(3, 4))
    first, second = (
        congruence(adjoint(shear(Gaussian(x, -screen_offset))), base)
        for x in (Fraction(1, 2), -Fraction(1, 2))
    )
    common_trace = 2 + screen_offset**2
    for carried in (first, second):
        assert carried[0][0].real > 0
        assert determinant(carried) == Gaussian(Fraction(3, 4))
        assert carried[0][0] + carried[1][1] == Gaussian(common_trace)

    # The two positive generalized eigenvalues are 3 and 1/3.
    # They are distinct and the pencil has degree two.
    for root in (Fraction(1, 3), Fraction(3)):
        pencil = tuple(
            tuple(right - left.scale(root) for left, right in zip(row0, row1))
            for row0, row1 in zip(first, second)
        )
        assert determinant(pencil) == Gaussian()
    q = Fraction(3) + Fraction(1, 3) - 2
    odds = Fraction(3)  # P/Q at pinching strength 1/2.
    assert q == odds + 1 / odds - 2 == Fraction(4, 3)

    bloch_vectors = tuple(
        tuple(component / common_trace for component in (
            2 * matrix[0][1].real, -2 * matrix[0][1].imag,
            matrix[0][0].real - matrix[1][1].real,
        ))
        for matrix in (first, second)
    )
    radius_squared = 1 - 3 / common_trace**2
    assert all(sum(component**2 for component in vector) == radius_squared
               for vector in bloch_vectors)
    dot = sum(left * right for left, right in zip(*bloch_vectors))
    assert q * (1 - radius_squared) == 2 * (radius_squared - dot)
    assert (2 * radius_squared == radius_squared - dot) == (screen_offset == 0)

    low, high = atanh_over_radius(radius_squared)
    mean_factor = radius_squared - dot
    square_factor = sum((left - right)**2 for left, right in zip(*bloch_vectors))
    assert 2 * mean_factor == square_factor == q * (1 - radius_squared)
    entropy = mean_factor * low, mean_factor * high
    variance_factor = square_factor - mean_factor**2
    variance = variance_factor * low**2, variance_factor * high**2
    for bounds in (entropy, variance):
        assert 0 < bounds[0] < bounds[1] and bounds[1] - bounds[0] < Fraction(1, 10**11)
    return common_trace, radius_squared, entropy, variance


def main():
    parent = Path(__file__).resolve().parent.parent
    clock = run_path(str(parent / "null-holonomy-clock/ch39-null-holonomy-clock.py"))
    previous_entropy = None
    midpoint_variance = None
    for screen_offset in map(Fraction, (0, 1, 2)):
        trace, radius_squared, entropy, variance = verify(screen_offset, clock)
        if previous_entropy is not None:
            assert entropy[1] < previous_entropy[0]
        previous_entropy = entropy
        if screen_offset == 0:
            midpoint_variance = variance
        if screen_offset == 2:
            assert variance[1] < midpoint_variance[0]
        print(f"x={screen_offset} trace={trace} r²={radius_squared} q=4/3")
        print(f"  D ∈ {outward_decimal(entropy)}, V ∈ {outward_decimal(variance)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
