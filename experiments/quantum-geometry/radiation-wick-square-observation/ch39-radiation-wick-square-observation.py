"""Check the connected Wick pair factor and the exact mixed sign constraint."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def verify_wick_factor():
    first, second, cross = Fraction(2), Fraction(3), Fraction(-1, 2)
    assert first * second > cross**2
    covariance = ((first, cross), (cross, second))
    slots = (0, 0, 1, 1)
    complete_moment = sum(
        covariance[slots[0]][slots[index]]
        * covariance[slots[others[0]]][slots[others[1]]]
        for index in (1, 2, 3)
        for others in ([other for other in (1, 2, 3) if other != index],)
    )
    assert complete_moment - first * second == 2 * cross**2


def verify_mixed_constraint():
    # Choose a late profile whose first derivative vanishes at one upper endpoint.
    gamma, c, d = Fraction(1, 360), Fraction(0), -Fraction(2, 360 * 5**3)

    def late(v):
        return c * v**2 + d * v - gamma / v**2

    def primitive(v):
        return c * v**3 / 3 + d * v**2 / 2 + gamma / v

    def scaled_covariance(q, delta, stationary_cubic):
        return 1 / (2 * delta) + stationary_cubic * delta**3 + primitive(q + 2 * delta) - primitive(q)

    def rectangle_difference(q0, q1, delta0, delta1, coefficient):
        return (
            scaled_covariance(q1, delta1, coefficient)
            - scaled_covariance(q0, delta1, coefficient)
            - scaled_covariance(q1, delta0, coefficient)
            + scaled_covariance(q0, delta0, coefficient)
        )

    assert 2 * c * 5 + d + 2 * gamma / 5**3 == 0
    # The accessible chart has s_*=3, T=8. Two different stationary terms
    # cannot cancel the same nonzero mixed rectangle of the late profile.
    q0, q1, delta0, delta1 = Fraction(4), Fraction(17, 4), Fraction(1), Fraction(9, 8)
    assert q0 + delta0 > 3 and q1 + 2 * delta1 < 8
    upper_right, upper_left = q1 + 2 * delta1, q0 + 2 * delta1
    lower_right, lower_left = q1 + 2 * delta0, q0 + 2 * delta0
    expected = primitive(upper_right) - primitive(upper_left) - primitive(lower_right) + primitive(lower_left)
    assert late(upper_right) < late(upper_left)
    assert expected < 0
    first = rectangle_difference(q0, q1, delta0, delta1, Fraction(0))
    second = rectangle_difference(q0, q1, delta0, delta1, Fraction(-7, 10))
    assert first == second == expected
    assert first + second != 0


def main():
    root = Path(__file__).resolve().parent.parent
    paths = [Path(arg) for arg in sys.argv[1:]] or [
        root / "radiation-causal-weyl-observation" / "README.md",
        root / "radiation-infrared-anomaly-cancellation" / "README.md",
    ]
    expected = (
        "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b",
        "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62",
    )
    for path, digest in zip(paths, expected, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_wick_factor()
    verify_mixed_constraint()
    print("Connected Wick factor and exact mixed sign constraint passed")


if __name__ == "__main__":
    main()
