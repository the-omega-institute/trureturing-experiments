"""Replay the transverse stress contractions and the radial sign constraint."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def verify_stress_contractions():
    time_mixed = Fraction(-3, 5)
    transverse = Fraction(7, 4)
    longitudinal = Fraction(11, 3)
    mixed = (
        (time_mixed, Fraction(2), 0, 0),
        (Fraction(-2), longitudinal, 0, 0),
        (0, 0, transverse, 0),
        (0, 0, 0, transverse),
    )
    shear = mixed[2][2] * mixed[3][3] + mixed[2][3] * mixed[3][2]
    assert shear == transverse**2

    def noise(left, right):
        projected = sum(left[i] * mixed[i][j] * right[j] for i in range(4) for j in range(4))
        return 2 * projected**2

    plus, minus, orthogonal = (1, 0, 1, 0), (1, 0, -1, 0), (1, 0, 0, 1)
    assert noise(plus, plus) == 2 * (time_mixed + transverse)**2
    assert noise(plus, minus) == 2 * (time_mixed - transverse)**2
    assert noise(plus, orthogonal) == 2 * time_mixed**2
    assert (noise(plus, plus) + noise(plus, minus) - 2 * noise(plus, orthogonal)) / 4 == shear


def verify_mixed_constraint():
    gamma, c, d = Fraction(1, 360), Fraction(2, 9), Fraction(-4, 3)
    time = Fraction(7, 2)
    delta = Fraction(1, 2)
    step = Fraction(1, 20)
    assert 3 < time and time + delta + step < 5

    def j_prime(at):
        return 2 * c * at + d + 2 * gamma / at**3

    # At fixed t, the mixed derivative of delta L(t) is affine in delta.
    first, second = Fraction(7, 5), Fraction(-5, 9)
    def affine(distance):
        return first + distance * second

    def second_difference(function):
        return function(delta + step) - 2 * function(delta) + function(delta - step)

    assert second_difference(affine) == 0
    observed = second_difference(lambda distance: 4 * j_prime(time + distance))
    expected = 8 * gamma * (
        1 / (time + delta + step)**3 - 2 / (time + delta)**3 + 1 / (time + delta - step)**3
    )
    assert observed == expected and observed > 0


def main():
    root = Path(__file__).resolve().parent.parent
    slugs = (
        'radiation-causal-weyl-observation',
        'radiation-wick-square-observation',
        'radiation-infrared-anomaly-cancellation',
    )
    digests = (
        '00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b',
        'ddceb6fb98c277520f06150a1b37f880acc0df9d73c499968f53b2e880c3ddb8',
        '88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62',
    )
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / 'README.md' for slug in slugs]
    for path, digest in zip(paths, digests, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_stress_contractions()
    verify_mixed_constraint()
    print('Transverse shear, three null projections and radial sign constraint passed')


if __name__ == '__main__':
    main()
