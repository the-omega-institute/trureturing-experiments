"""Replay the pooled physical marginal certificate with rational arithmetic."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


def pooled_floor(mass, latitude):
    return 2 * mass - 12 - Q(40, 3) * (3 - mass / 5)**2 + Q(5, 6) * latitude**2


def check_pooled_trace():
    directory = Path(__file__).resolve().parent
    expected_extension = "8c539e8895624fd597f7ce13c81bb632245f118b4d5e340745a4c1166da36798"
    assert sha256((directory / "wide-tail-extension.py").read_bytes()).hexdigest() == expected_extension

    for ones in range(6):
        e2 = ones * (ones - 1) // 2
        score = 2 * e2 - 4 * ones + 6
        minor_gap = e2 - ones + 1
        assert score == (ones - 2) * (ones - 3) >= 0
        assert minor_gap == (ones - 1) * (ones - 2) // 2 >= 0

    plane_dim, dimension = 2, 5
    haar_moments = (Q(1), Q(plane_dim, dimension),
                    Q(plane_dim * (plane_dim + 1), dimension * (dimension + 1)))
    quadrature = (Q(1, 10), Q(9, 10))
    for degree, moment in enumerate(haar_moments):
        assert quadrature[0] + quadrature[1] * Q(1, 3)**degree == moment

    moment_scale = Q(1, dimension * (dimension + 1))
    assert 2 * 10 * moment_scale * Q(5, 4) == Q(5, 6)

    mass, latitude = Q(1429, 100), Q(147, 500)
    assert 0 < mass / 5 <= 3 and latitude >= 0
    lower_bound = pooled_floor(mass, latitude)
    assert lower_bound == Q(4914953, 300000)
    assert lower_bound - Q(819, 50) == Q(953, 300000) > 0


if __name__ == "__main__":
    check_pooled_trace()
    print("Exact pooled physical marginal trace certificate verified.")
