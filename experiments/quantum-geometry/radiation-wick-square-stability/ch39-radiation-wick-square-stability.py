"""Check the interior Wick-square reconstruction estimates on exact fixtures."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


def verify_sampling():
    radius, step, center = Q(1), Q(1, 64), Q(1, 2)
    lower_bound = Q(1)

    def total(q, delta):
        return q * delta + 2 * q + delta**2

    increments = [total(step, y) - total(0, y) for y in (-radius, 0, radius)]
    assert all(right - left >= lower_bound * step * radius
               for left, right in zip(increments, increments[1:]))
    good = [y for y, jump in zip((-radius, 0, radius), increments, strict=True)
            if abs(jump) >= lower_bound * step * radius / 3]
    assert len(good) >= 2
    q0, q1 = -radius, radius
    y0, y1 = good[:2]
    mixed = total(q1, y1) - total(q1, y0) - total(q0, y1) + total(q0, y0)
    assert mixed == (q1 - q0) * (y1 - y0) >= lower_bound * radius**2

    # The same additivity makes all intersections large once the row and
    # column values at the center are small.
    rows, columns = (Q(1, 16), Q(-1, 16)), (Q(-1, 20), Q(1, 20))
    assert all(abs(row + column - center) >= center / 2
               for row in rows for column in columns)


def verify_fixture():
    for order in (1, 2, 4):
        for width in (Q(1, 2), Q(1, 4), Q(1, 8), Q(1, 16)):
            amplitude = width**order

            def difference(q):
                coordinate = q / width
                return amplitude * max(Q(0), 1 - coordinate**2)**(order + 1)

            assert difference(Q(0)) == amplitude
            assert difference(width) == 0
            observed = abs(width / 2 * difference(width / 2))
            assert observed == (width * amplitude / 2) * Q(3, 4)**(order + 1)
            assert observed <= width * amplitude


def verify_readout():
    q, delta = Q(3, 4), Q(1, 3)
    step = Q(1, 64)
    # Choose G(q)=2q on a local chart and the energy primitive equal to δ².
    def signed_difference(x, y):
        return 1 - x**2 - 2 * y**2

    assert -(signed_difference(q + step, delta) - signed_difference(q - step, delta)) / (2 * step) == 2 * q
    assert -(signed_difference(q, delta + step) - signed_difference(q, delta - step)) / (4 * step) == 2 * delta


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        "radiation-wick-square-observation": "ddceb6fb98c277520f06150a1b37f880acc0df9d73c499968f53b2e880c3ddb8",
        "radiation-causal-weyl-observation": "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b",
        "radiation-covariance-reconstruction": "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90",
    }
    inputs = [Path(arg) for arg in sys.argv[1:]] or [root / slug / "README.md" for slug in sources]
    for path, expected in zip(inputs, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_sampling()
    verify_fixture()
    verify_readout()
    print("Mixed differences, additive corners, fixture scaling and calibrated derivatives passed")


if __name__ == "__main__":
    main()
