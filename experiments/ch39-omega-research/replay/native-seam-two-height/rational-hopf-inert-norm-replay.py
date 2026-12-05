"""Check rational Hopf lifts and the two bounded-height gap witnesses."""

from fractions import Fraction as F
from math import gcd
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
multiply, conjugate = native["multiply"], native["conjugate"]
identity, axis = native["UNIT"], native["AXIS"]


def norm(point):
    return sum(x*x for x in point)


def hopf(point):
    numerator = multiply(multiply(point, axis), conjugate(point))
    return tuple(F(x, norm(point)) for x in numerator)


def overlap(point):
    polar_mass = point[0]**2 + point[1]**2
    return F(polar_mass, norm(point))


def has_odd_valuation(value, prime):
    parity = False
    while value % prime == 0:
        value //= prime
        parity = not parity
    return parity


def verify_scalar_witness(t):
    point_a = (t+3, 5, t, 4)
    point_b = (t, -4, t-3, -5)
    assert gcd(*point_a) == gcd(*point_b) == 1
    assert has_odd_valuation(norm(point_a), 7)
    assert norm(point_b) % 7 != 0
    assert overlap(point_a) - overlap(point_b) == F(900, norm(point_a)*norm(point_b))
    for point in (point_a, point_b):
        assert F(1, 2) <= overlap(point) <= F(2, 3)
        direction = hopf(point)
        assert overlap(point) == (1 + direction[1])/2
        lift = tuple(x-y for x, y in zip(identity, multiply(direction, axis)))
        assert hopf(lift) == direction
        assert norm(lift) == 4*overlap(point)


def verify_vector_witness(t):
    point_a = (t, t-1, t-1, t-1)
    point_b = (t-1, t-2, t-2, t-2)
    assert gcd(*point_a) == gcd(*point_b) == 1
    assert has_odd_valuation(norm(point_a), 3)
    assert norm(point_b) % 3 != 0
    direction_a, direction_b = hopf(point_a), hopf(point_b)
    assert sum((x-y)**2 for x, y in zip(direction_a, direction_b)) == F(
        8, norm(point_a)*norm(point_b))
    assert all(x > F(-1, 2) for x in direction_a[1:] + direction_b[1:])


def verify_two_axis_witnesses():
    def pell_step(m, n):
        return m+2*n, m+n

    m, n = 1, 1
    for _ in range(4):
        assert (m % 9, n % 9) == (1, 1)
        r, s = pell_step(m, n)
        assert (r % 9, s % 9) == (3, 2)
        for x, y, odd in ((m, n, True), (r, s, False)):
            point = x+y, y, y-x, -y
            total = x*x+2*y*y
            assert norm(point) == 2*total
            assert has_odd_valuation(norm(point), 3) == odd
            assert abs(x*x-2*y*y) == 1
            direction = hopf(point)
            assert direction[1:] == (F(2*x*y, total), F(-2*x*y, total), F(x*x-2*y*y, total))
            assert 2*direction[1]**2 == 1 - F(1, total**2)
            assert direction[2] > F(-5, 7)
        for _ in range(24):
            m, n = pell_step(m, n)


if __name__ == "__main__":
    gate = ((1, -1, 1, 1), (1, -1, 1, -1))
    assert gate in native["LETTERS"]
    endpoint = multiply(gate[0], conjugate(gate[1]))
    assert endpoint == (2, 2, 2, 2)
    assert not has_odd_valuation(norm(endpoint), 3)
    assert has_odd_valuation(norm((3, 1, 1, 1)), 3)
    for t in range(9, 1_000, 7):
        verify_scalar_witness(t)
    for t in range(3, 1_000, 3):
        verify_vector_witness(t)
    verify_two_axis_witnesses()
    print("Exact scalar, two-axis Pell and full Hopf witnesses verified.")
