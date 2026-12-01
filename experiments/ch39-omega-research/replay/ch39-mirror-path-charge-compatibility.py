"""Exact replay of the 19-site mirror paths and their charge phases."""

from fractions import Fraction
from itertools import combinations, pairwise, permutations, product
from math import gcd


RADIUS_SQUARED = 867
POLE = 14
CLOCKS = {724: (30, 1), 804: (69, 2)}
CHARGES = (1, -4, 6, 2, -3)


def multiply(left, right):
    """Multiply in the integer basis (1, sqrt(-3))."""
    a, b = left
    c, d = right
    return a * c - 3 * b * d, a * d + b * c


def conjugate(value):
    a, b = value
    return a, -b


def norm(value):
    a, b = value
    return a * a + 3 * b * b


def integer_power(value, exponent):
    """Return a numerator with the phase of the signed power."""
    if exponent < 0:
        value = conjugate(value)
    result = (1, 0)
    for _ in range(abs(exponent)):
        result = multiply(result, value)
    return result


def primitive(value):
    a, b = value
    divisor = gcd(a, b)
    return a // divisor, b // divisor


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def original_edges():
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    other = [
        point for point in product(range(30), repeat=3)
        if dot(point, point) == RADIUS_SQUARED and point not in outer + inner
    ]
    stations = outer + inner + other
    pole = stations[POLE]
    assert len(stations) == 19 and pole == (17, 17, 17)
    edges = {}
    for i, j in combinations(range(len(stations)), 2):
        u, v = stations[i], stations[j]
        d = 2 * (RADIUS_SQUARED - dot(u, v))
        if d > 804:
            continue
        a = 51 * (RADIUS_SQUARED + dot(pole, u) + dot(u, v) + dot(v, pole))
        b = -sum(
            pole[k] * (u[(k + 1) % 3] * v[(k + 2) % 3]
                       - u[(k + 2) % 3] * v[(k + 1) % 3])
            for k in range(3)
        )
        # The original rule reverses the static sign on the 200 chords.
        edges[i, j] = d, primitive((-a, -b) if d == 200 else (a, b))
    assert len(edges) == 135
    return edges


def walk_signature(path, edges):
    phase = (1, 0)
    clock_counts = dict.fromkeys(CLOCKS, 0)
    for i, j in pairwise(path):
        d, direction = edges[min(i, j), max(i, j)]
        phase = primitive(multiply(phase, direction if i < j else conjugate(direction)))
        if d in clock_counts:
            clock_counts[d] += 1 if i < j else -1
    return phase, tuple(clock_counts.values())


def valuation(value, prime):
    assert value > 0
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def verify_paths(edges):
    for index, (d, positive) in enumerate(CLOCKS.items()):
        single = tuple(int(k == index) for k in range(len(CLOCKS)))
        clock_edges = [(i, j) for (i, j), (length, _) in edges.items() if length == d]
        assert len(clock_edges) == 6
        for inner in range(6, 9):
            arms = [outer for outer, end in clock_edges if end == inner]
            assert len(arms) == 2 and all(outer < 6 for outer in arms)
            returns = [(inner, POLE, outer, inner) for outer in arms]
            assert {walk_signature(path, edges) for path in returns} == {
                (positive, single), (conjugate(positive), single),
            }
            for outer in arms:
                static_edge, count = walk_signature((outer, inner), edges)
                assert count == single
                reverse_edge = (inner, outer)
                for path in returns:
                    static_return, _ = walk_signature(path, edges)
                    routed = (outer, *path)
                    assert walk_signature(routed, edges) == (
                        primitive(multiply(static_edge, static_return)),
                        tuple(2 * n for n in single),
                    )
                    assert walk_signature((*routed, reverse_edge[1]), edges) == (
                        static_return, single,
                    )
        print(f"{d}: 6 directed clock edges, 12 verified four-step paths")

    for d, direction in edges.values():
        assert valuation(norm(direction), 37) % 2 == int(d == 804)
    assert walk_signature((6, 2, 7, 3, 6), edges) == ((1, 0), (0, 2))
    print("135 edges: odd 37-norm valuation exactly on 804 chords")

    # A different symmetric pair on the same endpoints adds zero clocks.
    alternative = [(1, 8, POLE, outer, 8) for outer in (4, 5)]
    closing = [(*path, 1) for path in alternative]
    assert {walk_signature(path, edges) for path in closing} == {
        ((228, -1), (0, 0)), ((228, 1), (0, 0)),
    }


def verify_charge_phases(d, direction, first_negative, port_rate):
    a, b = direction
    squared = multiply(direction, direction)
    # The imaginary coefficient is a polynomial of degree at most three in t.
    # Four distinct integer values certify the factorization identically.
    for t in (-1, 0, 1, 2):
        conj_first = a, -t * b
        second = squared[0], t * squared[1]
        _, residual = multiply(second, multiply(conj_first, conj_first))
        assert residual == 6 * a * b**3 * (t - t**3)

    # A zero real part would give N**q = 3*B**2 for q > 0.
    # Valuation at 43 requires q even and valuation at 3 requires q odd.
    assert valuation(norm(direction), 3) == valuation(norm(direction), 43) == 1
    for charge in CHARGES:
        real, imag = integer_power(direction, charge)
        assert real > 0 and imag * charge > 0
    assert all(integer_power(direction, q)[0] > 0 for q in range(1, first_negative))
    before = integer_power(direction, first_negative - 1)[0]
    after = integer_power(direction, first_negative)[0]
    assert after < 0 and integer_power(direction, -first_negative)[0] == after
    assert Fraction(a * a, norm(direction)) == port_rate
    assert Fraction(3 * b * b, norm(direction)) == 1 - port_rate

    print(f"{d}: charges {CHARGES} all positive; first negatives ±{first_negative}")
    print(f"{d}: real numerators across first flip {before}, {after}")
    print(f"{d}: symmetric/antisymmetric port rates {port_rate}, {1 - port_rate}")


if __name__ == "__main__":
    verify_paths(original_edges())
    verify_charge_phases(724, CLOCKS[724], 28, Fraction(300, 301))
    verify_charge_phases(804, CLOCKS[804], 32, Fraction(1587, 1591))
