from fractions import Fraction
from pathlib import Path
from runpy import run_path


source = run_path(str(Path(__file__).with_name('orthogonal-native-guarded-law-recovery-replay.py')))
catalogue = source['catalogue']
cell_table = source['cell_table']
dot = source['dot']
pulse_coefficients = source['pulse_coefficients']

EIGHT_ROWS = (
    ((4, -4, -4, -1), (-1, 1, 1, -12)),
    ((4, -4, -1, -4), (-1, 1, -12, 1)),
    ((4, 4, -4, -1), (-1, -1, 1, -12)),
    ((4, 4, -1, 4), (-1, -1, -12, -1)),
    ((0, 3, -8, -5), (0, 13, -2, 11)),
    ((0, 3, -8, 5), (0, 13, -2, -11)),
    ((3, 0, -8, -5), (13, 0, -2, 11)),
    ((3, 0, -5, 8), (13, 0, 11, 2)),
)

# Exact-half-only waist witnesses from the independent panel search.
SINGLE_PAIR_STARTS = (
    (0, (0, 1, 1, 4)),
    (1, (1, -1, -5, 3)),
    (2, (1, -5, -3, -1)),
    (3, (1, 0, -4, 1)),
    (4, (1, 0, 2, -2)),
    (5, (1, 1, 0, -4)),
    (6, (1, -4, 1, 0)),
    (7, (0, 1, -2, -2)),
    (8, (1, -5, -1, 3)),
    (9, (0, 1, 1, -4)),
    (10, (1, 0, 1, 4)),
    (11, (1, -1, -3, 5)),
    (12, (1, -4, 0, -1)),
    (13, (1, 0, -2, -2)),
    (14, (0, 1, -2, 2)),
    (15, (1, 1, -4, 0)),
    (16, (1, -1, -3, -5)),
    (17, (1, 0, -4, -1)),
    (18, (0, 1, -4, 1)),
    (19, (1, -5, 1, 3)),
    (20, (1, 1, 4, 0)),
    (21, (0, 1, 2, -2)),
    (22, (1, 0, 2, 2)),
    (23, (1, -4, 0, 1)),
    (24, (1, 0, 1, -4)),
    (25, (1, -5, -3, 1)),
    (26, (1, -1, 5, 3)),
    (27, (0, 1, -4, -1)),
    (28, (0, 1, 2, 2)),
    (29, (1, -4, -1, 0)),
    (30, (1, 1, 0, 4)),
    (31, (1, 0, -2, 2)),
)


def determinant_3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e*i - f*h) - b * (d*i - f*g) + c * (d*h - e*g)


def cross4(vectors):
    return tuple((-1)**column * determinant_3(tuple(
        vector[:column] + vector[column + 1:] for vector in vectors
    )) for column in range(4))


def check_eight_rows():
    seen = set()
    for (start, axis), (_, _, representatives) in zip(EIGHT_ROWS, source['mountings']):
        norm = dot(start, start)
        assert norm in (49, 98)
        assert dot(axis, axis) == 3 * norm
        cells = cell_table(start)
        assert len(cells) == 12 and all(len(choices) == 1 for choices in cells.values())
        expected = {address for tag in representatives for address in (tag, tag ^ 63)}
        assert {choices[0] for choices in cells.values()} == expected
        for address in expected:
            coefficients = pulse_coefficients(start, *catalogue[address])
            profile = tuple(dot(axis, vector) for vector in coefficients)
            assert profile in ((0, 2 * norm, 0), (0, -2 * norm, 0))
            assert Fraction(profile[1]**2, 12 * norm * dot(axis, axis)) == Fraction(1, 9)
        seen.update(expected)
    assert len(seen) == 64
    print('PASS: all 96 accepted circles in the eight full-clock rows have latitude ±sin(phi)/3.')


def check_waist_rows():
    seen = set()
    for address, start in SINGLE_PAIR_STARTS:
        complement = address ^ 63
        cells = cell_table(start)
        assert sorted(cells.values()) == [[address], [complement]]
        first, second = cells
        norm = dot(start, start)
        separation = sum((a - b)**2 for a, b in zip(first, second))
        assert Fraction(separation, 4 * norm) >= Fraction(1, 2)
        odd = bin(address).count('1') % 2
        assert norm in ((9, 36) if odd else (18,))
        coefficients = pulse_coefficients(start, *catalogue[address])
        axis = cross4(coefficients)
        assert dot(axis, axis) == 32 * norm**3
        for gate in (address, complement):
            assert all(dot(axis, term) == 0 for term in pulse_coefficients(start, *catalogue[gate]))
        seen.update((address, complement))
    assert seen == set(range(64))
    print('PASS: 32 single-pair exact-waist rows with squared axial gap at least 1/2.')


def check_route_sectors():
    # Unoriented edge labels modulo 3 and signed endpoint winding.
    routes = ((0, -1, -2, -3, -4), (0, 1, 2, 3, 2))
    traversals = [tuple(min(a, b) % 3 for a, b in zip(route, route[1:])) for route in routes]
    assert traversals == [(2, 1, 0, 2), (0, 1, 2, 2)]
    assert traversals[0] == tuple(reversed(traversals[1][:3])) + traversals[1][3:]
    assert routes[1][-1] - routes[0][-1] == 6

    def progress(x):
        return 10*x**3 - 15*x**4 + 6*x**5

    for n in range(17):
        x = Fraction(n, 16)
        assert progress(x) + progress(1 - x) == 1
    print('PASS: cyclic angular reversal and two-turn relative winding.')


if __name__ == '__main__':
    check_eight_rows()
    check_waist_rows()
    check_route_sectors()
