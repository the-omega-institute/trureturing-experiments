"""Exact checks for the six-site focusing vacuum on the published shell."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import isqrt
from pathlib import Path
from runpy import run_path

from sympy import I, Matrix, Poly, Rational, diag, expand, eye, sqrt, symbols


RADIUS_SQUARED = 867
POLE = (17, 17, 17)
CLOCKS = (724, 804)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def rotate(site):
    x, y, z = site
    return y, z, x


def mirror(site):
    x, y, z = site
    return x, z, y


def edge_data(sites, edges):
    # Record the real numerator, the coefficient of i*sqrt(867), and clock exponents.
    records = {}
    for (i, j), distance in edges.items():
        x, y = sites[i], sites[j]
        real = RADIUS_SQUARED * (RADIUS_SQUARED + dot(POLE, x) + dot(x, y) + dot(y, POLE))
        skew = -int(Matrix((POLE, x, y)).det())
        sign = -1 if distance == 200 else 1
        powers = tuple(int(distance == clock) for clock in CLOCKS)
        records[i, j] = (sign, real, skew, powers)
        records[j, i] = (sign, real, -skew, tuple(-power for power in powers))
    return records


def check_shell():
    geometry = Path(__file__).with_name("ch39-true-arc-hodge-period-rank.py")
    sites, edges = run_path(str(geometry))["shell_graph"]()
    triples = combinations_with_replacement(range(isqrt(RADIUS_SQUARED) + 1), 3)
    independently_enumerated = {
        site for triple in triples if dot(triple, triple) == RADIUS_SQUARED
        for site in permutations(triple)
    }
    assert set(sites) == independently_enumerated
    assert sites[:6] == sorted(permutations((1, 5, 29)))
    assert sites[6:9] == sorted(set(permutations((13, 13, 23))))
    independently_counted_edges = {
        (i, j): 2 * (RADIUS_SQUARED - dot(x, y))
        for (i, x), (j, y) in combinations(enumerate(sites), 2)
        if 2 * (RADIUS_SQUARED - dot(x, y)) <= 804
    }
    assert edges == independently_counted_edges
    assert (len(sites), len(edges)) == (19, 135)

    records = edge_data(sites, edges)
    maps = {op: [sites.index(op(site)) for site in sites] for op in (rotate, mirror)}
    for (i, j), (sign, real, skew, powers) in records.items():
        assert real > 0
        reversed_powers = tuple(-power for power in powers)
        assert records[j, i] == (sign, real, -skew, reversed_powers)
        for op, factor in ((rotate, 1), (mirror, -1)):
            index = maps[op]
            assert records[index[i], index[j]] == (sign, real, factor * skew, powers)
        index = maps[mirror]
        # Conjugating inverts the two clock monomials and cancels the mirror
        # flip of the Berry numerator. Normalization is unchanged.
        reflected = records[index[i], index[j]]
        assert (reflected[0], reflected[1], -reflected[2],
                tuple(-power for power in reflected[3])) == (sign, real, skew, reversed_powers)

    expected_ratios = (Rational(1, 10) / sqrt(3), -Rational(2, 23) / sqrt(3))
    pole_index = sites.index(POLE)
    positive_sites = {(1, 5, 29), (5, 29, 1), (29, 1, 5)}
    for i in range(6):
        neighbors = {edges[i, j]: j for j in range(6, 9)}
        assert set(neighbors) == {244, *CLOCKS}
        for clock, ratio in zip(CLOCKS, expected_ratios, strict=True):
            j = neighbors[clock]
            sign, real, skew, powers = records[i, j]
            assert sign == 1 and powers[CLOCKS.index(clock)] == 1
            for edge in ((pole_index, i), (j, pole_index)):
                spoke_sign, _, spoke_skew, spoke_powers = records[edge]
                assert (spoke_sign, spoke_skew, spoke_powers) == (1, 0, (0, 0))
            orientation = 1 if sites[i] in positive_sites else -1
            assert expand(sqrt(RADIUS_SQUARED) * skew / real) == orientation * ratio
    for b in (-1, 1):
        for ratio in expected_ratios:
            relative_wilson = expand((1 + I*b*ratio)**2 / (1 + ratio**2))
            extracted = (1 + ratio**2) * relative_wilson.as_real_imag()[1] / (2 * ratio)
            assert expand(extracted) == b
    print("Shell: 19 sites, 135 edges, 270 directed records; rotation, mirror, CP and both Wilson readouts")
    return sites[:6], records


def check_kinetic(records):
    neighbors = [{j for j in range(19) if (i, j) in records} for i in range(6)]
    assert all(len(row) == 10 and len(row & set(range(6))) == 1 for row in neighbors)
    assert all(len(neighbors[i] & neighbors[j]) == (9 if j in neighbors[i] else 6)
               for i, j in combinations(range(6), 2))
    diagonal = 10**2 + 10
    floor = (10 - 1)**2
    assert diagonal - floor == 29 and 2 * 10 - 9 == 11
    row_radius = 2 * 10 + 9 + 4 * 6
    assert diagonal + row_radius - floor == 82

    # A unique highest and lowest Laurent exponent give a nonzero doubled
    # frequency in |K_ij|^2 for each clock separately.
    for j, direction in ((1, (1, 0)), (5, (0, 1))):
        assert j not in neighbors[0]
        terms = Counter(tuple(a - b for a, b in zip(records[0, k][3], records[j, k][3], strict=True))
                        for k in neighbors[0] & neighbors[j])
        assert terms == Counter({(0, 0): 4, direction: 1, tuple(-x for x in direction): 1})

    threshold = (diagonal - floor) / Rational(7, 32)
    assert threshold == Rational(928, 7)
    print(f"K: diagonal {diagonal}, spectral floor {floor}, matching-entry magnitude ≥ 11, λ ≥ {threshold}")


def check_site_geometry(sites):
    omega = (-1 + I * sqrt(3)) / 2

    def coordinate(site):
        x, y, z = site
        return expand(x + omega**2 * y + omega * z)

    values = {site: coordinate(site) for site in sites}
    for site, value in values.items():
        assert expand(coordinate(rotate(site)) - omega * value) == 0
        assert coordinate(mirror(site)) == value.conjugate()
        assert expand(abs(value)**2) == 688
        assert abs(expand(value**3).as_real_imag()[1]) == 4032 * sqrt(3)
    for k in range(3):
        projections = {site: expand(omega**k * value).as_real_imag()[1] / sqrt(3)
                       for site, value in values.items()}
        assert sorted(projections.values()) == [-14, -12, -2, 2, 12, 14]
        closest = next(site for site in sites if projections[site] == 2)
        farthest_opposite = next(site for site in sites if projections[site] == -14)
        boundary = (7 * values[closest] + values[farthest_opposite]) / 8
        assert expand(boundary**3).as_real_imag()[1] == 0

    x, y = symbols("x y", real=True)
    z = x + I*y
    product = y
    for k in (1, 2):
        product *= expand(omega**k * z).as_real_imag()[1]
    assert expand(-4 * product - expand(z**3).as_real_imag()[1]) == 0
    assert Rational(1) - Rational(7, 8)**2 - Rational(1, 8)**2 == Rational(7, 32)
    print("Geometry: three CP axes, signed projections ±2, ±12, ±14 in units of √3; sharp 7/8 cut")
    return values[sites[0]]


def check_vertex(mark):
    x, y, s, t = symbols("x y s t", real=True)
    z = x + I*y
    omega = (-1 + I * sqrt(3)) / 2
    a = diag(1, 2, 3)
    shift = Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    reflection = Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    rotation = diag(1, omega**2, omega)

    def seed(value, step):
        return a + value*shift if step else a

    def vertex(value, orientation, step):
        return ((1 + orientation) * seed(value, step)
                + (1 - orientation) * reflection * seed(value.conjugate(), step) * reflection) / 2

    for step in (False, True):
        v = vertex(z, s, step)
        assert (vertex(omega*z, s, step) - rotation*v*rotation.H).applyfunc(expand) == Matrix.zeros(3)
        assert (vertex(z.conjugate(), -s, step) - reflection*v*reflection).applyfunc(expand) == Matrix.zeros(3)
        assert vertex(z.conjugate(), s, step).applyfunc(expand) == v.conjugate().applyfunc(expand)
    up = a*a
    assert (4-1)*(9-1)*(9-4) == 120
    for b in (-1, 1):
        down = vertex(z, b, True)
        mass = (down * down.H).applyfunc(expand)
        assert expand(down.det() - (6 + (x + b*I*y)**3)) == 0
        oriented_up = up if b == 1 else reflection*up*reflection
        commutator = oriented_up*mass - mass*oriented_up
        assert expand(commutator.det() - 1440*I*b*expand(z**3).as_real_imag()[1]) == 0
        r = x*x + y*y
        expected = t**3 - (14 + 3*r)*t**2 + (49 + 14*r + 3*r*r)*t - expand(down.det()*down.det().conjugate())
        assert expand((t*eye(3) - mass).det() - expected) == 0

    down = seed(mark, True)
    polynomial = Poly((t*eye(3) - down*down.H).det().expand(), t)
    assert polynomial.all_coeffs() == [1, -2078, 1429713, -325860388]
    assert polynomial.discriminant() == 2391420443392
    imaginary_cube = expand(mark**3).as_real_imag()[1]
    j_squared = 36 * imaginary_cube**2 / polynomial.discriminant()
    assert j_squared == Rational(6858432, 9341486107)
    print(f"Vertex: covariance and determinant verified symbolically; single-site reference J² = {j_squared}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    outer, transport = check_shell()
    check_kinetic(transport)
    check_vertex(check_site_geometry(outer))
