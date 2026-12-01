"""Rational finite certificate for the two-boson six-site shell."""

from itertools import combinations, combinations_with_replacement, permutations
from math import isqrt

from sympy import QQ, QQ_I


RADIUS_SQUARED = 867
POLE = (17, 17, 17)
CLOCK_DISTANCES = (724, 804)
DYADIC_DENOMINATOR = 1 << 32
ATTRACTION = 300
CLOCKS = (QQ_I(3, 4) / 5, QQ_I(5, -12) / 13)
ENERGY_BRACKETS = (
    (-3818460, -3818458), (-3814916, -3814914), (-3814275, -3814272),
    (-3802909, -3802906), (-3802891, -3802888), (-3801595, -3801592),
    (1806499, 1806502),
)


def conjugate(value):
    return QQ_I(value.x, -value.y)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def triple_product(x, y):
    cross = tuple(x[(i + 1) % 3] * y[(i + 2) % 3]
                  - x[(i + 2) % 3] * y[(i + 1) % 3] for i in range(3))
    return dot(POLE, cross)


def dyadic_component(square, norm_square, sign):
    """Truncate a signed square-root ratio toward zero, with error < 2^-32."""
    magnitude = isqrt(square * DYADIC_DENOMINATOR**2 // norm_square)
    return QQ(sign * magnitude, DYADIC_DENOMINATOR)


def shell(orientation, clocks):
    outer = sorted(permutations((1, 5, 29)))
    radius = range(isqrt(RADIUS_SQUARED) + 1)
    points = sorted({p for triple in combinations_with_replacement(radius, 3)
                     if dot(triple, triple) == RADIUS_SQUARED
                     for p in permutations(triple)})
    assert len(points) == 19 and set(outer) <= set(points)
    assert all(clock.x**2 + clock.y**2 == 1 for clock in clocks)
    middle = set(permutations((13, 13, 23)))
    degrees = dict.fromkeys(points, 0)
    transports = {}
    for x, y in combinations(points, 2):
        distance = 2 * (RADIUS_SQUARED - dot(x, y))
        if distance > max(CLOCK_DISTANCES):
            continue
        degrees[x] += 1
        degrees[y] += 1
        real = RADIUS_SQUARED * (RADIUS_SQUARED + dot(POLE, x) + dot(x, y) + dot(y, POLE))
        skew = -orientation * triple_product(x, y)
        assert real > 0
        imaginary_square = RADIUS_SQUARED * skew**2
        norm_square = real**2 + imaginary_square
        phase = QQ_I(dyadic_component(real**2, norm_square, 1),
                     dyadic_component(imaginary_square, norm_square, -1 if skew < 0 else 1))
        if distance in CLOCK_DISTANCES:
            assert (x in outer and y in middle) or (y in outer and x in middle)
            clock = clocks[CLOCK_DISTANCES.index(distance)]
            phase *= clock if x in outer else conjugate(clock)
        if distance == 200:
            phase = -phase
        transports[x, y] = phase
        transports[y, x] = conjugate(phase)

    assert len(transports) == 270
    neighbors = {x: {y for y in points if (x, y) in transports} for x in outer}
    assert all(degrees[x] == 10 and len(neighbors[x].intersection(outer)) == 1 for x in outer)
    for x, y in combinations(outer, 2):
        assert len(neighbors[x] & neighbors[y]) == (9 if y in neighbors[x] else 6)

    columns = [[QQ_I(degrees[x]) if y == x else -transports.get((y, x), QQ_I.zero)
                for y in points] for x in outer]
    kinetic = [[dot([conjugate(value) for value in left], right) for right in columns]
               for left in columns]
    # Each of the 60 approximated entries has error at most 2 eps. Thus
    # ||L_approx E - L E|| < 16 eps and ||L E|| <= sqrt(163) < 13.
    eps = QQ(1, DYADIC_DENOMINATOR)
    error = (26 + 16 * eps) * 16 * eps
    return outer, kinetic, error


def check_rotation_and_readout(outer, kinetic):
    rotation = [outer.index((y, z, x)) for x, y, z in outer]
    coordinates = [(2 * x - y - z, z - y) for x, y, z in outer]
    assert sorted(b for _, b in coordinates) == [-28, -24, -4, 4, 24, 28]
    for i, (a, b) in enumerate(coordinates):
        new_a, new_b = coordinates[rotation[i]]
        assert (2 * new_a, 2 * new_b) == (-a - 3 * b, a - b)
        assert a**2 + 3 * b**2 == 4 * 688
        for j in range(6):
            assert kinetic[rotation[i]][rotation[j]] == kinetic[i][j]
    return rotation


def two_bosons(kinetic, rotation):
    # Unnormalized creation monomials have squared norms 2 on a double
    # occupancy and 1 elsewhere. The generalized eigenproblem uses this Gram matrix.
    basis = list(combinations_with_replacement(range(6), 2))
    index = {pair: i for i, pair in enumerate(basis)}
    gram = [2 if i == j else 1 for i, j in basis]
    hamiltonian = [[QQ_I.zero for _ in basis] for _ in basis]
    for column, pair in enumerate(basis):
        if pair[0] == pair[1]:
            hamiltonian[column][column] -= 2 * ATTRACTION
        for moved, source in enumerate(pair):
            for target in range(6):
                final = tuple(sorted((target, pair[1 - moved])))
                hamiltonian[index[final]][column] += kinetic[target][source]

    rotates = [index[tuple(sorted((rotation[i], rotation[j])))] for i, j in basis]
    pencil = [[factor * entry for entry in row] for factor, row in zip(gram, hamiltonian, strict=True)]
    for i, row in enumerate(pencil):
        for j, entry in enumerate(row):
            assert entry == conjugate(pencil[j][i]) == pencil[rotates[i]][rotates[j]]
    return pencil, gram


def count_below(pencil, gram, cut):
    """Use exact Hermitian congruence to count the negative pivots of G(H-cut)."""
    matrix = [row.copy() for row in pencil]
    for i, factor in enumerate(gram):
        matrix[i][i] -= cut * factor
    negative = 0
    for k in range(len(gram)):
        pivot = matrix[k][k]
        assert pivot.y == 0 and pivot.x != 0, f"invalid pivot at cut {cut}, row {k}"
        negative += pivot.x < 0
        for i in range(k + 1, len(gram)):
            factor = matrix[i][k] / pivot
            for j in range(k + 1, i + 1):
                matrix[i][j] -= factor * conjugate(matrix[j][k])
    return negative


def check_cycle(kinetic, error, bracket):
    # Every distinct true off-diagonal entry has modulus <= 29. Replacing
    # the three factors one at a time gives an error of at most 2700*error.
    assert error < 1
    triangle = kinetic[0][1] * kinetic[1][5] * kinetic[5][0]
    radius = 2700 * error
    assert abs(triangle.y) > radius
    # The rotations of these two edges form two distinct matchings of the orbits.
    assert all(abs(kinetic[i][j].x) > error for i, j in ((0, 1), (0, 2)))
    left, right = bracket
    assert QQ(left, 100) < triangle.y - radius < triangle.y + radius < QQ(right, 100)


def check_spectrum(kinetic, rotation, error):
    pencil, gram = two_bosons(kinetic, rotation)
    assert len(gram) == 21
    for index, (left, right) in enumerate(ENERGY_BRACKETS):
        lower = QQ(left, 10000) + 2 * error
        upper = QQ(right, 10000) - 2 * error
        assert lower < upper
        assert count_below(pencil, gram, lower) == index
        assert count_below(pencil, gram, upper) == index + 1


def main():
    moment_floor = QQ(688 * 63, 64)
    gap = 2 * ATTRACTION - 2 * 29
    block_bound_squared = 4 * (29**2 + 4 * 6**2)
    assert gap == 542 and block_bound_squared == 3940
    assert 64 * block_bound_squared < gap**2 and moment_floor == QQ(2709, 4)

    for orientation, cycle in ((1, (-422, -421)), (-1, (-3735, -3734))):
        outer, kinetic, error = shell(orientation, CLOCKS)
        rotation = check_rotation_and_readout(outer, kinetic)
        check_cycle(kinetic, error, cycle)
        check_spectrum(kinetic, rotation, error)
        print(f"b={orientation:+d}: connected K, Im(K01 K15 K50) in ({cycle[0]},{cycle[1]})/100")

    print("N=2, U=300, w=((3+4i)/5,(5-12i)/13)")
    print("E1 through E7, each bracket divided by 10000:", ENERGY_BRACKETS)
    print("g >= 542, probability of split occupancy < 1/64, <Z^dagger Z> > 2709/4")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    main()
