"""Build all quartic Kraus coordinates and verify their exact Gram components."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod


def dot(row, other):
    return {tuple(sorted((8 * row + j, 8 * other + j))): 1 for j in range(8)}


def product(left, right):
    result = Counter()
    for monomial, a in left.items():
        for term, b in right.items():
            result[tuple(sorted(monomial + term))] += a * b
    return tuple(sorted((m, v) for m, v in result.items() if v))


@cache
def bombieri_weight(monomial):
    return Q(prod(factorial(n) for n in Counter(monomial).values()), factorial(4))


def inner(left, right):
    return sum(v * right.get(m, 0) * bombieri_weight(m) for m, v in left.items())


def address_factors(i, j):
    """Quadratic scalar factors and their weights, with u=c² kept symbolic."""
    if i != j:
        yield dot(i, j), "one", 1, Q(1)
        return
    yield dot(i, i), "a", 0, Q(1, 8)
    coordinates = [8 * i + k for k in range(8)]
    for k in range(1, 8):
        diagonal = {(v, v): 1 for v in coordinates[:k]}
        diagonal[coordinates[k], coordinates[k]] = -k
        yield diagonal, "b", 0, Q(1, k * (k + 1))
    for v, w in combinations(coordinates, 2):
        yield {(v, w): 1}, "b", 0, Q(2)


def gram_components(rows):
    # Each permutation picks the ordered address, then the ordered output coordinate.
    features = defaultdict(Counter)
    for i, j, k, l in sorted(set(permutations(rows))):
        for factor, source, power, weight in address_factors(i, j):
            quartic = product(factor, dot(k, l))
            features[quartic][source, power + int(k != l)] += weight

    quartics = list(features)
    polynomials = [dict(q) for q in quartics]
    gram = [[inner(x, y) for y in polynomials] for x in polynomials]
    unseen = set(range(len(quartics)))
    isolated = Counter()
    coupled = []
    while unseen:
        component = []
        pending = [unseen.pop()]
        while pending:
            i = pending.pop()
            component.append(i)
            neighbors = {j for j in unseen if gram[i][j]}
            unseen.difference_update(neighbors)
            pending.extend(neighbors)
        if len(component) == 1:
            i = component[0]
            eigenvalue = {key: w * gram[i][i] for key, w in features[quartics[i]].items()}
            isolated[tuple(sorted(eigenvalue.items()))] += 1
        else:
            # In the two-vector blocks the first vector contains the trace factor.
            component.sort(key=lambda i: not any(key[0] == "a" for key in features[quartics[i]]))
            matrix = [[gram[i][j] for j in component] for i in component]
            coupled.append((matrix, [features[quartics[i]] for i in component]))
    return isolated, coupled


def spectrum(*entries):
    return Counter({tuple(sorted(terms.items())): multiplicity for multiplicity, terms in entries})


def check_blocks():
    a, b = ("a", 0), ("b", 0)
    au, bu, u, u2 = ("a", 1), ("b", 1), ("one", 1), ("one", 2)
    assert gram_components((0, 0, 0, 0)) == (
        spectrum((1, {a: Q(10, 3)}), (35, {b: 2})), [])
    assert gram_components((0, 0, 0, 1)) == (
        spectrum((1, {au: Q(5, 3), u: Q(40, 3)}), (35, {bu: Q(5, 3)})), [])

    for rows, divisor, multiplicity, residual, weights in [
        ((0, 0, 1, 1), 6, 70, {b: Q(8, 6)}, [{a: Q(1, 4)}, {u2: 4}]),
        ((0, 0, 1, 2), 12, 35, {bu: Q(8, 6)}, [{au: Q(1, 4), u: 2}, {u2: 8}]),
    ]:
        gram = [[Q(64, divisor), Q(8, divisor)], [Q(8, divisor), Q(36, divisor)]]
        assert gram_components(rows) == (spectrum((multiplicity, residual)), [(gram, weights)])

    gram = [[Q(64 if i == j else 8, 24) for j in range(3)] for i in range(3)]
    assert gram_components((0, 1, 2, 3)) == (Counter(), [(gram, [{u2: 8}] * 3)])
    assert 8 * sum(gram[0]) == Q(80, 3)

    # In either two-vector block, six times the effect is (4/5)y |t><t|
    # + 4u² |v><v|, with ||t||=1, <v,t>=1, ||v||²=36.
    # The unscaled pair of feature vectors has Gram [[64,8],[8,36]].
    # For y=20a or 10u(a+8), the following ratios verify those coefficients.
    assert 64 * Q(1, 4) == Q(4, 5) * 20
    assert Q(6, 12) * 64 * Q(1, 4) == Q(4, 5) * 10
    assert Q(6, 12) * 64 * 2 == Q(4, 5) * 80
    assert Q(6, 12) * 8 == 4
    # With M=max(y,160u²), divide by M and replace both ratios by one.
    trace = Q(4, 5) + Q(36, 40)
    determinant = Q(4, 5 * 40) * (36 - 1)
    assert (trace, determinant) == (1 + Q(7, 10), Q(7, 10))
    print("All five row patterns: exact Bombieri Gram matrices and spectral bounds verified.")
