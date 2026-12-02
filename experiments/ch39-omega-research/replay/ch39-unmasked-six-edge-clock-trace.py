"""Certify the shortest distance words for the exact complex difference clock."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import gcd, isqrt
from typing import NamedTuple

RADIUS_SQUARED = 867
POLE = (17, 17, 17)
TARGET_WORD = (724, 804, 296, 504, 224, 296)
OLD_WORD = (724, 804, 296, 224, 504, 296)
REPRESENTATIVE = (0, 7, 2, 9, 18, 13, 0)
OLD_REPRESENTATIVE = (0, 7, 2, 9, 12, 13, 0)
TARGET_PHASE = (9782883, 851122)
TARGET_NORM = 97878025768341
TARGET_EXPONENT = (1, -1)
NORMALIZATION = 6


class Edge(NamedTuple):
    chord: int
    real: int
    imag: int
    first: int
    second: int


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def determinant(pole, left, right):
    return sum(
        pole[i] * (left[j] * right[k] - left[k] * right[j])
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    )


def make_shell():
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    sites = outer + inner + [
        p for p in product(range(30), repeat=3)
        if dot(p, p) == RADIUS_SQUARED and p not in outer + inner
    ]
    distances = [
        [sum((a - b)**2 for a, b in zip(left, right, strict=True)) for right in sites]
        for left in sites
    ]
    edges = [{} for _ in sites]
    for i, j in combinations(range(len(sites)), 2):
        chord = distances[i][j]
        if chord > 804:
            continue
        left, right = sites[i], sites[j]
        real = RADIUS_SQUARED * (
            RADIUS_SQUARED + dot(POLE, left) + dot(left, right) + dot(right, POLE)
        )
        imag = -17 * determinant(POLE, left, right)
        common = gcd(real, imag)
        sign = -1 if chord == 200 else 1
        real, imag = sign * real // common, sign * imag // common
        first, second = int(chord == 724), int(chord == 804)
        edges[i][j] = Edge(chord, real, imag, first, second)
        edges[j][i] = Edge(chord, real, -imag, -first, -second)
        if first or second:
            require(i < len(outer) <= j < len(outer) + len(inner), "clock orientation")
    require(len(sites) == 19 and sum(map(len, edges)) == 270, "original shell")
    for clock in (724, 804):
        require(sum(edge.chord == clock for row in edges for edge in row.values()) == 12,
                f"clock edge count: {clock}")
    return sites, edges


def rotations(word):
    return tuple(word[i:] + word[:i] for i in range(len(word)))


def candidate_words(edges):
    """Every trace with a nonzero target coefficient has such a rooted walk."""
    candidates = [set() for _ in range(7)]

    def visit(start, current, word, first, second):
        if start == current and (first, second) == TARGET_EXPONENT:
            candidates[len(word)].add(min(rotations(word)))
        if len(word) == 6:
            return
        for other, edge in edges[current].items():
            visit(start, other, word + (edge.chord,),
                  first + edge.first, second + edge.second)

    for start, neighbors in enumerate(edges):
        for other, edge in neighbors.items():
            if edge.first == 1:
                visit(start, other, (edge.chord,), 1, 0)
    return candidates


def distance_neighbors(edges):
    neighbors = defaultdict(list)
    for start, row in enumerate(edges):
        for end, edge in row.items():
            neighbors[start, edge.chord].append(end)
    return neighbors


def closed_walks(word, neighbors, size):
    def visit(walk, step):
        if step == len(word):
            if walk[-1] == walk[0]:
                yield walk
            return
        for other in neighbors.get((walk[-1], word[step]), ()):
            yield from visit(walk + (other,), step + 1)

    for start in range(size):
        yield from visit((start,), 0)


def transport(walk, edges):
    real, imag, first, second = 1, 0, 0, 0
    for start, end in zip(walk, walk[1:]):
        edge = edges[start][end]
        real, imag = (real * edge.real - 3 * imag * edge.imag,
                      real * edge.imag + imag * edge.real)
        common = gcd(real, imag)
        real, imag = real // common, imag // common
        first, second = first + edge.first, second + edge.second
    return real, imag, first, second


def prime_divisors(value):
    divisors = set()
    for factor in range(2, isqrt(value) + 1):
        if value % factor == 0:
            divisors.add(factor)
            while value % factor == 0:
                value //= factor
        if factor * factor > value:
            break
    if value > 1:
        divisors.add(value)
    return divisors


def trace_coefficients(phases, primes, denominator):
    coefficients = defaultdict(Fraction)

    @cache
    def radical_coefficients(real, imag):
        norm = real * real + 3 * imag * imag
        remaining, squarefree = norm, 1
        for prime in primes:
            odd = False
            while remaining % prime == 0:
                remaining //= prime
                odd = not odd
            if odd:
                squarefree *= prime
        require(remaining == 1, "norm prime absent from the edge norms")
        root = isqrt(norm // squarefree)
        require(root * root * squarefree == norm, "squarefree norm decomposition")
        scale = denominator * root * squarefree
        return squarefree, Fraction(real, scale), Fraction(imag, scale)

    for real, imag, first, second in phases:
        radical, x, y = radical_coefficients(real, imag)
        coefficients[first, second, radical, "real"] += x
        coefficients[first, second, radical, "imag"] += y
    return {term: coefficient for term, coefficient in coefficients.items() if coefficient}


def verify():
    sites, edges = make_shell()
    neighbors = distance_neighbors(edges)
    primes = sorted(set().union(*(
        prime_divisors(edge.real**2 + 3 * edge.imag**2)
        for edge in {edge for row in edges for edge in row.values()}
    )))
    orbit = {
        tuple(sites.index(tuple(sites[i][axis] for axis in perm)) for i in REPRESENTATIVE)
        for perm in permutations(range(3))
    }
    walks = list(closed_walks(TARGET_WORD, neighbors, len(sites)))
    phases = [transport(walk, edges) for walk in walks]
    signed_phase = (*TARGET_PHASE, *TARGET_EXPONENT)
    conjugate_phase = (TARGET_PHASE[0], -TARGET_PHASE[1], *TARGET_EXPONENT)
    require(len(orbit) == len(walks) == 6 and set(walks) == orbit, "unmasked orbit")
    require(transport(REPRESENTATIVE, edges) == signed_phase, "representative orientation")
    require(Counter(phases) == {signed_phase: 3, conjugate_phase: 3}, "three conjugate pairs")
    require(TARGET_PHASE[0]**2 + 3 * TARGET_PHASE[1]**2 == TARGET_NORM, "target norm")
    target = trace_coefficients([signed_phase, conjugate_phase], primes, 2)

    def is_target(walks):
        return trace_coefficients((transport(walk, edges) for walk in walks),
                                  primes, NORMALIZATION) == target

    old_walks = list(closed_walks(OLD_WORD, neighbors, len(sites)))
    old_phases = [transport(walk, edges) for walk in old_walks]
    require(Counter(old_phases) == {
        signed_phase: 3, conjugate_phase: 3,
        (12459, 374, *TARGET_EXPONENT): 3, (12459, -374, *TARGET_EXPONENT): 3,
    } and not is_target(old_walks), "old word, unmasked")
    require(Counter(
        (dot(sites[walk[0]], sites[walk[2]]), phase[:2] in (TARGET_PHASE, conjugate_phase[:2]))
        for walk, phase in zip(old_walks, old_phases, strict=True)
    ) == {(851, True): 6, (179, False): 6}, "cross-chords 32 and 1376")
    old_orbit = {
        tuple(sites.index(tuple(sites[i][axis] for axis in perm)) for i in OLD_REPRESENTATIVE)
        for perm in permutations(range(3))
    }
    require({walk for walk in old_walks if walk[2] in edges[walk[0]]} == old_orbit,
            "masked word reproduces the published orbit")
    triangle = list(closed_walks((32, 724, 804), neighbors, len(sites)))
    require(Counter(transport(walk, edges) for walk in triangle) == {
        (816, 23, *TARGET_EXPONENT): 3, (816, -23, *TARGET_EXPONENT): 3,
    }, "shortest phase-only word")
    print("unmasked target orbit", len(walks), "pole pairs", TARGET_PHASE, conjugate_phase[:2])
    print("old word pole pairs", sorted(Counter(transport(walk, edges)[:2]
                                                for walk in old_walks).items()))
    print("target Fourier coefficient", target)

    candidates = candidate_words(edges)
    print("candidate cyclic classes, lengths 1 to 6", *(len(row) for row in candidates[1:]))
    hits = []
    mean_hits = []
    masked_hits = []
    masked_mean_hits = []
    expected_counts = (0, 0, 0, 2, 20, 247, 2933)
    require(tuple(map(len, candidates)) == expected_counts, "candidate counts")
    for row in candidates:
        for word in sorted(row):
            walks = list(closed_walks(word, neighbors, len(sites)))
            phases = [transport(walk, edges) for walk in walks]
            if trace_coefficients(phases, primes, NORMALIZATION) == target:
                hits.append(word)
            if trace_coefficients(phases, primes, len(walks)) == target:
                mean_hits.append(word)
            for i, rooted in enumerate(rotations(word)):
                selected = [
                    phase for walk, phase in zip(walks, phases, strict=True)
                    if walk[(i + 2) % len(word)] in edges[walk[i]]
                ]
                if trace_coefficients(selected, primes, NORMALIZATION) == target:
                    masked_hits.append(rooted)
                if selected and trace_coefficients(selected, primes, len(selected)) == target:
                    masked_mean_hits.append(rooted)
    require(hits == mean_hits == [min(rotations(TARGET_WORD))], "unmasked minimizers")
    print("unmasked minimizing ordered words (fixed 1/6 and mean over closed walks)",
          *rotations(TARGET_WORD), sep="\n")
    expected_masked = {
        OLD_WORD, TARGET_WORD,
        rotations(TARGET_WORD)[1], rotations(TARGET_WORD)[3], rotations(TARGET_WORD)[5],
    }
    require(set(masked_hits) == set(masked_mean_hits) == expected_masked, "E mask minimizers")
    print("first-pair E minimizing ordered words",
          *sorted(expected_masked), sep="\n")


if __name__ == "__main__":
    verify()
