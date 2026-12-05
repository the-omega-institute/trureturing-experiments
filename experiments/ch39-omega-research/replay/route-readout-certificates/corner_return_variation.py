"""Reproduce the 64-cell variation using exact barycentric projected areas."""
from fractions import Fraction
from itertools import product


def vertex_sum(left, right):
    return tuple(a + b for a, b in zip(left, right))


def triangle(word):
    a, b, c = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    for digit in word:
        ab, bc, ca = vertex_sum(a, b), vertex_sum(b, c), vertex_sum(c, a)
        children = ((a, ab, ca), (ab, b, bc), (ca, bc, c), (bc, ca, ab))
        a, b, c = children[digit]
    return a, b, c


def projected_area(vertices, prior_returns):
    def project(vertex):
        x, y, z = vertex
        denominator = x + (prior_returns + 1) * (y + z)
        return Fraction(y, denominator), Fraction(z, denominator)

    (a, b), (c, d), (e, f) = map(project, vertices)
    # Double Euclidean area is the probability under normalized root area.
    return abs((c - a) * (f - b) - (e - a) * (d - b))


def observed_variation(cells, prior_returns):
    root_area = projected_area(triangle(()), prior_returns)
    conditional = {word: projected_area(vertices, prior_returns) / root_area
                   for word, vertices in cells.items()}
    fresh = {word: projected_area(vertices, 0) for word, vertices in cells.items()}
    assert sum(conditional.values()) == sum(fresh.values()) == 1
    gains = {word: mass - fresh[word] for word, mass in conditional.items()
             if mass > fresh[word]}
    return sum(gains.values()), set(gains)


def main():
    cells = {word: triangle(word) for word in product(range(4), repeat=3)}
    cases = {3: Fraction(39, 100), 7: Fraction(2563, 4655)}
    for n in (3, 7, 38, 39, 40, 100):
        variation, gains = observed_variation(cells, n)
        if n in cases:
            assert variation == cases[n]
        assert (gains == {(0, 0, 0)}) == (n * n >= 37 * n + 56)
        print(f"{n} prior returns: variation {variation}, {len(gains)} gaining cells")

    # Rigorous interval arithmetic at n=3. Bound b=cuberoot(4) by bisection,
    # then use increasing numerator and denominator on this positive interval.
    lower, upper = Fraction(1), Fraction(2)
    for _ in range(80):
        middle = (lower + upper) / 2
        if middle ** 3 < 4:
            lower = middle
        else:
            upper = middle
    lo = (lower - 1) * (lower + 1) ** 3 / (upper ** 2 + upper + 1) ** 2
    hi = (upper - 1) * (upper + 1) ** 3 / (lower ** 2 + lower + 1) ** 2
    assert Fraction(390079296, 10 ** 9) < lo < hi < Fraction(390079298, 10 ** 9)
    assert Fraction(39, 100) < lo

    # The continuous n=7 crossing is s=3/7. Independently evaluate both cap laws.
    cut = Fraction(3, 7)
    inherited = (8 * cut / (1 + 7 * cut)) ** 2
    fresh = cut ** 2
    assert inherited - fresh == Fraction(27, 49) > cases[7]


if __name__ == "__main__":
    main()
