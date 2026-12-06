"""Exact row bounds and vertex decompositions for the two-hidden-phase A and C tables."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

normalized_row = run_path(str(Path(__file__).with_name("matched-return-one-hidden-phase.py")))["normalized_row"]
AXES = ((1, 0), (-1, 0), (0, 1), (0, -1))
SIGNS = tuple(product((-1, 1), repeat=2))


def top_weights(x, y, kind):
    if kind == "A":
        if (x, y) == (0, 0):
            return (Fraction(1, 4),) * 4
        return tuple(int((x, y) == vertex) for vertex in AXES)
    return tuple((Fraction(1, 2) + sx * x) * (Fraction(1, 2) + sy * y) for sx, sy in SIGNS)


def main():
    rows = {word: normalized_row(word) for word in product((-1, 1), repeat=12)}
    assert 1 - Fraction(405317, 30313442) > Fraction(2491, 2509)**2
    assert 8 * Fraction(3, 50)**2 < Fraction(1, 4)**2
    counts = {"A": 0, "C": 0}
    for first, second in combinations(range(12), 2):
        if first // 3 == second // 3 and (first % 3, second % 3) == (0, 1):
            kind = "A"
            vertices = AXES
            max_height = 4
        elif first // 3 % 2 != second // 3 % 2:
            kind = "C"
            vertices = tuple((Fraction(sx, 2), Fraction(sy, 2)) for sx, sy in SIGNS)
            max_height = 5
        else:
            continue
        counts[kind] += 1
        tables = {}
        for word, row in rows.items():
            visible = word[:first] + word[first+1:second] + word[second+1:]
            totals = tables.setdefault(visible, [0, 0, 0])
            for coordinate, value in enumerate(row):
                totals[coordinate] += value
        assert len(tables) == 1024
        top = set()
        for x, y, z in tables.values():
            if z < 0:
                x, y, z = -x, -y, -z
            assert abs(x) <= 8 and abs(y) <= 8 and z <= max_height
            if z == max_height:
                point = (Fraction(x, 4), Fraction(y, 4))
                weights = top_weights(*point, kind)
                assert sum(weights) == 1 and min(weights) >= 0
                for coordinate in range(2):
                    assert sum(weight * vertex[coordinate] for weight, vertex in zip(weights, vertices)) == point[coordinate]
                top.add(point)
        assert set(vertices) <= top
        for vertex in vertices:
            projections = [sum(x * y for x, y in zip(vertex, other)) for other in vertices]
            assert sum(projection > 0 for projection in projections) == 1
    assert counts == {"A": 4, "C": 36}
    print("Verified all 40 two-hidden-phase tables with a diamond or square top face.")


if __name__ == "__main__":
    main()
