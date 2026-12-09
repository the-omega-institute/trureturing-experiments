from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from functools import reduce
from io import StringIO
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    history = run_path(str(Path(__file__).with_name(
        "orthogonal-native-history-record-replay.py"
    )))
action = history["action"]
dot = history["dot"]
catalogue = history["catalogue"]
basis = history["native"]["basis"]
pulse_coefficients = history["pulse_coefficients"]
family = (2, 13, 21, 25, 28, 31, 32, 35, 38, 42, 50, 61)
signs = tuple(tuple(1 - 2 * (gate >> shift & 1) for shift in range(5, -1, -1))
              for gate in range(64))


def vector_sum(left, right):
    return tuple(a + b for a, b in zip(left, right))


def rank_and_determinant(rows):
    matrix = [list(map(Q, row)) for row in rows]
    pivots, determinant = 0, Q(1)
    for column in range(6):
        pivot_index = next((j for j in range(pivots, len(matrix)) if matrix[j][column]), None)
        if pivot_index is None:
            continue
        if pivot_index != pivots:
            matrix[pivot_index], matrix[pivots] = matrix[pivots], matrix[pivot_index]
            determinant = -determinant
        pivot = matrix[pivots]
        determinant *= pivot[column]
        for j in range(pivots + 1, len(matrix)):
            factor = matrix[j][column] / pivot[column]
            if factor:
                matrix[j] = [x - factor * y for x, y in zip(matrix[j], pivot)]
        pivots += 1
    return pivots, determinant if pivots == 6 else Q(0)


# Twice each bilateral matrix has integer entries.
twice_gate = tuple(tuple(zip(*(tuple(2 * t for t in action(left, right, axis))
                               for axis in basis))) for left, right in catalogue)
assert all(value.denominator == 1 for gate in twice_gate for row in gate for value in row)
twice_gate = tuple(tuple(tuple(map(int, row)) for row in gate) for gate in twice_gate)


def cell_table(normal):
    mass = defaultdict(list)
    squared_norm = dot(normal, normal)
    for index, matrix in enumerate(twice_gate):
        target = tuple(dot(row, normal) for row in matrix)
        if dot(normal, target) == squared_norm:
            mass[target[:2]].append(index)
    return mass


def sign_rows(cells):
    return [tuple(map(sum, zip(*(signs[index] for index in gates)))) for gates in cells.values()]


def check_hurwitz():
    units = {tuple(2 * sign * int(value) for value in axis)
             for axis, sign in product(basis, (-1, 1))}
    units.update(product((-1, 1), repeat=4))
    assert len(units) == 24
    ranks = Counter()
    for unit in units:
        rows = sign_rows(cell_table(unit))
        assert all(row[0] + row[3] == 0 for row in rows)
        ranks[rank_and_determinant(rows)[0]] += 1
    assert ranks == {1: 4, 2: 20}
    starts = ((2, 0, 0, 0), (1, 1, 1, 1), (1, 1, 1, -1))
    assert rank_and_determinant([row for start in starts
                                for row in sign_rows(cell_table(start))])[0] == 5


def check_small_denominators():
    samples = []
    for denominator in range(1, 7):
        for a, b, c in product(range(-denominator, denominator + 1), repeat=3):
            remaining = denominator**2 - a*a - b*b - c*c
            if remaining < 0:
                continue
            d = isqrt(remaining)
            if d*d != remaining:
                continue
            for last in {d, -d}:
                normal = (a, b, c, last)
                if next(value for value in normal if value) < 0 or reduce(gcd, normal) > 1:
                    continue
                samples.append(normal)
    assert samples and all(rank_and_determinant(sign_rows(cell_table(normal)))[0] < 6
                           for normal in samples)
    return len(samples)


def check_family():
    first, second = (1, -1, -1, 0), (0, 0, 0, 1)
    polynomials = Counter()
    trajectories = []
    for index, (left, right) in enumerate(catalogue):
        def condition(x):
            return 2 * dot(x, action(left, right, x)) - dot(x, x)

        a, c = condition(first), condition(second)
        b = condition(vector_sum(first, second)) - a - c
        polynomial = (a, b, c)
        polynomials[polynomial] += 1
        assert (index in family) == (polynomial == (0, 0, 0))
        if index in family:
            _, tangent_first, quadratic_first = pulse_coefficients(first, left, right)
            _, tangent_second, quadratic_second = pulse_coefficients(second, left, right)
            assert abs(tangent_first[3]) == 2 and tangent_second[3] == 0
            assert (quadratic_first[3], quadratic_second[3]) == (0, 1)
            trajectories.append((action(left, right, first)[:2], action(left, right, second)[:2]))
    assert polynomials == {
        (1, -4, -1): 6, (2, 0, -2): 6, (0, 0, 0): 12, (1, 4, -1): 6,
        (-4, -4, 0): 6, (-3, 0, -1): 12, (-5, 0, 1): 6, (-4, 4, 0): 6,
        (-6, 0, -2): 2, (3, 0, 1): 2,
    }
    roots = set()
    for (first_a, first_b), (second_a, second_b) in combinations(trajectories, 2):
        delta_a = tuple(a - b for a, b in zip(first_a, second_a))
        delta_b = tuple(a - b for a, b in zip(first_b, second_b))
        assert any(delta_a) or any(delta_b)
        nonzero = next((j for j, value in enumerate(delta_b) if value), None)
        if nonzero is not None:
            root = -delta_a[nonzero] / delta_b[nonzero]
            if all(a + root * b == 0 for a, b in zip(delta_a, delta_b)):
                roots.add(root)
    assert roots == {-1, 0, 1}
    equality_pairs = 0
    for (a, b), (c, d) in combinations(trajectories, 2):
        first_delta = tuple(x - y for x, y in zip(a, c))
        second_delta = tuple(x - y for x, y in zip(b, d))
        constant = dot(first_delta, first_delta)
        linear = 2 * dot(first_delta, second_delta)
        quadratic = dot(second_delta, second_delta) - 2
        assert constant >= 0 and constant + linear / 4 + quadratic / 16 >= 0
        if quadratic > 0 and 0 < -linear / (2 * quadratic) < Q(1, 4):
            assert constant - linear**2 / (4 * quadratic) >= 0
        equality_pairs += int(constant == linear == quadratic == 0)
    assert equality_pairs == 6
    cells = cell_table((4, -4, -4, 1))
    assert {gate for row in cells.values() for gate in row} == set(family)
    assert len(cells) == 12 and all(len(row) == 1 for row in cells.values())
    assert min(sum((a - b)**2 for a, b in zip(x, y)) for x, y in combinations(cells, 2)) == 8
    assert rank_and_determinant([signs[i] for i in family[:6]]) == (6, -128)
    seed = (4, -4, -4, 1)
    rejected = [abs(dot(seed, action(left, right, seed)) / 49 - Q(1, 2))
                for index, (left, right) in enumerate(catalogue) if index not in family]
    assert min(rejected) == Q(1, 98)
    def crossing(t):
        return (1 - 4*t - t*t)**2 - 8*t*t*(3 + t*t)

    low, high = Q(1108, 10000), Q(1109, 10000)
    assert 1 - 4*high - high**2 > 0 and crossing(low) > 0 > crossing(high)
    assert low**2 / (2 * (3 + low**2)) > Q(45, 1000)**2


def main():
    check_hurwitz()
    check_family()
    samples = check_small_denominators()
    print("PASS: Hurwitz rank five, twelve distinct rational-family cells and a rank-six minor.")
    print(f"PASS: all {samples} primitive rational starts through denominator six and the common belt.")


if __name__ == "__main__":
    main()
