"""Independent rational certificate for the #3701 common Bell-shift bound."""

import json
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product


BOUND = Q(267, 584)
TARGET = Q(153, 328)
H = (-30, 64, 64, 66)
H_SQUARED = tuple(h * h for h in H)
H_NORM_SQUARED = sum(H_SQUARED)
# For rephased columns, Re t_3 <= 1 and t_1 + t_2 = -1 - t_3.
PAIR_REAL_MAX = H_SQUARED[0] - H_SQUARED[1] + H_SQUARED[3] - H_SQUARED[1]
CAPS = (
    Q(1),
    1 - Q(H_SQUARED[0], H_NORM_SQUARED),
    1 - Q(2 * H_SQUARED[0], H_NORM_SQUARED + PAIR_REAL_MAX),
    Q(1, H_SQUARED[0]) / sum(Q(1, entry) for entry in H_SQUARED),
    Q(0),
)
ROWS = tuple(row for row in product(range(5), repeat=3) if sum(row) == 4)


def endpoint():
    coefficients = (24, 24, 23)
    signs = tuple(tuple(-1 if x in (0, axis) else 1 for x in range(4))
                  for axis in (1, 2, 3))
    assert sum(value * value for value in coefficients) == 41**2
    assert tuple(41 + sum(k * sign[x] for k, sign in zip(coefficients, signs))
                 for x in range(4)) == H
    # In Choi coordinates the diagonal block receives only the cross terms
    # involving the identity and the three equal-axis Pauli products.
    matrix = tuple(tuple(82 * (x == y) - sum(
        k * (sign[x] + sign[y]) for k, sign in zip(coefficients, signs)
    ) // 2 for y in range(4)) for x in range(4))
    assert matrix == ((153, 24, 24, 23), (24, 59, -23, -24),
                      (24, -23, 59, -24), (23, -24, -24, 57))
    assert all(sum(entry * h for entry, h in zip(row, H)) == 0 for row in matrix)
    assert Q(matrix[0][0], 328) == TARGET
    return matrix


def row_upper(rates, caps, budget):
    """A threshold dual certificate for each scalar decoder row."""
    return min(budget * threshold + sum(
        cap * max(0, rate - threshold) for rate, cap in zip(rates, caps)
    ) for threshold in (0, *rates))


def unsplit():
    patterns = eligible = 0
    best = {}
    witness = None
    for rows in combinations_with_replacement(ROWS, 4):
        patterns += 1
        totals = tuple(map(sum, zip(*rows)))
        if not 0 < totals[0] <= totals[1] <= totals[2] <= 8:
            continue
        eligible += 1
        score = sum(row_upper(
            tuple(Q(c, n) for c, n in zip(row, totals)),
            tuple(min(CAPS[c], Q(n, 4)) for c, n in zip(row, totals)), Q(1),
        ) for row in rows) / 4
        best[totals] = max(best.get(totals, 0), score)
        if score == BOUND:
            witness = rows
    assert (patterns, eligible) == (3060, 419)
    assert max(best.values()) == best[(4, 4, 8)] == BOUND
    assert witness == ((0, 2, 2), (0, 2, 2), (2, 0, 2), (2, 0, 2))
    # Fill each row with the faster label at its cap and the other active label.
    totals = (4, 4, 8)
    attained = Q(0)
    for row in witness:
        diagonals = (row[0] * CAPS[2] / 2, row[1] * CAPS[2] / 2, 1 - CAPS[2])
        assert sum(diagonals) == 1
        assert all(0 <= y <= min(CAPS[c], Q(n, 4))
                   for y, c, n in zip(diagonals, row, totals))
        attained += sum(Q(c, n) * y for c, n, y in zip(row, totals, diagonals)) / 4
    assert attained == BOUND
    return patterns, eligible, best, witness


def pattern_data(pairs, split_indices, fixed_rows):
    counts = []
    for (a, b), index in zip(pairs, split_indices):
        row = [0, 0, 0]
        row[a], row[b] = index + 1, 4 - index
        counts.append(tuple(row))
    return tuple(counts) + fixed_rows


def box_upper(pairs, split_indices, fixed_rows, counts, box):
    corners = []
    for fractions in product(*box):
        split_masses = []
        for (a, b), index, fraction in zip(pairs, split_indices, fractions):
            row = [0, 0, 0]
            row[a], row[b] = index + fraction, 4 - index - fraction
            split_masses.append(tuple(row))
        masses = tuple(split_masses) + fixed_rows
        corners.append((masses, tuple(map(sum, zip(*masses)))))

    max_totals = tuple(max(totals[j] for _, totals in corners) for j in range(3))
    if 0 in max_totals or any(all(totals[j] > 8 for _, totals in corners)
                              for j in range(3)):
        return None
    score = Q(0)
    for s, row in enumerate(counts):
        rates = tuple(max(Q(masses[s][j], totals[j]) for masses, totals in corners
                          if totals[j] > 0) for j in range(3))
        caps = tuple(min(CAPS[c], Q(n, 4)) for c, n in zip(row, max_totals))
        score += row_upper(rates, caps, CAPS[1] if s < len(pairs) else Q(1))
    return score / 4


def split_cases(dimension):
    pairs = ((0, 1), (0, 2))[:dimension]
    stats = dict(patterns=0, certified_leaves=0, pruned_leaves=0, subdivisions=0,
                 deepest_grid=0)
    max_bound = Q(0)
    for fixed_rows in combinations_with_replacement(ROWS, 4 - dimension):
        for split_indices in product(range(4), repeat=dimension):
            stats['patterns'] += 1
            counts = pattern_data(pairs, split_indices, fixed_rows)
            pending = [(((Q(0), Q(1)),) * dimension, 0)]
            while pending:
                box, depth = pending.pop()
                stats['deepest_grid'] = max(depth, stats['deepest_grid'])
                bound = box_upper(pairs, split_indices, fixed_rows, counts, box)
                if bound is None:
                    stats['pruned_leaves'] += 1
                elif bound <= BOUND:
                    stats['certified_leaves'] += 1
                    max_bound = max(max_bound, bound)
                else:
                    assert depth < 8, (pairs, split_indices, fixed_rows, box, bound)
                    stats['subdivisions'] += 1
                    halves = tuple(((lo, (lo + hi) / 2), ((lo + hi) / 2, hi))
                                   for lo, hi in box)
                    pending.extend((child, depth + 1) for child in product(*halves))
    assert stats['patterns'] == {1: 2720, 2: 1920}[dimension]
    assert (stats['certified_leaves'] + stats['pruned_leaves']
            == stats['patterns'] + (2**dimension - 1) * stats['subdivisions'])
    return dict(stats, max_certified_bound=str(max_bound))


def main():
    matrix = endpoint()
    overlap = Q(-PAIR_REAL_MAX, 4 * 66**2)
    assert overlap == Q(367, 2178)
    assert CAPS == (1, Q(3137, 3362), Q(121, 146), Q(61952, 101977), 0)
    assert TARGET - BOUND == Q(111, 11972)
    patterns, eligible, best, witness = unsplit()
    print(json.dumps({
        'target_matrix_numerators': matrix,
        'target_matrix_denominator': 328,
        'kernel': H,
        'target': str(TARGET),
        'upper_bound': str(BOUND),
        'gap': str(TARGET - BOUND),
        'same_shift_overlap_lower': str(overlap),
        'kernel_caps': list(map(str, CAPS)),
        'unsplit': {'patterns': patterns, 'eligible': eligible,
                    'maxima_by_totals': {str(n): str(value) for n, value in best.items()},
                    'maximizing_rows': witness},
        'one_split': split_cases(1),
        'two_splits': split_cases(2),
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
