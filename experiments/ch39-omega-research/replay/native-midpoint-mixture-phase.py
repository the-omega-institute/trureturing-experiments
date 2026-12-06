"""Exact native midpoint mixture observation ranks and idle contrast."""

from fractions import Fraction
from itertools import product


def mul(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def representative(q):
    return q if next(x for x in q if x) > 0 else tuple(-x for x in q)


def rank(rows):
    pivots = {}
    for source in rows:
        row = list(map(Fraction, source))
        for column, pivot in pivots.items():
            coefficient = row[column]
            if coefficient:
                row = [a-coefficient*b for a, b in zip(row, pivot)]
        column = next((j for j, value in enumerate(row) if value), None)
        if column is not None:
            pivots[column] = [x/row[column] for x in row]
    return len(pivots)


trigrams = [(1,) + signs for signs in product((-1, 1), repeat=3)]
units = [tuple(2*s*int(i == j) for i in range(4))
         for j in range(4) for s in (-1, 1)]
units.extend(product((-1, 1), repeat=4))
projective = sorted({representative(q) for q in units})
assert len(units) == 24 and len(projective) == 12

probe = (1, 2, 4, 17)
assert sum(probe) % 2 == 0
assert sum(x*x for x in probe) == 310
signed_overlaps = {sum(q*p for q, p in zip(x, probe)) for x in units}
assert len(signed_overlaps) == 24
levels = sorted({abs(v)//2 for v in signed_overlaps})
assert levels == [1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 17]
assert sum(x*x for x in levels) == 3 * 310


def observation_matrix(projective_mode):
    analyzers = projective if projective_mode else units
    rows = []
    for x in analyzers:
        pulled = [tuple(4*v for v in x)] + [
            mul(mul(conjugate(a), x), b) for a in trigrams for b in trigrams
        ]
        if projective_mode:
            pulled = [representative(y) for y in pulled]
        for y in analyzers:
            target = tuple(4*v for v in y)
            rows.append([int(v == target) for v in pulled])
    return rows


signed = observation_matrix(False)
unsigned = observation_matrix(True)
assert rank(signed) == 58
assert rank(unsigned) == 40
assert rank([row[1:] for row in signed]) == 57
assert rank([row[1:] for row in unsigned]) == 39

# Projective normal Klein subgroup consists of the four coordinate units.
klein = {tuple(2*int(i == j) for i in range(4)) for j in range(4)}


def same_coset(x, y):
    # x,y are doubled units; four times a doubled unit represents
    # their left-quotient after quaternion multiplication by conj(x).
    return representative(mul(conjugate(x), y)) in {
        tuple(2*z for z in a) for a in klein
    }


contrast = []
for x in projective:
    for y in projective:
        contrast.append(Fraction(int(x == y)) -
                        Fraction(int(same_coset(x, y)), 4))
assert sum(x*x for x in contrast) == 9
assert sum(abs(x) for x in contrast) == 18
for gate in range(65):
    trace = sum(c*row[gate] for c, row in zip(contrast, unsigned))
    assert trace == (9 if gate == 0 else 0)

print("Signed observation ranks (gate-only, with idle): 57, 58.")
print("Projective observation ranks (gate-only, with idle): 39, 40.")
print("Idle contrast and finite DFT support verified exactly.")

# When the terminal signed gate is registered, only ten first gates are
# consistent with its two-step factorizations. Idle is the eleventh choice.
gate_pairs = list(product(trigrams, repeat=2))
one_side = {}
for target in trigrams:
    for sign in (1, -1):
        options = [
            first for first in trigrams
            if any(mul(second, first) == tuple(2*sign*x for x in target)
                   for second in trigrams)
        ]
        assert len(options) == (3 if sign == 1 else 1)
        one_side[target, sign] = options

conditional_columns = []
for a, b in gate_pairs:
    first_columns = [
        gate_pairs.index((c, d)) + 1
        for sign in (1, -1)
        for c in one_side[a, sign]
        for d in one_side[b, sign]
    ]
    assert len(set(first_columns)) == 10
    conditional_columns.append([0] + first_columns)

ordered_axes = [tuple(2*int(i == j) for i in range(4)) for j in range(4)]
ordered_axes.extend(trigrams)


def axis_blocks(projective_mode):
    blocks = []
    for x in ordered_axes:
        pulled = [tuple(4*v for v in x)] + [
            mul(mul(conjugate(a), x), b) for a, b in gate_pairs
        ]
        if projective_mode:
            pulled = [representative(y) for y in pulled]
        blocks.append([[int(v == y) for v in pulled] for y in sorted(set(pulled))])
    return blocks


def restricted_rows(blocks, selected, columns):
    return [[row[j] for j in columns] for i in selected for row in blocks[i]]


def strictly_positive_shifted_gram(rows, shift):
    size = len(rows[0])
    a = [[sum(row[i]*row[j] for row in rows) -
          (shift if i == j else 0) for j in range(size)] for i in range(size)]
    a = [[Fraction(value) for value in row] for row in a]
    for k in range(size):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, size):
            for j in range(k+1, size):
                a[i][j] -= a[i][k]*a[k][j]/pivot
    return True


from itertools import combinations
for mode, cardinality, chosen, count in (
    (False, 3, (0, 4, 5), 48),
    (True, 4, (0, 1, 4, 5), 288),
):
    blocks = axis_blocks(mode)

    def universal(selected):
        return all(rank(restricted_rows(blocks, selected, columns)) == 11
                   for columns in conditional_columns)

    # If no set of cardinality k-1 works, no smaller set works either.
    assert not any(universal(s) for s in combinations(range(12), cardinality-1))
    assert sum(universal(s) for s in combinations(range(12), cardinality)) == count
    assert universal(chosen)
    assert all(strictly_positive_shifted_gram(
        restricted_rows(blocks, chosen, columns), Fraction(3, 10))
        for columns in conditional_columns)
    print(f"Conditional projective mode={mode}: universal axes={cardinality}, "
          f"number of minimal sets={count}, certified Gram lower bound=3/10.")
