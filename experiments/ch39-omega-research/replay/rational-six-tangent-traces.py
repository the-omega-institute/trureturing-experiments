"""Certify the six equal-clock traces on the normal-arc four-vertex carrier."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational, eye


def cofactor_normal(rows, indices):
    return Matrix([(-1)**column * rows.extract(indices, [j for j in range(4) if j != column]).det()
                   for column in range(4)])


def word_rows(words, letters, product):
    rows = []
    for word in words:
        result = (1, 0, 0, 0)
        for letter in word:
            result = product(letters[letter], result)
        rows.append(result)
    return Matrix(rows)


def complementary_normals(rows):
    indices = range(rows.rows)
    normals = {group: cofactor_normal(rows, group) for group in combinations(indices, 3)}
    return [(normal, normals[tuple(j for j in indices if j not in group)])
            for group, normal in normals.items() if 0 in group]


def check_longer_packet(letters, product):
    words = ('RRRRRRRLRRRR', 'RRRRLLLLLLLL', 'LRRRRRLLLLLR',
             'LLRLLLLLRRLR', 'RRRRRRRRRRLL', 'LLLLLRRLRRRL')
    rows = word_rows(words, letters, product)
    s3, s4, c = Rational(7, 50), Rational(1, 25), Rational(13, 20)
    squared_scale = 2550**len(words[0])
    for count, bound in ((3, s3), (4, s4)):
        for group in combinations(range(len(words)), count):
            submatrix = rows[list(group), :]
            shifted_gram = submatrix*submatrix.T - squared_scale*bound**2*eye(count)
            assert all(shifted_gram[:j, :j].det() > 0 for j in range(1, count+1))
    for normal, other in complementary_normals(rows):
        assert normal.dot(other)**2 > c**2*normal.dot(normal)*other.dot(other)
    product_lower = min(s4**2/4, c**2*s3**2/24)
    assert Rational(32, 9)*product_lower**2 > Rational(1, 1600)**2


def main():
    arithmetic = run_path(str(Path(__file__).with_name('rational-spin-two-squares.py')))
    product, conjugate = (arithmetic[key] for key in ('product', 'conjugate'))
    normals = ((1, 7, 0, 0), (-1, 7, 0, 0), (1, 0, 7, 0), (1, 0, 0, 7))

    def edge(i, j):
        w, x, y, z = product(conjugate(normals[j]), normals[i])
        return 50 + w, x, y, z

    def loop(chain):
        result = (1, 0, 0, 0)
        for i, j in zip(chain, chain[1:]):
            result = product(edge(i, j), result)
        return result

    letters = {'L': (50, 0, 7, 1), 'R': (50, 0, -1, 7)}
    for label, chain in (('L', (0, 1, 2, 0)), ('R', (0, 1, 3, 0))):
        assert loop(chain) == tuple(9800*coordinate for coordinate in letters[label])
    assert all(sum(x*x for x in letter) == 2550 for letter in letters.values())

    words = ('LLLL', 'LLRR', 'LRRR', 'RLRL', 'RRLL', 'RRLR')
    rows = word_rows(words, letters, product)
    indices = range(len(words))

    four_by_four = [rows[list(group), :] for group in combinations(indices, 4)]
    assert [submatrix.det() % 101 for submatrix in four_by_four] == [
        17, 78, 9, 67, 26, 66, 30, 16, 10, 35, 73, 21, 28, 84, 4]
    triples = list(combinations(indices, 3))
    paired = complementary_normals(rows)
    assert [left.dot(right) % 101 for left, right in paired] == [85, 64, 99, 19, 93, 93, 16, 82, 10, 13]

    # Quantitative lower bounds on every subframe and on every complementary normal overlap.
    scale = 2550**2
    subframe_bounds = ((triples, 173), (list(combinations(indices, 4)), 700))
    for groups, inverse_bound in subframe_bounds:
        for group in groups:
            normalized = rows[list(group), :] / scale
            assert (normalized*normalized.T).inv().trace() < inverse_bound**2
    overlaps = [left.dot(right)**2 / (left.dot(left)*right.dot(right)) for left, right in paired]
    assert min(overlaps) > Rational(3, 100)**2
    lower = min(Rational(1, 700)**2 / 4, Rational(3, 100)**2 * Rational(1, 173)**2 / 24)
    assert lower > Rational(1, 900_000_000)
    check_longer_packet(letters, product)
    print('Certified both six-trace packets, including separation by projective chord divided by 1600.')


if __name__ == '__main__':
    main()
