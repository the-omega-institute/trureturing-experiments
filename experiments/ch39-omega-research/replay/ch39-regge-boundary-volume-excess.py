"""Verify the Gram example and the boundary-layer probability constants."""
from fractions import Fraction as F
from itertools import permutations
from math import prod


def determinant(matrix):
    indices = range(len(matrix))
    total = F(0)
    for perm in permutations(indices):
        inversions = sum(perm[i] > perm[j] for i in indices for j in indices if i < j)
        total += (-1)**inversions * prod(matrix[i][perm[i]] for i in indices)
    return total


def gram(body_length):
    def edge(i, j):
        if i == j:
            return 0
        return body_length if {i, j} == {0, 4} else 1
    return [[(F(edge(0, i)) + edge(0, j) - edge(i, j))/2
             for j in range(1, 5)] for i in range(1, 5)]


def main():
    g, h = gram(F(2, 15)), gram(F(1))
    vals = (F(2, 15), F(38, 25), F(1), F(1))
    assert determinant(h) == F(5, 16)
    assert determinant(g) == F(19, 300) > F(1, 16)
    for z in range(5):  # five points determine the degree-four pencil
        shifted = [[g[i][j] + z*h[i][j] for j in range(4)] for i in range(4)]
        assert determinant(shifted) == determinant(h)*prod(v+z for v in vals)
    assert (sum(1/v for v in vals)**2/4 - sum(1/v**2 for v in vals)/2) == F(-1280, 361)
    assert F(6144, 24*256)**2 * determinant(g) < 1
    # Raise both positive sides to clear the fourth root and the 1919th root.
    assert 125 < (F(1705, 10**11) * F(101, 100)**1919)**4
    assert 125 < (F(1001151, 10**6)*F(1918, 1919))**(4*1919)
    print("Conditional one-percent tail < 1.705e-8, mean excess < 0.001151.")
    print("Lattice example has unscaled V''/V = -1280/361.")


if __name__ == "__main__":
    main()
