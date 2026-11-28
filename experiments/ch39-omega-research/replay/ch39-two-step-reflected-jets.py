"""Exact reflected light-jet identities. Requires python-flint."""

from itertools import combinations, combinations_with_replacement
from math import factorial, prod

from flint import fmpq, fmpq_mat, fmpq_poly

# t=2cos(2pi/5), with t^2+t=1. The rational block realization makes
# elimination over Q(t) checkable using ordinary rational matrices.
t = fmpq_poly([0, 1])
minimal = t*t + t - 1
one = fmpq_poly([1])
zero = one - one
cosine = [one, t/2, -(1+t)/2]
sine = [zero, one, t]
coordinates = [tuple(int(i == j) for j in range(4)) for i in range(4)]
coordinates.append((-1, -1, -1, -1))
modes = [(1, v) for v in coordinates]
modes += [(2, tuple(2*a for a in v)) for v in coordinates]
for v, w in combinations(coordinates, 2):
    modes.append((2, tuple(a+b for a, b in zip(v, w))))
    modes.append((0, tuple(a-b for a, b in zip(v, w))))


def coefficient(v, indices):
    return fmpq(prod(v[i] for i in indices),
                prod(factorial(indices.count(i)) for i in set(indices)))


def system(j, mass):
    rows = []
    rhs = []

    def append(weights, indices, target):
        rows.append([weights[q] * coefficient(v, indices) for q, v in modes])
        rhs.append(target)

    for q in (1, 2):
        append([one*int(q == i) for i in range(3)], (), [0]*5)
    for weights, slope in (([one]*3, 1), (cosine, mass)):
        for i in range(4):
            append(weights, (i,), [slope*int(i == j), 0, 0, 0, 0])
    for indices in combinations_with_replacement(range(4), 2):
        target = [int(indices == tuple(sorted((i, j)))) for i in range(4)]
        append([-s for s in sine], indices, [0, *target])
    for indices in combinations_with_replacement([i for i in range(4) if i != j], 3):
        append([mass-c for c in cosine], indices, [0]*5)

    split = []
    for row in rows:
        reduced = [entry % minimal for entry in row]
        a = [entry[0] for entry in reduced]
        b = [entry[1] for entry in reduced]
        split.append(a+b)
        split.append(b+[u-v for u, v in zip(a, b)])
    targets = []
    for row in rhs:
        reduced = [one*entry % minimal for entry in row]
        targets += [[v[0] for v in reduced], [v[1] for v in reduced]]
    return fmpq_mat(split), fmpq_mat(targets)


def residual(solution, x, h):
    h_value = sum(a*b for a, b in zip(h, x))
    total = zero
    for i, (q, v) in enumerate(modes):
        linear = sum(a*b for a, b in zip(x, v))
        weight = fmpq_poly([sum(solution[k+i, j]*w for j, w in enumerate((1, *h)))
                            for k in (0, 30)])
        total += weight*(sine[q]*fmpq(linear**4, 24) + h_value*fmpq(linear**3, 6))
    return total % minimal


def verify():
    for mass, rank in ((one, 24), (cosine[2], 26), (2*one, 30)):
        for j in (0, 3):
            matrix, _ = system(j, mass)
            assert matrix.rank() == 2*rank
    for mass in range(2, 14):
        solutions = []
        for j in (0, 3):
            matrix, rhs = system(j, mass)
            solutions.append(matrix.solve(rhs))
        first, fourth = solutions
        x4 = (2, 1, -3, 0)
        mixed = (residual(fourth, x4, (1, 0, 1, 0))
                 - residual(fourth, x4, (0, 1, 1, 0))
                 - residual(fourth, x4, (1, 0, 0, 1))
                 + residual(fourth, x4, (0, 1, 0, 1)))
        assert mixed == (84+63*t)/(5*(mass-1))
        base = 49*(1+2*t)*(mass-1)/125
        for a in (-1, 0, 1):
            h = (a, 0, 0, 0)
            assert residual(first, (0, 2, 1, -3), h) == base-fmpq(49*a, 25)
            assert residual(fourth, x4, h) == (
                base+fmpq(21*a, 25)-(56+42*t)*a*a/(5*(mass-1)))
    print("Reflected sine moments: ranks 24, 26, 30; all twelve exact mass evaluations pass.")


if __name__ == "__main__":
    verify()
