"""Exact two-use adaptive obstruction for the persistent signed prime-clock pulse."""
from itertools import combinations_with_replacement, product
from pathlib import Path
import runpy

from flint import fmpq_mat, fmpz_mat

here = Path(__file__).resolve().parent
delta = runpy.run_path(str(here / "native_persistent_pulse.py"))["diff"]
native = runpy.run_path(str(here / "native_intermediate_pulses.py"))


def flat(matrix):
    return matrix.entries()


def row_basis(matrix):
    reduced, rank = matrix.rref()
    return fmpq_mat(reduced.tolist()[:rank])


def kernel_rows(matrix):
    reduced, rank = matrix.rref()
    rows = reduced.tolist()[:rank]
    pivots = [next(i for i, entry in enumerate(row) if entry) for row in rows]
    free = sorted(set(range(matrix.ncols())) - set(pivots))
    basis = []
    for index in free:
        v = [0] * matrix.ncols()
        v[index] = 1
        for row, pivot in zip(rows, pivots):
            v[pivot] = -row[index]
        basis.append(v)
    return fmpq_mat(basis)


signals = {}
for label in product(range(8), repeat=2):
    left, right = (native["alphabet"][i] for i in label)
    columns = [native["bilateral"](left, e, right) for e in native["units"]]
    gate = flat(fmpq_mat(columns).transpose())
    # Row order (b2,a2,b1,a1). Scaling every unitary by four clears denominators.
    signals[label] = fmpq_mat(4, 64, [x*y for x in gate for y in gate])

positive = [k for k in signals if delta[k] > 0]
negative = [k for k in signals if delta[k] < 0]
pos = row_basis(fmpq_mat([flat(signals[k]) for k in positive]))
neg = row_basis(fmpq_mat([flat(signals[k]) for k in negative]))
assert (pos.nrows(), neg.nrows()) == (22, 34)
combined = fmpq_mat(pos.tolist() + neg.tolist())
relations = kernel_rows(combined.transpose())
intersection = fmpq_mat([v[:pos.nrows()] for v in relations.tolist()]) * pos
assert intersection.rank() == 8
blocked = fmpq_mat(4 * intersection.nrows(), 64, flat(intersection))
assert blocked.rank() == 28
basis, _ = kernel_rows(blocked).numer_denom()
assert basis.nrows() == 36
basis = fmpz_mat(basis)
reduced = {k: fmpz_mat(v.numer_denom()[0]) * basis.transpose() for k, v in signals.items()}

# For symmetric unknowns the coefficient on Y_ab collects both matrix entries.
pairs = list(combinations_with_replacement(range(36), 2))
rho_pairs = list(combinations_with_replacement(range(4), 2))


def symmetric_coefficients(matrix):
    return [matrix[i, j] if i == j else matrix[i, j] + matrix[j, i] for i, j in pairs]


equations = []
for i, j in product(positive, negative):
    matrix = reduced[i].transpose() * reduced[j]
    equations.append(symmetric_coefficients(matrix) + [0]*11)

# Tr_(a2) X = I_(b1) tensor rho_(a1), with X = basis^T Y basis.
for i, j in combinations_with_replacement(range(16), 2):
    left = fmpz_mat([[basis[k, 16*a+i] for k in range(36)] for a in range(4)])
    right = fmpz_mat([[basis[k, 16*a+j] for k in range(36)] for a in range(4)])
    rp = tuple(sorted((i % 4, j % 4)))
    rho_coeff = [-int(i//4 == j//4 and ab == rp) for ab in rho_pairs]
    equations.append(symmetric_coefficients(left.transpose() * right) + rho_coeff + [0])
equations.append([0]*len(pairs) + [int(i == j) for i, j in rho_pairs] + [1])
coefficients = fmpz_mat([row[:-1] for row in equations])
augmented = fmpz_mat(equations)
assert (augmented.nrows(), coefficients.ncols()) == (1001, 676)
assert coefficients.rank() == 358
assert augmented.rank() == 359
print("Cross-class spans 22, 34; intersection 8; causal tester support 36.")
print("Two-use inconsistency: rank(A)=358, rank([A|b])=359.")
