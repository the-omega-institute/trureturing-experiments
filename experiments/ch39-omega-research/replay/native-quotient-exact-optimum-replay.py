"""Prove the exact max-min score across the 48 guarded projective labels."""

from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

import numpy as np
import sympy as sp


root = Path(__file__).resolve().parent
rank_three = run_path(str(root / 'native-quotient-two-parameter-optimum-replay.py'))
replay = run_path(str(root / 'native-quotient-guard-gap-replay.py'))
score, coupling, radical = (rank_three[key] for key in ('score', 'coupling', 'radical'))
matrix = rank_three['matrix']
reduce_radical = rank_three['reduce_radical']
interval = rank_three['interval']
determinant = rank_three['determinant']
labels = replay['labels']
letters = replay['letters']
half_labels = replay['half_unit_labels']
quadratures = replay['trigram_coefficients']
canonical_guards = np.vstack([quadratures(*letters[i]) for i in (0, 1, 3)])
canonical_half = np.vstack([quadratures(*half_labels[i])[0] for i in (0, 7)])
pauli_scores = [((0, 3), 1), ((1, 0), -1), ((1, 1), 1),
                ((2, 0), 1), ((2, 3), 1)]
canonical_pauli = np.zeros((len(pauli_scores), 15), dtype=int)
for row, (label, sign) in enumerate(pauli_scores):
    canonical_pauli[row, labels.index(label)] = sign

# All score facets are expressed with their actual sqrt(3) coefficients.
# The last six columns represent the guard quadratures, scaled by four.
score_rows = sp.Matrix(canonical_pauli.tolist())
for row, (label, _) in enumerate(pauli_scores):
    if 0 in label:
        score_rows[row, :] = radical * score_rows[row, :] / 2
score_rows = score_rows.col_join(sp.Matrix(canonical_half.tolist()) / 4)
guard_rows = sp.Matrix(canonical_guards.tolist())
constraint_normals = score_rows.col_join(guard_rows).T
pauli_basis = (sp.eye(2), *rank_three['pauli'])
operators = [sp.kronecker_product(pauli_basis[i], pauli_basis[j]) for i, j in labels]
coordinates = sp.Matrix([reduce_radical((matrix * operator).trace() / 4) for operator in operators])
assert (score_rows * coordinates + sp.Matrix([0] * 5 + [sp.Rational(1, 4)] * 2)
        - sp.ones(7, 1) * score).applyfunc(reduce_radical) == sp.zeros(7, 1)
assert (guard_rows * coordinates).applyfunc(reduce_radical) == sp.Matrix([1, 0] * 3)

# The rank-three feasibility replay proves adj(G*) is positive semidefinite
# and nonzero at the isolated root. Its trace on G* vanishes.
adjugate = matrix.adjugate().applyfunc(reduce_radical)
negative_normal = sp.Matrix([
    reduce_radical(-(adjugate * operator).trace()) for operator in operators
])


def reduce_quotient(expression):
    numerator, denominator = sp.cancel(expression).as_numer_denom()
    conjugate = denominator.subs(radical, -radical)
    rational_denominator = reduce_radical(denominator * conjugate)
    assert rational_denominator.is_Rational and rational_denominator != 0
    return reduce_radical(numerator * conjugate) / rational_denominator


multipliers = (constraint_normals[:13, :].inv() * negative_normal[:13, :]).applyfunc(reduce_quotient)
residual = (constraint_normals * multipliers - negative_normal).applyfunc(reduce_radical)
assert residual == sp.Matrix([0] * 13 + [determinant.diff(coupling) / 2, 0])
assert all(interval(weight)[0] > 0 for weight in multipliers[:7])
print('PASS. The canonical branch has an exact positive score multiplier on every selected facet.')

# These transformations preserve positivity. The proper rotations are
# unitary conjugations on each qubit. Spin flip is conjugation in the
# computational basis followed by a Y conjugation on each qubit.
# The other optional transform exchanges the two factors after conjugation.
proper_rotations = []
for order in permutations(range(3)):
    parity = (-1) ** sum(order[i] > order[j] for i, j in combinations(range(3), 2))
    for flips in product((-1, 1), repeat=3):
        if np.prod(flips) == parity:
            proper_rotations.append(np.diag(flips) @ np.eye(3, dtype=int)[list(order)])
right_convention = np.diag([1, -1, 1])
conjugate_swap = np.zeros((15, 15), dtype=int)
for row, (left, right) in enumerate(labels):
    conjugate_swap[row, labels.index((right, left))] = (-1) ** ((left == 2) + (right == 2))
spin_flip = np.diag([-1 if 0 in label else 1 for label in labels])
identity = np.eye(15, dtype=int)


def row_key(rows):
    return sorted(tuple(row) for row in rows)


def guard_key(guards):
    imaginary = guards[1::2]
    return row_key(guards[::2]), row_key(np.vstack([imaginary, -imaginary]))


def rotate(left, right):
    left_pauli, right_pauli = np.zeros((4, 4), dtype=int), np.zeros((4, 4), dtype=int)
    left_pauli[0, 0] = right_pauli[0, 0] = 1
    left_pauli[1:, 1:] = left
    right_pauli[1:, 1:] = right_convention @ right @ right_convention
    return np.kron(left_pauli, right_pauli)[1:, 1:]


images = []
for left, right in product(proper_rotations, repeat=2):
    rotation = rotate(left, right)
    for exchange, reverse in product((identity, conjugate_swap), (identity, spin_flip)):
        inverse = (rotation @ exchange @ reverse).T
        images.append((guard_key(canonical_guards @ inverse),
                       row_key(canonical_half @ inverse),
                       canonical_pauli @ inverse))

algebraic_leaves = 0


def verify_algebraic(sign_mask, guards, path):
    global algebraic_leaves
    assert len(path) == 2 and all(phase == 0 for _, phase in path)
    current_guards = guard_key(guards)
    current_half = row_key(quadratures(*half_labels[edge])[0] for edge, _ in path)
    current_signs = 2 * ((sign_mask >> np.arange(15)) & 1) - 1
    # The canonical score inequalities follow from the leaf's signed
    # Pauli scores and its two exact real half-unit inequalities.
    assert any(guard_image == current_guards and half_image == current_half
               and (pauli_image @ current_signs == 1).all()
               for guard_image, half_image, pauli_image in images)
    algebraic_leaves += 1


cutoff = Fraction(10297147, 50000000)
assert cutoff < rank_three['center'][0] - rank_three['radius']
replay['verify_full_score'](
    'native-quotient-exact-optimum-duals.json', cutoff, Fraction(0), 24640,
    local_factor=Fraction(1154700538, 10**9), root_upper=Fraction(18817, 10864),
    weight_precision=10**9, verify_algebraic=verify_algebraic,
)
assert algebraic_leaves == 12
print('PASS. The isolated rank-three root is the global maximum of the strict six-phase score.')
