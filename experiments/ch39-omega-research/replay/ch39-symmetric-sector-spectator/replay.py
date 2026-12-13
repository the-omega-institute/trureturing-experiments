import json
from itertools import product

from sympy import I, Matrix, Rational, Symbol, diag, eye, expand, kronecker_product
from sympy import sqrt, zeros


kron = kronecker_product
identity2, identity4, identity8 = eye(2), eye(4), eye(8)
X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
paulis = (X, Y, Z)
a, b = Rational(6, 41), Rational(23, 164)
coefficients = (a, a, b)


def commutator(left, right):
    return left * right - right * left


def lift_ab(matrix):
    return kron(matrix, identity2)


def target_ab(matrix):
    output = matrix.trace() * identity4 / 4
    for coefficient, pauli in zip(coefficients, paulis):
        inner = commutator(kron(identity2, pauli), matrix)
        output -= coefficient * commutator(kron(pauli, identity2), inner) / 4
    return output.applyfunc(expand)


def target_cut(matrix):
    partial_trace_ab = sum(
        (matrix[2 * j:2 * j + 2, 2 * j:2 * j + 2] for j in range(4)),
        zeros(2),
    )
    output = kron(identity4 / 4, partial_trace_ab)
    for coefficient, pauli in zip(coefficients, paulis):
        inner = commutator(kron(identity2, pauli, identity2), matrix)
        output -= coefficient * commutator(kron(pauli, identity2, identity2), inner) / 4
    return output.applyfunc(expand)


def projector(columns):
    return columns * columns.H


dicke = Matrix.hstack(*(
    sum((identity8[:, j] for j in range(8) if j.bit_count() == weight), zeros(8, 1))
    / sqrt(size)
    for weight, size in enumerate((1, 3, 3, 1))
))
P = projector(dicke)
Q = identity8 - P
singlet = (identity4[:, 1] - identity4[:, 2]) / sqrt(2)
triplet_projection = identity4 - projector(singlet)
triplet = Matrix.hstack(
    identity4[:, 0], (identity4[:, 1] + identity4[:, 2]) / sqrt(2), identity4[:, 3]
)
assert dicke.H * dicke == identity4 and projector(triplet) == triplet_projection
assert kron(triplet_projection, identity2) * P == P

# Compute the linear spaces of allowed AB Kraus matrices from the cut tests.
variables = [Symbol(f"m{i}{j}") for i, j in product(range(4), repeat=2)]
lift = lift_ab(Matrix(4, 4, variables))
one_way = Q * lift * P
other_way = P * lift * Q
one_way_system = Matrix(list(one_way)).jacobian(variables)
two_way_system = Matrix(list(one_way) + list(other_way)).jacobian(variables)
expected_one_way = [triplet_projection, projector(singlet)]
expected_one_way.extend(triplet[:, i] * singlet.H for i in range(3))
for index, matrix in enumerate(expected_one_way):
    assert Q * lift_ab(matrix) * P == zeros(8)
    if index < 2:
        assert P * lift_ab(matrix) * Q == zeros(8)
assert one_way_system.rank() == 11 and two_way_system.rank() == 14

# Check the four coherent inputs and their one-dimensional output intersections.
zero, one = identity2[:, 0], identity2[:, 1]
plus, minus = (zero + one) / sqrt(2), (zero - one) / sqrt(2)
qubits = (zero, one, plus, minus)
coherent = Matrix.hstack(*(kron(v, v, v) for v in qubits))
assert P * coherent == coherent and coherent.rank() == 4
for comp in (0, 1):
    for transverse in (2, 3):
        assert (coherent[:, comp].H * coherent[:, transverse])[0] != 0
for v in qubits:
    assert (Q * kron(identity4, v)).rank() == 3

spin_pair_sum = sum(
    (kron(s, s, identity2) + kron(s, identity2, s) + kron(identity2, s, s)
     for s in paulis), zeros(8)
)
assert P == identity8 / 2 + spin_pair_sum / 6
zz_on_sector = dicke.H * kron(Z, Z, identity2) * dicke
assert zz_on_sector == diag(1, -Rational(1, 3), -Rational(1, 3), 1)

# The real-coefficient double commutator is Hilbert-Schmidt self-adjoint.
leakage = dicke.H * target_cut(Q) * dicke
singlet_mass = dicke.H * target_cut(kron(projector(singlet), identity2)) * dicke
interaction = (a + b) * identity4 + (a - b) * zz_on_sector
assert leakage == identity4 / 2 - interaction / 6
assert singlet_mass == (identity4 - interaction) / 4
assert list(leakage.diagonal()) == [Rational(37, 82), Rational(167, 369),
                                    Rational(167, 369), Rational(37, 82)]
assert list(singlet_mass.diagonal()) == [Rational(29, 164), Rational(22, 123),
                                         Rational(22, 123), Rational(29, 164)]
spectator_trace_of_Q = sum(
    (Q[2 * j:2 * j + 2, 2 * j:2 * j + 2] for j in range(4)), zeros(2)
)
assert spectator_trace_of_Q == 2 * identity2
assert (coherent[:, 0].H * target_cut(projector(coherent[:, :1])) * coherent[:, 0])[0] == Rational(1, 4)
assert target_cut(projector(coherent[:, :1])) * coherent[:, 0] == coherent[:, 0] / 4

# Independently compute the target Choi polynomial in the computational basis.
choi = zeros(16)
for x, y in product(range(4), repeat=2):
    unit = identity4[:, x] * identity4[:, y].H
    choi[4 * x:4 * x + 4, 4 * y:4 * y + 4] = target_ab(unit)
z = Symbol("z")
assert choi == choi.H
assert 2 * a**2 + b**2 == Rational(1, 16)
choi_polynomial = z * (z - Rational(1, 2)) * (z - Rational(1, 4))**8
for k in coefficients:
    choi_polynomial *= (z - Rational(1, 4))**2 - k**2
assert expand(choi.charpoly(z).as_expr() - choi_polynomial) == 0
assert max(coefficients) < Rational(1, 4)
assert all(sum(choi[4 * x + u, 4 * y + u] for u in range(4)) == int(x == y)
           for x, y in product(range(4), repeat=2))

print(json.dumps({
    "one_way_kraus_space_dimension": 16 - one_way_system.rank(),
    "two_way_kraus_space_dimension": 16 - two_way_system.rank(),
    "coherent_calibration_span_dimension": coherent.rank(),
    "fixed_spectator_intersection_dimension": 1,
    "target_symmetric_leakage_dicke_diagonal": list(map(str, leakage.diagonal())),
    "target_ab_singlet_mass_dicke_diagonal": list(map(str, singlet_mass.diagonal())),
    "reset_symmetric_leakage_constant": "1/2",
    "target_trace_distance_from_sector_and_spectator_preserving_channels_on_000": "3/4",
    "target_choi_rank": 15,
    "target_choi_minimum_eigenvalue": "0",
}, indent=2))
