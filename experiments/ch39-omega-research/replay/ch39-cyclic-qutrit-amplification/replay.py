"""Check the signed cyclic Choi matrix and qutrit model witnesses exactly."""
from hashlib import sha256
import json

import sympy as sp

R, i = sp.Rational, sp.I
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -i], [i, 0]])
Z = sp.diag(1, -1)
pauli = [X, Y, Z]
kron = sp.kronecker_product
I2, I4, I16 = (sp.eye(d) for d in (2, 4, 16))
left = [kron(sigma, I2) for sigma in pauli]
right = [kron(I2, sigma) for sigma in pauli]
P = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
Q = (I2 + i * sum(pauli, sp.zeros(2))) / 2
G = kron(Q, I2)


def exact(matrix):
    return matrix.applyfunc(sp.simplify)


def vec(matrix):
    return matrix.T.reshape(16, 1)


def dyad(source, target=None):
    return source * (source if target is None else target).H


def commutator(first, second):
    return first * second - second * first


def channel(coefficient, matrix):
    return exact(
        sp.trace(matrix) * I4 / 4
        - sum(
            (coefficient[a, b] * commutator(left[a], commutator(right[b], matrix))
             for a in range(3) for b in range(3)),
            sp.zeros(4),
        ) / 4
    )


def choi(coefficient):
    return sp.BlockMatrix([
        [channel(coefficient, I4[:, a] * I4[:, b].T) / 4 for b in range(4)]
        for a in range(4)
    ]).as_explicit()


def form(matrix, vector):
    return sp.simplify((vector.H * matrix * vector)[0])


s = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
triplets = [sigma * s for sigma in left]
F = sp.Matrix.hstack(s, *triplets)
U = kron(G.conjugate(), G)
assert exact(F.H * F) == I4
assert exact(Q.H * Q) == I2
assert [exact(Q * sigma * Q.H) for sigma in pauli] == [Z, X, Y]

# Verify the entire uncompressed pencil in the orthonormal Pauli product basis.
symbols = sp.symbols("k0:9", real=True)
K = sp.Matrix(3, 3, symbols)
J = choi(K)
pauli_product = sp.Matrix.hstack(*(
    vec(kron(a, b)) / 2 for a in [I2, *pauli] for b in [I2, *pauli]
))
assert exact(pauli_product.H * pauli_product) == I16
expected = sp.zeros(16)
for a in range(3):
    for b in range(3):
        m, n, both = 4 * (a + 1), b + 1, 4 * (a + 1) + b + 1
        expected[0, both] = expected[both, 0] = -K[a, b]
        expected[m, n] = expected[n, m] = K[a, b]
assert exact(4 * pauli_product.H * (J - I16 / 16) * pauli_product) == expected

W = -4 * (choi(sp.eye(3)) - I16 / 16)
W_cyclic = -4 * (choi(P) - I16 / 16)
assert exact(U * W * U.H) == W_cyclic
x = sp.Symbol("x")
char = W_cyclic.charpoly(x).as_expr()
assert sp.factor(char - x**8 * (x*x - 1)**3 * (x*x - 3)) == 0
for sign in (1, -1):
    full_attainer = F * sp.diag(3-sign*2*sp.sqrt(3), 1, 1, 1) * F.H
    assert full_attainer.rank() == 4
    assert exact(sign * W * vec(full_attainer) - sp.sqrt(3) * vec(full_attainer)) == sp.zeros(16, 1)

cutoffs = {
    "1": [R(-1, 6), R(1, 3)],
    "2": [(3 - sp.sqrt(13)) / 4, (5 - sp.sqrt(17)) / 4],
    "3": [(sp.sqrt(2) - 2) / 4, (7 - sp.sqrt(33)) / 8],
    "4": [-1 / (4 * sp.sqrt(3)), 1 / (4 * sp.sqrt(3))],
}
native_ceiling = (R(24, 25)**4) / (2 * sp.sqrt(2-R(7, 25)**2))
assert native_ceiling < R(72, 125)**2 < R(1, 3)
assert cutoffs["2"][1] < native_ceiling
for k in ("1", "2", "3"):
    a, b = cutoffs[k]
    c, d = cutoffs[str(int(k)+1)]
    assert a < c < 0 < d < b


def fixture(t, columns, expected_raw, expected_unit, expected_physical):
    assert cutoffs["2"][0] < t < cutoffs["2"][1]
    assert t < cutoffs["3"][0] or t > cutoffs["3"][1]
    assert abs(t) < R(24, 25)**4 / 4
    assert sum((v.H * v)[0].simplify() for v in columns) == 1
    assert sp.Matrix.hstack(*columns).rank() == 3
    A = exact(sum((dyad(v) for v in columns), sp.zeros(4)))
    assert A.rank() == 3
    A_raw = exact(A * (3 if t > 0 else 6))
    J_t = choi(t * P)
    raw = form(J_t, vec(A_raw))
    unit = raw / exact(A_raw.H * A_raw).trace()
    direct = sp.simplify(sum(
        (a.H * channel(t * P, dyad(a, b)) * b)[0]
        for a in columns for b in columns
    ))
    assert direct == 4 * form(J_t, vec(A))
    assert (raw, unit, direct) == (expected_raw, expected_unit, expected_physical)
    qubit_endpoint = cutoffs["2"][1 if t > 0 else 0]
    floor = sp.simplify((1 - t / qubit_endpoint) / 16)
    assert floor > 0
    return dict(t=str(t), rank=A.rank(), raw_choi=str(raw), unit_choi=str(unit),
                physical=str(direct), sharp_rank_two_floor=str(floor))


fixtures = [
    fixture(R(1, 5), [G * v / sp.sqrt(3) for v in triplets],
            R(-3, 80), R(-1, 80), R(-1, 60)),
    fixture(R(-3, 20), [G * v / sp.sqrt(6) for v in (2*s, I4[:, 0], triplets[2])],
            R(-3, 160), R(-1, 960), R(-1, 480)),
]

# Exact ordinary-positivity boundary attainers from the isotropic floor.
t = sp.Symbol("t", nonnegative=True)
assert form(channel(t * P, dyad(s)), kron(I2, Q)*s) == R(1, 4)-3*t/4
s_cyclic = G*s
assert form(channel(-t * P, dyad(s_cyclic)), s_cyclic) == R(1, 4)-3*t/2

report = json.dumps({
    "sympy": sp.__version__,
    "uncompressed_slope_charpoly": str(sp.factor(char)),
    "ordinary_boundary_attainers": "checked directly",
    "signed_cutoffs": {k: [str(z) for z in v] for k,v in cutoffs.items()},
    "minimal_reference_dimension": 3,
    "certificates": fixtures,
}, indent=2) + "\n"
assert sha256(report.encode()).hexdigest() == "d38476e12579e895b88852260299c3174b5a8f8d9ecb33f82adf90f3fd17d75a"
print("Exact signed cyclic Choi and qutrit witnesses verified.")
