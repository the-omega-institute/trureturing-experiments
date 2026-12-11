"""Exact replay of the ordered quaternion filter and its trace-zero boundary."""
from fractions import Fraction as F
import json
from typing import NamedTuple


class Gaussian(NamedTuple):
    re: F
    im: F = F(0)

    def __add__(self, other):
        return Gaussian(self.re + other.re, self.im + other.im)

    def __neg__(self):
        return self.scale(-1)

    def __mul__(self, other):
        return Gaussian(self.re * other.re - self.im * other.im,
                        self.re * other.im + self.im * other.re)

    def conjugate(self):
        return Gaussian(self.re, -self.im)

    def scale(self, factor):
        return Gaussian(factor * self.re, factor * self.im)


ZERO, ONE, I = Gaussian(F(0)), Gaussian(F(1)), Gaussian(F(0), F(1))
IDENTITY = ((ONE, ZERO), (ZERO, ONE))
X = ((ZERO, ONE), (ONE, ZERO))
Y = ((ZERO, -I), (I, ZERO))
Z = ((ONE, ZERO), (ZERO, -ONE))
PAULI = (X, Y, Z)
ZERO_VEC = (F(0),) * 3
UNIT = (F(1), *ZERO_VEC)
QI = (F(0), F(1), F(0), F(0))
QJ = (F(0), F(0), F(1), F(0))
QK = (F(0), F(0), F(0), F(1))


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def multiply(left, right):
    return tuple(tuple(sum((a * b for a, b in zip(row, col)), ZERO)
                       for col in zip(*right)) for row in left)


def adjoint(matrix):
    return tuple(tuple(entry.conjugate() for entry in col) for col in zip(*matrix))


def linear_combination(*terms):
    return tuple(tuple(sum((mat[r][s].scale(weight) for weight, mat in terms), ZERO)
                       for s in range(2)) for r in range(2))


def trace(matrix):
    return matrix[0][0] + matrix[1][1]


def real_trace(matrix):
    value = trace(matrix)
    require(value.im == 0, "expected a real trace")
    return value.re


def pauli_matrix(t, vector):
    return linear_combination((t, IDENTITY), *zip(vector, PAULI))


def density(vector):
    return linear_combination((F(1, 2), pauli_matrix(1, vector)))


def filter_matrix(w):
    return pauli_matrix(1, w[1:])


def spinor(q):
    imaginary = tuple(tuple((-I) * entry for entry in row)
                      for row in pauli_matrix(0, q[1:]))
    return linear_combination((q[0], IDENTITY), (1, imaginary))


def congruence(g, state):
    return multiply(multiply(g, state), adjoint(g))


def read_bloch(matrix):
    require(matrix == adjoint(matrix), "expected Hermitian Bloch data")
    return tuple(real_trace(multiply(axis, matrix)) for axis in PAULI)


def normalize(matrix):
    weight = real_trace(matrix)
    return linear_combination((1 / weight, matrix)) if weight > 0 else None


def vscale(s, v):
    return tuple(s * a for a in v)


def vadd(a, b):
    return tuple(p + q for p, q in zip(a, b))


def dot(a, b):
    return sum((p * q for p, q in zip(a, b)), F(0))


def cross(a, b):
    return tuple(a[j] * b[k] - a[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def hamilton(q, r):
    a, u = q[0], q[1:]
    b, v = r[0], r[1:]
    return (a * b - dot(u, v), *vadd(vadd(vscale(a, v), vscale(b, u)), cross(u, v)))


def inverse(q):
    return vscale(1 / dot(q, q), (q[0], *vscale(-1, q[1:])))


def ordered_case(w1, w2, x):
    require(w1[0] == w2[0] == 0 and dot(x, x) <= 1, "purity and closed ball")
    c = vadd(UNIT, vscale(-1, hamilton(w1, w2)))
    delta = dot(c, c)
    require(delta > 0, "nonzero ordered coefficient")
    c_inv = inverse(c)
    require(hamilton(c, c_inv) == hamilton(c_inv, c) == UNIT, "two-sided inverse")
    m = hamilton(vadd(w1, w2), c_inv)
    rotated = hamilton(hamilton(c, (F(0), *x)), c_inv)
    u, z = m[1:], rotated[1:]
    require(m[0] == rotated[0] == 0 and dot(z, z) == dot(x, x),
            "pure outgoing parameter and norm-preserving rotation")
    uu, uz = dot(u, u), dot(u, z)
    D = 1 + uu + 2 * uz
    N = vadd(vscale(1 - uu, z), vscale(2 * (1 + uz), u))
    u_plus_z = vadd(u, z)
    require(D == dot(u_plus_z, u_plus_z) + 1 - dot(x, x) and D >= 0,
            "denominator as sum of nonnegative terms")

    left, right = filter_matrix(w1), filter_matrix(w2)
    product = multiply(left, right)
    require(product == multiply(filter_matrix(m), spinor(c)), "outgoing factorization")
    rho = density(x)
    require(congruence(spinor(c), rho) == linear_combination((delta, density(z))),
            "rotation orientation")
    first = congruence(right, rho)
    raw = congruence(product, rho)
    require(raw == congruence(left, first), "right matrix acts first")
    require(raw == linear_combination((delta / 2, pauli_matrix(D, N))),
            "full matrix agreement")
    T, first_T = real_trace(raw), real_trace(first)
    require(T == delta * D and (T == 0) == (dot(x, x) == uu == 1 and u_plus_z == ZERO_VEC),
            "ordered trace and zero locus")

    normalized = normalize(raw)
    output = None
    if T > 0:
        require(first_T > 0 and D > 0, "positive normalization guards")
        second = congruence(left, normalize(first))
        require(real_trace(second) == T / first_T and normalize(second) == normalized,
                "sequential normalized action")
        output = read_bloch(normalized)
        require(output == vscale(1 / D, N), "normalized Bloch formula")
    else:
        require(raw == ((ZERO, ZERO), (ZERO, ZERO)) and normalized is None,
                "zero congruence has no trace-one state")
    row = dict(c=c, norm_sq_c=delta, m=m, z=z, D=D, N=N, T=T, first_trace=first_T,
               raw_vector=read_bloch(raw), output=output)
    return row, first


def spin_coordinates(q):
    return ((Gaussian(-q[2], -q[1]),), (Gaussian(q[0], q[3]),))


def check_source_chart():
    # Bilinearity reduces the quaternion-filter intertwiner to these basis inputs.
    for w in (QI, QJ, QK):
        for q in (UNIT, QI, QJ, QK):
            right_k = hamilton(q, QK)
            require(spin_coordinates(right_k)
                    == tuple((I * entry,) for (entry,) in spin_coordinates(q)),
                    "right k acts as the complex unit")
            filtered = vadd(q, hamilton(w, right_k))
            require(spin_coordinates(filtered) == multiply(filter_matrix(w), spin_coordinates(q)),
                    "q - w q (-k) has the source Pauli matrix")


def main():
    check_source_chart()
    require(Y[0][1] == -I and hamilton(QI, QJ) == QK and hamilton(QJ, QI) == vscale(-1, QK),
            "source Hamilton and Pauli signs")
    require(spinor(vscale(-1, QK)) == ((I, ZERO), (ZERO, -I)), "negative k spinor axis")
    half_i, half_j = vscale(F(1, 2), QI), vscale(F(1, 2), QJ)
    x_plus = (F(1, 2), F(0), F(1, 3))
    x_minus = (F(1, 2), F(0), F(-1, 3))
    require(dot(x_plus, x_plus) == dot(x_minus, x_minus) == F(13, 36), "interior input norms")
    plus, _ = ordered_case(half_i, half_j, x_plus)
    reverse, _ = ordered_case(half_j, half_i, x_plus)
    minus, _ = ordered_case(half_i, half_j, x_minus)
    require(plus["c"] == (1, 0, 0, F(-1, 4)) and plus["norm_sq_c"] == F(17, 16),
            "ordered coefficient at the reversal witness")
    require(plus["m"] == (0, F(10, 17), F(6, 17), 0)
            and hamilton(inverse(plus["c"]), vadd(half_i, half_j)) == (0, F(6, 17), F(10, 17), 0),
            "outgoing and incoming quotients differ in the source orientation")
    require(plus["z"] == (F(15, 34), F(-4, 17), F(1, 3)), "c p(x) c inverse orientation")
    require((plus["T"], plus["D"], plus["raw_vector"][2], plus["output"][2])
            == (F(31, 16), F(31, 17), F(3, 16), F(3, 31)), "ordered readout")
    require((reverse["T"], reverse["D"], reverse["raw_vector"][2], reverse["output"][2])
            == (F(35, 16), F(35, 17), F(3, 16), F(3, 35)), "reversed readout")
    require(plus["T"] > 0 and reverse["output"][2] != plus["N"][2] / plus["D"],
            "replace only the ordered law's readout on the same admissible input")
    require(minus["T"] == F(31, 16) and minus["output"][2] == F(-3, 31),
            "state dependence at fixed filters")
    center, _ = ordered_case(half_i, half_j, ZERO_VEC)
    require(center["D"] == F(25, 17) and plus["N"][2] / center["D"] == F(3, 25)
            and center["output"] == (F(4, 5), F(12, 25), 0), "center specialization and denominator control")

    x_boundary = (F(-3, 5), F(-4, 5), F(0))
    antipode = vscale(-1, x_boundary)
    boundary, first = ordered_case(QI, half_j, x_boundary)
    boundary_state = density(x_boundary)
    b00, b01 = boundary_state[0]
    b10, b11 = boundary_state[1]
    require(dot(x_boundary, x_boundary) == 1 and boundary_state == adjoint(boundary_state)
            and b00 == b11 == Gaussian(F(1, 2)) and b00 * b11 == b01 * b10,
            "rank-one PSD input on the boundary")
    require(hamilton(QI, half_j) == vscale(F(1, 2), QK)
            and hamilton(half_j, QI) == vscale(F(-1, 2), QK), "noncommuting boundary filters")
    require(boundary["c"] == (1, 0, 0, F(-1, 2)) and boundary["norm_sq_c"] == F(5, 4)
            and boundary["m"] == QI and boundary["z"] == (-1, 0, 0), "boundary quotient")
    expected_first = linear_combination((F(9, 20), density((F(-1), F(0), F(0)))))
    require(first == expected_first and boundary["first_trace"] == F(9, 20),
            "positive rank-one first step")
    first_vector = read_bloch(normalize(first))
    require(first_vector == (-1, 0, 0) and boundary["D"] == boundary["T"] == 0
            and boundary["N"] == ZERO_VEC and boundary["output"] is None,
            "boundary has no normalized output")
    # The source totalizes real inverse at zero. Its vector output is distinct from
    # the physical normalization result, represented by None above.
    require(vscale(F(0), boundary["raw_vector"]) == vscale(F(0), boundary["N"]) == ZERO_VEC,
            "both totalized vector terms are zero")
    boundary_center, _ = ordered_case(QI, half_j, ZERO_VEC)
    boundary_antipode, _ = ordered_case(QI, half_j, antipode)
    boundary_reverse, _ = ordered_case(half_j, QI, x_boundary)
    require((boundary_center["T"], boundary_antipode["T"], boundary_reverse["T"]) == (F(5, 2), 5, 1)
            and boundary_reverse["output"] == antipode, "boundary controls")

    two_i, negative_half_i = vscale(2, QI), vscale(F(-1, 2), QI)
    require(hamilton(two_i, negative_half_i) == UNIT, "zero coefficient control")
    control_product = multiply(filter_matrix(two_i), filter_matrix(negative_half_i))
    zero_coefficient_T = real_trace(congruence(control_product, density(x_plus)))
    require(zero_coefficient_T == F(9, 4), "positive trace with zero coefficient")

    print(json.dumps(dict(
        ordered_x_plus=plus, reversed_x_plus=reverse, ordered_x_minus=minus,
        center_denominator=center["D"], boundary=boundary,
        boundary_controls=dict(center_T=boundary_center["T"], antipode_T=boundary_antipode["T"],
                               reversed_T=boundary_reverse["T"], first_normalized=tuple(map(int, first_vector))),
        zero_coefficient_positive_trace=zero_coefficient_T,
    ), default=str, sort_keys=True))


if __name__ == "__main__":
    main()
