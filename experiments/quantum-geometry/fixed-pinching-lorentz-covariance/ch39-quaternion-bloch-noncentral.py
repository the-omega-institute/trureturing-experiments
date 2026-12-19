"""Exact replay of the ordered quaternion filter and its trace-zero boundary."""
from fractions import Fraction as F
import json
import sys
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


def trace_margin_row(family, n, w1, w2, x, expected_raw, expected_first_trace=None):
    norm1_sq, norm2_sq, x_sq = dot(w1, w1), dot(w2, w2), dot(x, x)
    require(w1[0] == w2[0] == 0 and norm1_sq <= 1 and norm2_sq <= 1 and x_sq <= 1,
            (family, n, "closed filter and state premises"))
    d1, d2 = 1 - norm1_sq, 1 - norm2_sq
    P = d1 * d2
    lower = P**2 / 16

    row, _ = ordered_case(w1, w2, x)
    rho = density(x)
    product = multiply(filter_matrix(w1), filter_matrix(w2))
    raw = congruence(product, rho)
    determinant = product[0][0] * product[1][1] + -(product[0][1] * product[1][0])
    require(real_trace(rho) == 1 and determinant == Gaussian(P),
            (family, n, "input trace and determinant"))
    require(raw == expected_raw, (family, n, "closed matrix entries"))
    trace_value = real_trace(raw)
    require(trace_value == row["T"] == row["norm_sq_c"] * row["D"],
            (family, n, "actual trace and quaternion trace"))
    if expected_first_trace is not None:
        require(row["first_trace"] == expected_first_trace, (family, n, "first trace"))
    if trace_value > 0:
        normalized = normalize(raw)
        require(normalized == linear_combination((1 / trace_value, expected_raw))
                and real_trace(normalized) == 1 and read_bloch(normalized) == row["output"],
                (family, n, "normalized matrix and readout"))
    else:
        require(trace_value == 0 and raw == ((ZERO, ZERO), (ZERO, ZERO))
                and normalize(raw) is None and row["output"] is None,
                (family, n, "zero trace and unavailable normalization"))
    ratio = None
    if P > 0:
        require(0 < lower < trace_value, (family, n, "strict trace margin"))
        ratio = trace_value / P**2
    return dict(family=family, n=n, w1=w1, w2=w2, x=x, x_sq=x_sq,
                d1=d1, d2=d2, P=P, lower=lower, T=trace_value,
                trace_margin=trace_value - lower, ratio=ratio, first_trace=row["first_trace"],
                raw_matrix=raw, output=row["output"], norm_sq_c=row["norm_sq_c"], D=row["D"])


def collinear_margin_row(family, n, a, b, x):
    A, B = (1 + a) * (1 + b), (1 - a) * (1 - b)
    x0, x1, z = x
    upper_right = Gaussian(A * B * x0 / 2, -A * B * x1 / 2)
    upper_diag, lower_diag = (1 + z) * A**2 / 2, (1 - z) * B**2 / 2
    expected = ((Gaussian(upper_diag), upper_right),
                (upper_right.conjugate(), Gaussian(lower_diag)))
    row = trace_margin_row(family, n, vscale(a, QK), vscale(b, QK), x, expected)
    require(row["P"] == A * B and row["T"] == upper_diag + lower_diag,
            (family, n, "collinear deficit and trace"))
    if row["P"] > 0:
        require(row["ratio"] == (1 + z) / (2 * B**2) + (1 - z) / (2 * A**2),
                (family, n, "collinear ratio"))
    return row


def trace_margin_sweep():
    optimum = F(1, 16)
    half = F(1, 2)
    minus_k, plus_k = (F(0), F(0), F(-1)), (F(0), F(0), F(1))
    grid = (2, 3, 4, 10, 100, 1000, 10**6)
    rows = []
    previous_boundary, previous_interior = F(1), F(1)
    for n in grid:
        a = 1 - F(1, n)
        perturbation = F(1, n**5)
        z = -1 + perturbation
        boundary = collinear_margin_row("sharp_boundary", n, a, a, minus_k)
        interior = collinear_margin_row("sharp_interior", n, a, a, (F(0), F(0), z))
        off_axis = collinear_margin_row(
            "sharp_off_axis", n, a, a, (perturbation / 3, 2 * perturbation / 3, z))
        require(boundary["x_sq"] == 1 and interior["x_sq"] < 1 and off_axis["x_sq"] < 1
                and off_axis["raw_matrix"][0][1].re != 0
                and off_axis["raw_matrix"][0][1].im != 0,
                (n, "boundary and two interior states with complex off-axis readout"))
        boundary_ratio = F(n, 2 * n - 1)**4
        interior_ratio = (1 - perturbation / 2) * boundary_ratio + F(1, 2 * n)
        require(boundary["T"] == F(1, n**4) and boundary["P"] == F((2 * n - 1)**2, n**4)
                and optimum < boundary["ratio"] == boundary_ratio < previous_boundary,
                (n, "sharp boundary formulas and descent"))
        require(boundary_ratio < interior["ratio"] == off_axis["ratio"] == interior_ratio
                < min(previous_interior, boundary_ratio + F(1, 2 * n)),
                (n, "sharp interior formula and descent"))
        if n >= 4:
            require(boundary_ratio - optimum <= F(1, 4 * n)
                    and interior_ratio - optimum < F(3, 4 * n), (n, "limit bounds"))
        previous_boundary, previous_interior = boundary_ratio, interior_ratio
        rows.extend((boundary, interior, off_axis))

    thresholds = {"sharp_boundary": ((10, F(1, 12)), (100, F(13, 200))),
                  "sharp_interior": (), "sharp_off_axis": ()}
    for family, cases in thresholds.items():
        thresholds[family] = (*cases, (10**6, optimum + F(1, 10**6)))
        for n, coefficient in thresholds[family]:
            witness = next(row for row in rows if row["family"] == family and row["n"] == n)
            require(witness["ratio"] < coefficient, (family, n, coefficient, "reject larger coefficient"))

    for n in (2, 10, 1000):
        a = 1 - F(1, n)
        for family, left, right in (("left_approach", a, half), ("right_approach", half, a)):
            row = collinear_margin_row(family, n, left, right, minus_k)
            require(row["T"] == F(1, 4 * n**2) and row["ratio"] == F(2 * n, 3 * (2 * n - 1))**2
                    and row["ratio"] > F(1, 9), (family, n, "one-filter endpoint approach"))
            rows.append(row)

    for family, a, b, expected_deficits in (
        ("left_closed", F(1), half, (0, F(3, 4))),
        ("right_closed", half, F(1), (F(3, 4), 0)),
        ("both_closed", F(1), F(1), (0, 0)),
    ):
        zero = collinear_margin_row(family, None, a, b, minus_k)
        antipode = collinear_margin_row(family + "_antipode", None, a, b, plus_k)
        require((zero["d1"], zero["d2"]) == expected_deficits
                and zero["T"] == zero["P"] == zero["lower"] == antipode["P"] == 0
                and zero["ratio"] is antipode["ratio"] is zero["output"] is None
                and antipode["T"] > 0 and antipode["output"] == plus_k,
                (family, "strictness loss and positive antipode"))
        rows.extend((zero, antipode))

    # The left endpoint is the original #3085 rank-one witness. At the right
    # endpoint the input belongs to the right filter's kernel.
    minus_i = (F(-1), F(0), F(0))
    half_j = vscale(half, QJ)
    for n, a in ((10, F(9, 10)), (None, F(1))):
        scale = (1 - a)**2
        a_i = vscale(a, QI)
        require(multiply(filter_matrix(a_i), filter_matrix(half_j))
                != multiply(filter_matrix(half_j), filter_matrix(a_i)), "noncommuting control")
        for family, w1, w2, x, first_trace, trace_value, out_x, out_y in (
            ("noncommuting_left", a_i, half_j, (F(-3, 5), F(-4, 5), F(0)),
             F(9, 20), F(9, 20) * scale, F(-1), F(0)),
            ("noncommuting_right", half_j, a_i, minus_i,
             scale, F(5, 4) * scale, F(-3, 5), F(4, 5)),
        ):
            diagonal = Gaussian(trace_value / 2)
            off_diagonal = Gaussian(trace_value * out_x / 2, -trace_value * out_y / 2)
            expected = ((diagonal, off_diagonal), (off_diagonal.conjugate(), diagonal))
            row = trace_margin_row(family, n, w1, w2, x, expected, first_trace)
            require(row["T"] == trace_value and (row["P"] == 0) == (n is None),
                    (family, n, "noncommuting trace and strict-filter guard"))
            rows.append(row)

    print(json.dumps(dict(coefficient=optimum, grid=grid, thresholds=thresholds, rows=rows),
                     default=str, sort_keys=True))


def aligned_sensitivity_witness():
    def secant_squared(a, b, x, y):
        require(0 <= a < 1 and 0 <= b < 1, "strict aligned filters")
        w1, w2 = vscale(a, QK), vscale(b, QK)
        plus, minus = (1 + a) * (1 + b), (1 - a) * (1 - b)
        scale = plus**2 + minus**2
        kappa, h = (plus**2 - minus**2) / scale, 2 * plus * minus / scale
        outputs = []
        for state in (x, y):
            row, _ = ordered_case(w1, w2, state)
            px, py, z = state
            d = 1 + kappa * z
            require(row["T"] > 0 and row["output"] == (h * px / d, h * py / d, (z + kappa) / d),
                    "aligned specialization of the normalized Bloch output")
            outputs.append(row["output"])
        chord = vadd(x, vscale(-1, y))
        image_chord = vadd(outputs[0], vscale(-1, outputs[1]))
        return dot(image_chord, image_chord) / dot(chord, chord)

    a, b = F(1, 4), F(2, 7)
    A, B = F(1, 2), F(3, 10)
    x, y = (F(4, 17), F(0), F(-15, 34)), (F(36, 725), F(0), F(-429, 1450))
    require(dot(x, x) == A**2 and dot(y, y) == B**2, "equal radii for the two comparisons")
    axial = secant_squared(a, b, (0, 0, -A), (0, 0, -B))
    off_axis = secant_squared(a, b, x, y)
    require(off_axis == F(494551893501, 634591513765) > axial == F(225, 361),
            "tilted inputs beat the southern axial pair")

    moving_radius = []
    for a, b in ((F(1, 2), F(1, 3)), (F(19, 20), F(19, 20)), (F(199, 200), F(199, 200))):
        P = (1 - a*a) * (1 - b*b)
        plus, minus = (1 + a) * (1 + b), (1 - a) * (1 - b)
        kappa = (plus**2 - minus**2) / (plus**2 + minus**2)
        require(0 < kappa < 1 and P == plus * minus, "moving mixed-state radius and deficit")
        secant = 1 / (1 - kappa)
        require(secant_squared(a, b, (0, 0, -1), (0, 0, -kappa)) == secant**2,
                "moving-radius secant from the normalized output")
        require(P**2 * secant == (P**2 + plus**4) / 2 >= F(1, 2),
                "deficit-product scaling")
        moving_radius.append(dict(a=a, b=b, P=P, kappa=kappa, secant=secant, scaled=P**2 * secant))

    print(json.dumps(dict(axial_squared=axial, off_axis_squared=off_axis, moving_radius=moving_radius),
                     default=str, sort_keys=True))


if __name__ == "__main__":
    if sys.argv[1:] == ["--trace-margin-sweep"]:
        trace_margin_sweep()
    elif sys.argv[1:] == ["--aligned-sensitivity-witness"]:
        aligned_sensitivity_witness()
    else:
        main()
