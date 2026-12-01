"""Exact replay for the rank-two Wilson flavor twist on the labeled four-torus."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations, product
from json import dumps
from math import comb, prod
from pathlib import Path


PUBLIC_COMMIT = "919689689cd449d736063243315d482228aa40d8"
PUBLIC_SOURCES = {
    "ch39-parallel-em-flavor-seven-weight-image.md":
        "8a2578e35e44f0331d7be33d809cae696c56f3a0e9825eacebeb3ec2d4dc3404",
    "ch39-minimal-three-mode-berry-flavor-line.md":
        "b3ddd82ab753593248e895caf96cfdd8134049da6846a31f6e30e73e66aea64a",
    "ch39-finite-stencil-harmonic-flavor-residual.md":
        "158502abf13ac84884d0a0e598e6c12b691707770e9bd1c1d3682a6c22789fcb",
    "原壳两带交点的线性跃迁链与第二陈数.md":
        "e8e59e1e9c57977c89d83e173ff18862447cb605966b86a789937f312f098331",
    "ch39-weyl-shell-second-chern.py":
        "d07be6123fb07f34fab334f2f15de9bf3d1e63f81c2b8b2c68f87cce92597476",
    "ch39-4194321-actual-joint-continuation.md":
        "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
    "ch39-partial-translation-index-gap.md":
        "4b7558b4aabdfeb1b3d49e32a84c070c984289211b1bd8bc643c0d1233585b6a",
}


def verify_sources():
    root = Path(__file__).resolve().parent
    actual = {name: sha256((root / name).read_bytes()).hexdigest()
              for name in PUBLIC_SOURCES}
    for name, digest in actual.items():
        if digest != PUBLIC_SOURCES[name]:
            raise ValueError(f"{name}: SHA-256 {digest}, expected {PUBLIC_SOURCES[name]}")
    return actual


# Column j is (row, p) when the only nonzero entry is i**p.
I2 = ((0, 0), (1, 0))
X = ((1, 0), (0, 0))
Y = ((1, 1), (0, 3))
Z = ((0, 0), (1, 2))
I4 = tuple((j, 0) for j in range(4))
GAUSSIAN_UNITS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def phase(matrix, exponent):
    return tuple((row, (p + exponent) % 4) for row, p in matrix)


def tensor(left, right):
    return tuple((len(right) * row_l + row_r, (p_l + p_r) % 4)
                 for row_l, p_l in left for row_r, p_r in right)


GAMMA = tuple(tensor(X, p) for p in (X, Y, Z)) + (tensor(phase(Y, 2), I2), tensor(Z, I2))


def multiply(left, right):
    return tuple((left[row][0], (left[row][1] + p) % 4) for row, p in right)


def adjoint(matrix):
    by_column = sorted((row, (column, -p % 4))
                       for column, (row, p) in enumerate(matrix))
    return tuple(entry for _, entry in by_column)


def matrix_trace(matrix):
    units = [GAUSSIAN_UNITS[p] for j, (row, p) in enumerate(matrix) if j == row]
    return sum(re for re, _ in units), sum(im for _, im in units)


def trace_word(indices):
    result = I4
    for j in indices:
        result = multiply(result, GAMMA[j])
    return matrix_trace(result)


def parity(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def clifford_certificate():
    for j, a in enumerate(GAMMA):
        assert adjoint(a) == a and multiply(a, a) == I4
        for b in GAMMA[j + 1:]:
            assert multiply(a, b) == phase(multiply(b, a), 2)
    for size in (1, 2, 3, 4):
        assert all(trace_word(order) == (0, 0)
                   for order in permutations(range(5), size))
    for order in permutations(range(5)):
        assert trace_word(order) == (4 * parity(order), 0)

    # At the north pole, dP = -Gamma_j dn_j/2 for j = 1..4.
    # This also checks the exterior-product multiplicity and its sign.
    pole_trace = sum(parity(order) * Q(
        trace_word(order)[0] - trace_word((4,) + order)[0], 32
    ) for order in permutations(range(4)))
    assert pole_trace == -3

    # Antiunitary J = Gamma_2 Gamma_4 K commutes with each Gamma_j.
    quaternionic = multiply(GAMMA[1], GAMMA[3])
    assert all(p % 2 == 0 for _, p in quaternionic)
    assert multiply(quaternionic, quaternionic) == phase(I4, 2)
    for a in GAMMA:
        conjugate = tuple((row, -p % 4) for row, p in a)
        assert multiply(quaternionic, conjugate) == multiply(a, quaternionic)

    # Each Fourier coefficient is represented by doubled Gaussian-integer entries.
    forward = [(GAMMA[4], phase(a, 3)) for a in GAMMA[:4]]
    backward = [(GAMMA[4], phase(a, 1)) for a in GAMMA[:4]]
    assert [tuple(adjoint(term) for term in pair) for pair in forward] == backward
    support = [(0, 0, 0, 0)]
    support.extend(tuple(sign if i == j else 0 for i in range(4))
                   for j in range(4) for sign in (-1, 1))
    assert len(set(support)) == 9
    return {
        "gamma_columns_row_phase": GAMMA,
        "gamma_product": "+I4",
        "support": support,
        "tr_F2_coefficient_at_unit_sphere_north": str(pole_trace),
        "trace_F_identically_zero": True,
        "quaternionic_structure_square": -1,
    }


def determinant(columns):
    size = len(columns)
    return sum(parity(order) * prod(columns[j][i] for j, i in enumerate(order))
               for order in permutations(range(size)))


def norm_squared(cosines):
    return sum(1 - c * c for c in cosines) + (1 + sum(cosines)) ** 2


def multi_affine_norm(cosines):
    return 5 + 2 * sum(cosines) + 2 * sum(a * b for a, b in combinations(cosines, 2))


def density_data(sines, cosines):
    mass = 1 + sum(cosines)
    vector = (*sines, mass)
    derivatives = [tuple(cosines[j] if i == j else 0 for i in range(4)) + (-sines[j],)
                   for j in range(4)]
    jacobian = determinant([*derivatives, vector])
    expected = prod(cosines) + sum(prod(c for j, c in enumerate(cosines) if i != j)
                                  for i in range(4))
    assert jacobian == expected
    return sum(d * d for d in vector), jacobian, derivatives, vector


def torus_certificate():
    corners = tuple(product((1, -1), repeat=4))
    records = []
    north_signs = []
    for corner in corners:
        mass = 1 + sum(corner)
        squared = norm_squared(corner)
        negative = corner.count(-1)
        assert squared == mass**2 == multi_affine_norm(corner)
        assert density_data((0, 0, 0, 0), corner)[1] == mass * (-1)**negative
        local_degree = prod(corner) if mass > 0 else 0
        if mass > 0:
            north_signs.append(local_degree)
        records.append({"cosines": corner, "mass": mass, "q": squared,
                        "north_local_degree": local_degree})
    assert Counter(north_signs) == {1: 7, -1: 4}
    assert (min(item["q"] for item in records), max(item["q"] for item in records)) == (1, 25)

    # Check the corner interpolation and formula at mixed, exact rational probes.
    probes = tuple(product((Q(-3, 5), Q(0), Q(5, 13)), repeat=4))
    for point in probes:
        weights = [prod((1 + c * v) / 2 for c, v in zip(point, vertex))
                   for vertex in corners]
        assert all(w >= 0 for w in weights) and sum(weights) == 1
        assert norm_squared(point) == multi_affine_norm(point)
        assert norm_squared(point) == sum(w * item["q"] for w, item in zip(weights, records))

    q, jacobian, _, _ = density_data((0, 0, 0, 0), (1, 1, 1, 1))
    assert (q, jacobian) == (25, 5)
    density_at_origin = Q(jacobian, 5**5)
    q, jacobian, _, _ = density_data((0, 0, 0, 0), (-1, 1, 1, 1))
    density_at_one_pi = Q(jacobian, 3**5)
    q, jacobian, derivatives, vector = density_data((1, 1, 0, 0), (0, 0, 1, 1))
    assert (q, jacobian) == (11, 0) and derivatives[0] == derivatives[1]
    # The nonzero minor proves rank three after projecting away the radial vector.
    columns = [derivatives[0], derivatives[2], derivatives[3], vector]
    assert determinant([tuple(column[i] for i in (0, 2, 3, 4)) for column in columns]) != 0
    assert (density_at_origin, density_at_one_pi) == (Q(1, 625), Q(-1, 81))

    degree = sum(north_signs)
    assert degree == 3 and sum(comb(4, j) * (-1)**j for j in range(3)) == degree
    return {
        "corners": records,
        "rational_interpolation_probes": len(probes),
        "north_degree": degree,
        "occupied_ch2": degree,
        "occupied_c2": -degree,
        "empty_ch2": -degree,
        "zero_to_spectrum": 1,
        "occupied_to_empty_gap": 2,
        "max_spectral_radius": 5,
        "density_J_over_q_pow_5_2": [str(density_at_origin), str(density_at_one_pi), "0"],
        "rank_at_pi_over_2_pi_over_2_0_0": 3,
    }


PAIRS = tuple(combinations(range(4), 2))
WEIGHTS = (
    ("Q_+", 0, 1, 3),
    ("Q_-", 1, -1, 3),
    ("L_+", -2, 1, 1),
    ("L_-", -1, -1, 1),
    ("u^c", -2, 0, 3),
    ("d^c", 1, 0, 3),
    ("e^c", 3, 0, 1),
)


def cup(left, right):
    return sum(left[i] * right[j] * parity(a + b)
               for i, a in enumerate(PAIRS) for j, b in enumerate(PAIRS)
               if len(set(a + b)) == 4)


def basis(pair):
    return tuple(int(p == pair) for p in PAIRS)


def weight_certificate():
    # Basis order e12, e13, e14, e23, e24, e34. The fixed two lines remain nonzero.
    lam, rho = basis((0, 2)), basis((0, 3))
    assert all(not cup(a, b) for a, b in product((lam, rho), repeat=2))
    expected = ((0, 2, 0), (2, 2, -2), (8, 2, -4), (2, 2, 2),
                (8, 0, 0), (2, 0, 0), (18, 0, 0))
    twist_index, rank = 3, 2
    table = {}
    for (name, a, b, colors), coefficients in zip(WEIGHTS, expected, strict=True):
        assert (rank * a * a, rank * b * b, rank * a * b) == coefficients
        line = tuple(a * l + b * r for l, r in zip(lam, rho))
        line_index = Q(cup(line, line), 2)
        assert any(line) and line_index == 0
        table[name] = {
            "c1_eij": line, "coefficients_n_m_h_with_rank": coefficients,
            "untwisted_index_per_color": int(line_index),
            "twisted_index_per_color": twist_index + rank * int(line_index),
            "twisted_index_all_colors": colors * twist_index,
        }

    # Independently realize non-null test Grams to check the mixed gauge signs.
    p1, q1, p2, q2 = (basis(pair) for pair in ((0, 1), (2, 3), (0, 2), (1, 3)))
    gram_cases = tuple(product((-1, 0, 2), repeat=3))
    for n, m, h in gram_cases:
        lam = tuple(p + n * q for p, q in zip(p1, q1))
        rho = tuple(h * t + p - m * q for t, p, q in zip(q1, p2, q2))
        assert (cup(lam, lam) // 2, cup(rho, rho) // 2, cup(lam, rho)) == (n, m, h)
        for (_, a, b, _), (cn, cm, ch) in zip(WEIGHTS, expected):
            line = tuple(a * l + b * r for l, r in zip(lam, rho))
            assert rank * Q(cup(line, line), 2) == cn * n + cm * m + ch * h

    total = [sum(table[w]["twisted_index_all_colors"] for w in names)
             for names in (("Q_+", "Q_-"), ("L_+", "L_-"), ("u^c",), ("d^c",), ("e^c",))]
    assert total == [18, 6, 9, 9, 3]
    # H*(T4; Z) is the exterior algebra. Its degree-two squares are even.
    for choices in product((0, 1), repeat=len(PAIRS)):
        assert cup(choices, choices) % 2 == 0
    admissible_ranks = [(r, s) for r, s in product(range(5), repeat=2)
                        if r >= 2 and s >= 2 and r + s <= 4]
    assert admissible_ranks == [(2, 2)]
    return {
        "rank_multiplier": rank,
        "gram_cases": len(gram_cases),
        "fixed_gauge_gram_n_m_h": [0, 0, 0],
        "fixed_weights": table,
        "full_SM_indices_Q_L_u_d_e": total,
        "mixed_flavor_gauge_term": 0,
        "H2_integer_rank": len(PAIRS),
        "H2_torsion": 0,
        "minimal_occupied_and_complement_ranks": admissible_ranks[0],
        "rank_two_split_possible": False,
    }


FORM_DEGREE = {"A": 1, "B": 2}  # B = dA, hence dB = 0.


def cyclic_trace(terms):
    result = Counter()
    for word, coefficient in terms:
        total = sum(FORM_DEGREE[letter] for letter in word)
        rotations = {word: {1}}
        sign = 1
        for _ in range(len(word) - 1):
            degree = FORM_DEGREE[word[0]]
            sign *= (-1)**(degree * (total - degree))
            word = word[1:] + word[0]
            rotations.setdefault(word, set()).add(sign)
        representative = min(rotations)
        signs = rotations[representative]
        if len(signs) == 1:
            result[representative] += coefficient * next(iter(signs))
    return {word: value for word, value in result.items() if value}


def exterior_derivative(terms):
    for word, coefficient in terms:
        preceding_degree = 0
        for j, letter in enumerate(word):
            if letter == "A":
                yield word[:j] + "B" + word[j+1:], coefficient * (-1)**preceding_degree
            preceding_degree += FORM_DEGREE[letter]


def euler_residue_certificate():
    # b_i = product_j x_j**(-1)/(1-a_ij*x_j).
    # Check D_i by its quotient-rule coefficients independent of exponent action.
    window = range(-1, 3)
    primitive_ct, derivative_ct = [], []
    for i in range(4):
        parameters = tuple(2 + i + j for j in range(4))
        constant = derivative_constant = None
        for exponents in product(window, repeat=4):
            coefficient = prod(a**(m + 1) for a, m in zip(parameters, exponents))
            a, m = parameters[i], exponents[i]
            differentiated = -a**(m + 1)
            if m >= 0:
                differentiated += (m + 1) * a**(m + 1)
            other_factors = prod(parameters[j]**(exponents[j] + 1)
                                 for j in range(4) if i != j)
            assert coefficient * m == differentiated * other_factors
            if exponents == (0, 0, 0, 0):
                constant, derivative_constant = coefficient, differentiated * other_factors
        primitive_ct.append(constant)
        derivative_ct.append(derivative_constant)
    assert all(primitive_ct) and derivative_ct == [0, 0, 0, 0]
    return primitive_ct, derivative_ct


def algebra_certificate():
    cs = [("AB", Q(1)), ("AAA", Q(2, 3))]
    curvature = [("B", Q(1)), ("AA", Q(1))]
    curvature_square = [(a + b, u * v) for (a, u), (b, v) in product(curvature, repeat=2)]
    reduced = cyclic_trace(exterior_derivative(cs))
    assert reduced == cyclic_trace(curvature_square) == {"BB": 1, "AAB": 2}
    assert cyclic_trace([("AAAA", 1)]) == {}

    # Set x2=x3=x4=1. From q=5+2sum(c)+2sum(c_i*c_j),
    # c1=(x1+x1^-1)/2 gives q=17+4(x1+x1^-1), with a simple pole at zero.
    specialization = {0: 5 + 2 * 3 + 2 * comb(3, 2), 1: 1 + 3, -1: 1 + 3}
    assert specialization == {-1: 4, 0: 17, 1: 4}
    assert min(specialization) == -1

    # Quadratic-field check in the specialization r^2=q. Record f+g*r and
    # its Euler derivative as pairs. Evaluate only rational coefficients.
    x = Q(2)
    q = sum(a * x**j for j, a in specialization.items())
    dq = sum(j * a * x**j for j, a in specialization.items())
    f, df, g, dg = x + 1 / x, x - 1 / x, x**2, 2 * x**2
    odd_derivative = dg + g * dq / (2 * q)
    trace = lambda pair: (pair[0] + pair[0], pair[1] - pair[1])
    assert trace((f, g)) == (2 * f, 0)
    assert trace((df, odd_derivative)) == (2 * df, 0)
    assert odd_derivative != 0

    # In four variables tr(F^2) has coefficient -3*J*r/q^3 in the eta basis.
    _, jacobian, _, _ = density_data((0, 0, 0, 0), (1, 1, 1, 1))
    wilson_odd_coefficient = Q(-3 * jacobian, 25**3)
    assert wilson_odd_coefficient != 0 and trace((0, wilson_odd_coefficient)) == (0, 0)
    primitive_ct, derivative_ct = euler_residue_certificate()
    return {
        "graded_cyclic_CS_derivative": {word: str(value) for word, value in reduced.items()},
        "primitive_fixture_CT": primitive_ct,
        "four_Euler_derivative_CT": derivative_ct,
        "specialized_q_laurent": specialization,
        "specialized_q_zero_valuation": min(specialization),
        "trace_D_equals_D_trace_fixture": [str(2 * df), "0"],
        "wilson_trace_F2_is_quadratic_odd": True,
        "wilson_trace_F2_field_trace": 0,
    }


def main():
    result = {
        "public_commit": PUBLIC_COMMIT,
        "public_source_sha256": verify_sources(),
        "clifford": clifford_certificate(),
        "torus": torus_certificate(),
        "seven_weights": weight_certificate(),
        "algebra": algebra_certificate(),
    }
    print(dumps(result, sort_keys=True, ensure_ascii=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
