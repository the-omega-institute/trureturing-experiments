"""Rebuild and check the positive isotropic rank-three comparison exactly."""

import json
from pathlib import Path
from runpy import run_path

from sympy import I, Matrix, Rational as R, cancel, diag, expand
from sympy import eye, factor, simplify, sqrt, symbols, zeros
from sympy import kronecker_product as kron

reference = run_path(str(Path(__file__).with_name("ch39-native-reference-qubit.py")))
X, Y, Z = reference["PAULI"][1:]
LEFT = reference["LEFT"]
P, Q, G = (reference[name] for name in ("P", "Q", "G"))
vec, dyad, expectation, endpoint, choi = (
    reference[name] for name in ("vec", "dyad", "expectation", "endpoint", "choi")
)


def exact(matrix):
    return matrix.applyfunc(simplify)


def unvec(vector):
    return vector.reshape(4, 4).T


def linear_matrix(operator):
    return Matrix.hstack(*(vec(operator(unvec(column))) for column in eye(16).columnspace()))


def isotropic_action(operator):
    singlet = operator[0, 0]
    upper = operator[:1, 1:]
    lower = operator[1:, :1]
    triplet = operator[1:, 1:]
    trace = triplet.trace()
    symmetric_cross = (upper + lower.T) / 2
    triangle = (triplet - triplet.T) / 2
    return Matrix.vstack(
        Matrix.hstack(Matrix([-(3 * singlet + trace) / 2]), symmetric_cross),
        Matrix.hstack(symmetric_cross.T, (trace - singlet) * eye(3) / 2 - triangle),
    )


def resolvent_data(eigenvalue):
    delta = eigenvalue**2 - 3
    singlet = (eigenvalue - R(3, 2)) / delta
    coupling = -1 / (2 * delta)
    cross = (1 / (eigenvalue - 1) + 1 / eigenvalue) / 2
    cross_swap = (1 / (eigenvalue - 1) - 1 / eigenvalue) / 2
    triplet = (1 / eigenvalue + 1 / (eigenvalue + 1)) / 2
    triplet_swap = (1 / eigenvalue - 1 / (eigenvalue + 1)) / 2
    triplet_trace = (eigenvalue + R(3, 2)) / (3 * delta) - 1 / (3 * eigenvalue)
    return singlet, coupling, cross, cross_swap, triplet, triplet_swap, triplet_trace


def resolvent_action(operator, data):
    singlet, coupling, cross, cross_swap, triplet, triplet_swap, triplet_trace = data
    a, b, c, d = operator[0, 0], operator[:1, 1:], operator[1:, :1], operator[1:, 1:]
    return Matrix.vstack(
        Matrix.hstack(Matrix([singlet * a + coupling * d.trace()]), cross * b + cross_swap * c.T),
        Matrix.hstack(cross * c + cross_swap * b.T,
                      triplet * d + triplet_swap * d.T
                      + (coupling * a + triplet_trace * d.trace()) * eye(3)),
    )


def check_boundary(w_iso):
    x, ell = symbols("x ell", real=True)
    spectrum = w_iso.charpoly()
    expected = x**8 * (x - 1)**3 * (x + 1)**3 * (x**2 - 3)
    assert factor(spectrum.as_expr().subs(spectrum.gen, x) - expected) == 0
    data = resolvent_data(x)
    a, h, p, q, r, s, j = data
    inverse = linear_matrix(lambda operator: resolvent_action(operator, data))
    shifted = x * eye(16) - w_iso
    assert (shifted * inverse - eye(16)).applyfunc(cancel) == zeros(16)

    # R_v(A) = Av in column-first vectorization. Test the formula for every complex v
    # with the first coordinate real by checking a symbolic 4-by-4 identity.
    u = symbols("u", real=True)
    real = Matrix(symbols("a0:3", real=True))
    imag = Matrix(symbols("b0:3", real=True))
    w = real + I * imag
    length_squared = (w.H * w)[0].expand()
    v = Matrix.vstack(Matrix([u]), w)
    right_kernel_map = kron(v.T, eye(4))
    off = u * (h * w.H + q * w.T)
    lower = (p * u**2 + r * length_squared) * eye(3) + s * w.conjugate() * w.T + j * w * w.H
    predicted = Matrix.vstack(Matrix.hstack(Matrix([a * u**2 + p * length_squared]), off),
                              Matrix.hstack(off.H, lower))
    assert (right_kernel_map * inverse * right_kernel_map.H - predicted).applyfunc(cancel) == zeros(4)

    m = r + s + j
    numerator = 4 * (x + 1) * ell**2 + 8 * x * (x - 2) * ell + x * (2*x - 3) * (2*x - 1)
    denominator = 4 * x**2 * (x - 1) * (x**2 - 3)
    determinant = (a * (1 - ell) + p * ell) * (p * (1 - ell) + m * ell) - (h - q)**2 * ell * (1 - ell)
    assert cancel(determinant - numerator / denominator) == 0
    ell_vertex = x * (2 - x) / (x + 1)
    assert cancel(numerator - 4*(x + 1)*(ell - ell_vertex)**2
                  - 3*x*(4*x**2 - 7*x + 1)/(x + 1)) == 0

    optimum = (7 + sqrt(33)) / 8
    cutoff = (7 - sqrt(33)) / 8
    assert simplify(4 * optimum * cutoff) == 1
    assert simplify(ell_vertex.subs(x, optimum)) == R(1, 4)
    assert R(3, 2) < optimum < sqrt(3)

    # Take a kernel of the 2-by-2 compression, lifting it with the resolvent.
    ell_star = simplify(ell_vertex.subs(x, optimum))
    ratio_squared = simplify(ell_star / (1 - ell_star))
    ratio = sqrt(ratio_squared)
    a, h, p, q, r, s, j = (simplify(term.subs(x, optimum)) for term in data)
    v = Matrix([1, 0, 0, I * ratio])
    z = Matrix([(h - q) * ratio_squared, 0, 0, -I * ratio * (a + p * ratio_squared)])
    witness = exact(resolvent_action(dyad(z, v), (a, h, p, q, r, s, j)))
    assert exact(witness * v) == zeros(4, 1)
    transverse = (1 + sqrt(33)) / 6
    displayed = diag(-R(1, 3), transverse, transverse, 1)
    displayed[0, 3] = displayed[3, 0] = -I / sqrt(3)
    assert witness[3, 3] != 0
    assert exact(witness - witness[3, 3] * displayed) == zeros(4)
    assert transverse > 0 and displayed.extract([1, 2, 3], [1, 2, 3]).det() > 0
    assert exact((optimum * eye(16) - w_iso) * vec(witness) - vec(dyad(z, v))) == zeros(16, 1)
    assert simplify((vec(witness).H * (optimum * eye(16) - w_iso) * vec(witness))[0]) == 0
    return optimum, cutoff, ell_star


def physical_expectation(coefficient, inputs, tests):
    assert all(part.is_Rational for col in (*inputs, *tests)
               for entry in col for part in expand(entry).as_real_imag())
    assert sum(expectation(eye(4), col) for col in inputs) == 1
    assert sum(expectation(eye(4), col) for col in tests) == 1
    reference_dimension = len(inputs)
    direct = sum(
        expand((tests[a].H * endpoint(coefficient, dyad(inputs[a], inputs[b])) * tests[b])[0])
        for a in range(reference_dimension) for b in range(reference_dimension)
    )
    operator = sum((dyad(test, source) for test, source in zip(tests, inputs)), zeros(4))
    assert direct == 4 * expectation(choi(coefficient), vec(operator))
    return direct, operator


def main():
    singlet = Matrix([0, 1, -1, 0]) / sqrt(2)
    singlet_projector = dyad(singlet, singlet)
    triplet_projector = eye(4) - singlet_projector
    basis = Matrix.hstack(singlet, *(left * singlet for left in LEFT[1:]))
    assert exact(basis.H * basis) == eye(4)
    coordinates = kron(basis.conjugate(), basis)
    w_iso = -4 * (choi(eye(3)) - eye(16) / 16)
    w_cyclic = -4 * (choi(P) - eye(16) / 16)
    assert exact(Q.H * Q) == eye(2)
    assert [exact(Q * pauli * Q.H) for pauli in (X, Y, Z)] == [Z, X, Y]
    frame = kron(G.conjugate(), G)
    assert exact(frame * w_iso * frame.H) == w_cyclic
    w_cartesian = exact(coordinates.H * w_iso * coordinates)
    assert w_cartesian == linear_matrix(isotropic_action)
    optimum, cutoff, ell_star = check_boundary(w_cartesian)

    scale_three = R(4, 25)
    odd = Matrix([0, 2 - I, 2 + I, 0])
    even_plus, even_minus = Matrix([1, 0, 0, 1]), Matrix([1, 0, 0, -1])
    inputs = [exact(G * column / 22) for column in (4 * odd.conjugate(), 9 * even_plus, 9 * even_minus)]
    tests = [exact(G * column / 22) for column in (4 * odd, 9 * even_plus, 9 * even_minus)]
    assert Matrix.hstack(*inputs).rank() == Matrix.hstack(*tests).rank() == 3
    direct_three, operator_three = physical_expectation(scale_three * P, inputs, tests)
    rank_three_probe = vec(operator_three)
    norm_three = expectation(eye(16), rank_three_probe)
    slope_three = expectation(w_cyclic, rank_three_probe) / norm_three
    assert operator_three.rank() == 3
    assert norm_three == R(9761, 29282)
    assert slope_three == R(15409, 9761)
    assert direct_three == -R(229, 266200)
    assert expectation(choi(scale_three * P), rank_three_probe) / norm_three == -R(2519, 3904400)
    triplet_test = vec(exact(G * triplet_projector * G.H))
    assert expectation(choi(scale_three * P), triplet_test) / 3 == R(1, 400)
    assert cutoff < scale_three < R(1, 6) < R(7, 32)
    assert (1 - 4 * scale_three * R(8, 7)) / 16 == R(47, 2800)
    assert (1 - 3 * scale_three) / 4 == R(13, 100)

    scale_four = R(3, 20)
    normalized = exact(G * (triplet_projector - singlet_projector / 4) * G.H * R(4, 7))
    source_columns = [eye(4)[:, k] / 2 for k in range(4)]
    test_columns = [normalized[:, k] for k in range(4)]
    assert normalized.rank() == 4
    direct_four, operator_four = physical_expectation(scale_four * P, source_columns, test_columns)
    assert operator_four == normalized / 2
    assert direct_four == expectation(choi(scale_four * P), vec(normalized)) == -R(1, 1568)
    floor = simplify((1 - 4 * scale_four * optimum) / 16)
    assert 1 / (4 * sqrt(3)) < scale_four < cutoff
    assert simplify(floor - (19 - 3 * sqrt(33)) / 640) == 0 and floor > 0

    # The largest fixture meets all source-native conditions and the full table ceiling.
    c, d, rho = R(7, 25), R(24, 25), R(72, 125)
    assert scale_three < R(1, 4) < rho**2
    assert (2 - c**2) / 4 < d**8
    assert scale_three < d**4 / 4
    print(json.dumps({
        "rank_three_W_maximum": str(optimum),
        "three_positivity_cutoff": str(cutoff),
        "equality_kernel_triplet_weight": str(ell_star),
        "rank_three_failure": {
            "alpha": str(scale_three), "W_slope": str(slope_three),
            "unit_choi_expectation": "-2519/3904400", "physical_expectation": str(direct_three),
            "triplet_projector_choi_expectation": "1/400", "rank_at_most_two_choi_floor": "47/2800",
        },
        "rank_four_failure": {
            "alpha": str(scale_four), "rank_at_most_three_choi_floor": str(floor),
            "physical_expectation": str(direct_four),
        },
    }, indent=2))


if __name__ == "__main__":
    main()
