"""Exact arithmetic replay for the physical graph and four-dimensional certificate."""

from itertools import product

import numpy as np
from sympy import Float, I, ImmutableMatrix, Matrix, Rational, cancel, eye, expand
from sympy import kronecker_product, simplify, sqrt, symbols, zeros


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_identity(actual, expected, message):
    require(all(simplify(entry) == 0 for entry in actual - expected), message)


def ket(index, dimension):
    return eye(dimension)[:, index]


def swap_pair(i, j, dimension):
    return (ket(dimension * i + j, dimension**2)
            - ket(dimension * j + i, dimension**2)) / sqrt(2)


def w_swap(weights):
    dimension = len(weights)
    matrix = zeros(dimension**2)
    for i, j in product(range(dimension), repeat=2):
        matrix[dimension * j + i, dimension * i + j] = weights[i] * weights[j]
    return matrix


def verify_graph():
    edges = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3))
    modes = Matrix.hstack(*(swap_pair(i, j, 5) for i, j in edges))
    projector = modes * modes.T
    require(modes.T * modes == eye(5), "rank-five orthoprojector")
    t = symbols("t", positive=True)
    weights = (Rational(1), Rational(1), t, t, Rational(0))
    raw_witness = w_swap(weights)
    scale = 2 * (1 + t**2)
    slack = scale / (25 * (25 - scale))
    cap = 1 / (25 - scale)
    state = (eye(25) - raw_witness) * cap
    require(raw_witness.trace() == scale, "witness trace")
    require(cancel(state.trace()) == 1, "state trace")
    check_identity(raw_witness * modes, modes * Matrix.diag(-1, -t, -t, -t, -t),
                   "five lowest modes for 0 < t <= 1")
    readout = cancel((projector * state).trace())
    require(cancel(readout - (6 + 4 * t) * cap) == 0, "physical branch readout")
    require(cancel(t**2 * cap - (23 * cap - 1) / 2) == 0, "branch radicand")

    c = 1 / t
    penalty = Rational(1, 2) + t - c
    dual = projector + c * eye(25) + penalty * Matrix.diag(
        *[int(k in (0, 6)) for k in range(25)]
    )
    edge_terms = zeros(25)
    for i, j in edges:
        ratio = weights[j] / weights[i]
        for phase in (1, I, -1, -I):
            vector = kronecker_product(sqrt(ratio) * ket(i, 5) + phase * ket(j, 5),
                                       sqrt(ratio) * ket(i, 5) - phase * ket(j, 5))
            edge_terms += vector * vector.H / (8 * ratio)
    require(not edge_terms.atoms(Float), "separable certificate uses exact coefficients")
    residual = Matrix.diag(*[
        0 if i == j and i < 4 else c for i, j in product(range(5), repeat=2)
    ])
    check_identity(dual, edge_terms + residual, "physical branch separable dual")
    physical_m = 1 / scale + 4 * t / scale
    require(cancel(c + 2 * penalty / scale - physical_m) == 0, "dual equality")
    diagonal_costs = [sum(i in edge for edge in edges) for i in range(5)]
    tail_dual = projector + Matrix.diag(*[
        Rational(diagonal_costs[i], 2) if i == j else 0
        for i, j in product(range(5), repeat=2)
    ])
    require((edge_terms.subs(t, 1) - tail_dual).applyfunc(simplify) == zeros(25),
            "10b tail separable dual")
    require(simplify((projector / 5).trace()) == 1, "tail pure support trace")
    for i, j in edges:
        product_mode = ket(5 * i + j, 25)
        require((product_mode.T * projector * product_mode)[0] == Rational(1, 2),
                "tail cap attained by coordinate products")

    r = (1 + sqrt(17)) / 2
    eps_first = simplify(slack.subs(t, 2 / r))
    eps_last = Rational(4, 525)
    slope = 5 + 25 * r / 2
    first_readout = Rational(1, 5) + slope * eps_first
    require(simplify(readout.subs(t, 2 / r) - first_readout) == 0,
            "original graph endpoint")
    require(simplify(readout.subs(t, 1) - Rational(10, 21)) == 0, "new endpoint")
    require(simplify(slack.subs(t, 1) - eps_last) == 0, "new endpoint slack")
    secant = simplify((Rational(10, 21) - first_readout) / (eps_last - eps_first))
    require(simplify(secant - (21 * sqrt(17) - 53)) == 0, "exact secant slope")
    require(0 < eps_first < eps_last, "nonempty continuation interval")

    t_sample = Rational(4, 5)
    state_sample = (25 * eye(25) - w_swap((5, 5, 4, 4, 0))) / 543
    check_identity(state.subs(t, t_sample), state_sample, "rational physical matrix")
    require(slack.subs(t, t_sample) == Rational(82, 13575), "rational sample slack")
    require(readout.subs(t, t_sample) == Rational(230, 543), "rational sample readout")
    sample_secant = simplify((Rational(230, 543) - first_readout)
                              / (Rational(82, 13575) - eps_first))
    require(simplify(sample_secant - (543 * sqrt(17) - 845) / 38) == 0,
            "rational sample secant slope")
    eigenvalues = state_sample.eigenvals()
    require(min(eigenvalues) == 0, "rational sample PSD and singular")
    require(sum(multiplicity for value, multiplicity in eigenvalues.items() if value > 0)
            == 22, "rational sample physical rank")
    require(sum(sorted(state_sample.eigenvals(multiple=True), reverse=True)[:5])
            == Rational(230, 543), "rational sample top-five readout")
    print("Physical graph branch, separable duals, secant, and rational state verified.")


def tetrahedral_group():
    x = Matrix([[0, 1], [1, 0]])
    y = Matrix([[0, -I], [I, 0]])
    z = Matrix.diag(1, -1)
    quaternion = [sign * matrix for sign in (1, -1) for matrix in (eye(2), I*x, I*y, I*z)]
    cycle = (eye(2) + I*(x + y + z)) / 2
    group = {ImmutableMatrix((matrix * cycle**power).applyfunc(expand))
             for matrix, power in product(quaternion, range(3))}
    require(len(group) == 24, "24 distinct binary tetrahedral elements")
    for left, right in product(group, repeat=2):
        require((left * right).applyfunc(expand) in group, "group closure")
    for matrix in group:
        require((matrix.H * matrix).applyfunc(expand) == eye(2) and matrix.det() == 1, "SU(2) group")
    return group


def twirl_numerators(group, first_block):
    # 2U is Gaussian integral. The pair action uses 4(U⊗U), so the
    # denominator of the 24-element average is 384. Each integer entry
    # in 4(U⊗U) has absolute value at most 4.
    real_rotations = []
    imag_rotations = []
    for matrix in group:
        blocks = (2 * matrix, 2 * eye(2)) if first_block else (2 * eye(2), 2 * matrix)
        local = Matrix.diag(*blocks)
        paired = kronecker_product(local, local)
        real_rotations.append([[int(entry.as_real_imag()[0]) for entry in row]
                               for row in paired.tolist()])
        imag_rotations.append([[int(entry.as_real_imag()[1]) for entry in row]
                               for row in paired.tolist()])
    real = np.array(real_rotations, dtype=np.int64)
    imag = np.array(imag_rotations, dtype=np.int64)
    real_numerator = (np.einsum("gni,gmj->nmij", real, real)
                      + np.einsum("gni,gmj->nmij", imag, imag))
    imag_numerator = (np.einsum("gni,gmj->nmij", imag, real)
                      - np.einsum("gni,gmj->nmij", real, imag))
    return real_numerator.reshape(256, 256), imag_numerator.reshape(256, 256)


def verify_oblique():
    group = tetrahedral_group()
    a_real, a_imag = twirl_numerators(group, True)
    b_real, b_imag = twirl_numerators(group, False)
    # The absolute intermediate bound 2*256*(2*24*4**2)**2 fits in int64.
    real = b_real @ a_real - b_imag @ a_imag
    imag = b_real @ a_imag + b_imag @ a_real

    def twirl(vector):
        active = [(index, entry) for index, entry in enumerate(vector) if entry != 0]
        flat = zeros(256, 1)
        for (i, left), (j, right) in product(active, repeat=2):
            column = 16 * i + j
            for row in np.flatnonzero((real[:, column] != 0) | (imag[:, column] != 0)):
                value = int(real[row, column]) + I * int(imag[row, column])
                flat[int(row)] += value * left * right / 384**2
        return flat.reshape(16, 16)

    def diag_projector(indices):
        return Matrix.diag(*[int(i in indices) for i in range(16)])

    f_a, f_b = swap_pair(0, 1, 4), swap_pair(2, 3, 4)
    p_a, p_b = f_a * f_a.T, f_b * f_b.T
    sym_a = diag_projector([0, 1, 4, 5]) - p_a
    sym_b = diag_projector([10, 11, 14, 15]) - p_b
    cross = diag_projector([4 * i + j for i, j in product(range(4), repeat=2)
                            if (i < 2) != (j < 2)])
    cross_exchange = zeros(16)
    for i, j in product(range(4), repeat=2):
        if (i < 2) != (j < 2):
            cross_exchange[4*i+j, 4*j+i] = 1
    off = f_a * f_b.T + f_b * f_a.T
    x, y = symbols("x y", real=True)
    seed_k = kronecker_product(x*ket(0, 4)+y*ket(2, 4), x*ket(0, 4)-y*ket(2, 4))
    seed_d = kronecker_product(x*ket(0, 4)+y*ket(2, 4), x*ket(1, 4)+y*ket(3, 4))
    check_identity(twirl(seed_k), x**4*sym_a/3 + y**4*sym_b/3
                   + x**2*y**2*(cross-cross_exchange)/4, "parallel seed twirl")
    check_identity(2*twirl(seed_d), x**4*(p_a+sym_a/3) + y**4*(p_b+sym_b/3)
                   + x**2*y**2*(off+cross/2), "orthogonal seed twirl")
    check_identity(2*twirl(ket(1, 16)), p_a + sym_a/3, "first diagonal seed")
    check_identity(2*twirl(ket(11, 16)), p_b + sym_b/3, "second diagonal seed")

    a, b, c = symbols("a b c", nonnegative=True)
    target_p = (cross-cross_exchange)/2 + a*a*p_a + b*b*p_b + a*b*off
    seed_sum = ((2*c-a*a)*sym_a+(2*c-b*b)*sym_b)/3 + (cross-cross_exchange)/2
    seed_sum += a*a*(p_a+sym_a/3) + b*b*(p_b+sym_b/3) + a*b*(off+cross/2)
    seed_sum += c*(p_a+sym_a/3+p_b+sym_b/3) + (c-a*b/2)*cross
    check_identity(seed_sum, c * eye(16) + target_p, "full oblique separable sum")

    def partial_transpose(matrix):
        return Matrix(16, 16, lambda row, col:
                      matrix[4*(row//4)+(col%4), 4*(col//4)+(row%4)])
    omegas = Matrix.hstack((ket(0, 16)+ket(5, 16))/sqrt(2),
                           (ket(10, 16)+ket(15, 16))/sqrt(2))
    check_identity(omegas.T * partial_transpose(target_p) * omegas,
                   Matrix([[-a*a/2, -1], [-1, -b*b/2]]), "matching PPT obstruction")
    root = (1+sqrt(17-4*a*a*b*b))/4
    require(expand((2*root-a*a)*(2*root-b*b)-4).subs(b*b, 1-a*a).simplify() == 0,
            "threshold root on a²+b²=1")
    t, d, penalty = symbols("t d penalty", nonnegative=True)
    physical_seed_sum = seed_sum + 2*penalty*sym_a/3
    check_identity(physical_seed_sum, c * eye(16) + target_p + 2*penalty*sym_a/3,
                   "physical dual with added symmetric weight")
    c_physical = 1/t + d/2
    p_physical = t - 1/t + Rational(1, 2) - d
    require(cancel(2*c_physical - d - 2/t) == 0, "physical second seed scale")
    require(cancel(2*c_physical - (1-d) + 2*p_physical - 2*t) == 0,
            "physical first seed scale")
    scale = 2 * (1 + t**2)
    m_physical = (1-d+d*t*t+4*t) / scale
    require(cancel(c_physical + 2*p_physical/scale - m_physical) == 0,
            "physical dual reaches the tilted primal result")
    require(cancel((6 + 4*t) - (5 + 1-d+d*t*t+4*t) - d*(1-t*t)) == 0,
            "graph and tilted readout difference")
    print("All 24 group elements and four symbolic seed averages verified exactly.")
    print("Oblique separable sum and matching partial-transpose compression verified.")


if __name__ == "__main__":
    verify_graph()
    verify_oblique()
