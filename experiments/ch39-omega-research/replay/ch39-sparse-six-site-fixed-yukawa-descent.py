"""Recompute the six-site fixed-Yukawa descent certificate at positive zero 43."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, acb_mat, arb, ctx

SITES = range(6)
ENTRIES = [
    (3 * site + row, 3 * site + col)
    for site in SITES
    for row in range(3)
    for col in range(3)
]


def site_indices(sites):
    return [9 * site + entry for site in sites for entry in range(9)]


def submatrix(matrix, rows, cols):
    return acb_mat([[matrix[row, col] for col in cols] for row in rows])


def adjoint(matrix):
    return matrix.conjugate().transpose()


def column_norm(column):
    return (adjoint(column) * column)[0, 0].real.sqrt()


def matrix_powers(matrix, eye):
    powers = [eye(matrix.nrows())]
    for _ in range(4):
        powers.append(powers[-1] * matrix)
    return powers


def empty_site_maps(a, c, eye):
    ap, cp = matrix_powers(a, eye), matrix_powers(c, eye)

    def linear(row, col, u, v):
        sixth = sum(ap[4 - k][row, u] * cp[k][v, col] for k in range(5))
        fourth = sum(ap[2 - k][row, u] * cp[k][v, col] for k in range(3))
        return 6 * sixth - 48 * fourth

    q = acb_mat([[linear(row, col, u, v) for u, v in ENTRIES] for row, col in ENTRIES])
    j = acb_mat([[6 * a[row, u] * c[v, col] for u, v in ENTRIES] for row, col in ENTRIES])
    return q, j


def yukawa_readout(phases, left, right):
    # The transpose in L_i^T X_i^T R_i interchanges u and v in X[u,v].
    return acb_mat([
        [phases[u // 3] * left[v, row] * right[u, col] for u, v in ENTRIES]
        for row in range(3) for col in range(3)
    ])


def positive_leading_minors(matrix):
    size = matrix.nrows()
    assert size == matrix.ncols()
    for k in range(1, size + 1):
        determinant = submatrix(matrix, range(k), range(k)).det()
        assert determinant.real > 0 and determinant.imag.contains(0), k
    return size


def certify_pair(readout, q, j, support, empty, alpha, beta, eye):
    empty_readout = submatrix(readout, range(9), empty)
    gram = empty_readout * adjoint(empty_readout)
    rank_checks = positive_leading_minors(gram)
    projector = eye(len(empty)) - adjoint(empty_readout) * gram.solve(empty_readout)
    linear = projector * submatrix(q, empty, support)
    cubic = projector * submatrix(j, empty, support)
    unit = eye(len(support))
    lower_checks = positive_leading_minors(adjoint(linear) * linear - alpha**2 * unit)
    upper_checks = positive_leading_minors(beta**2 * unit - adjoint(cubic) * cubic)
    return linear, cubic, (rank_checks, lower_checks, upper_checks)


def certify_ordinate():
    zero = acb.zeta_zero(43)
    lower = arb("129.57870419995605098576803390617997360864095")
    upper = arb("129.57870419995605098576803390617997360864096")
    assert zero.real == arb(1) / 2 and lower < zero.imag < upper
    return tuple(int(bound.zeta_nzeros().unique_fmpz()) for bound in (lower, upper))


def trace_power_derivative(operator, perturbation, power, eye, trace):
    size = operator.nrows()
    value, derivative = eye(size), acb_mat(size, size)
    for _ in range(power):
        derivative = derivative * operator + value * perturbation
        value = value * operator
    result = trace(derivative)
    assert result.imag.contains(0)
    return result.real


def verify_synthetic_example(model, a, b, readout, linear, cubic, eye):
    # Exact synthetic target diag(0.8616, 0.00311, 0.00000615)/32.
    diagonal_values = (86160000, 311000, 615)
    assert diagonal_values[0] > diagonal_values[1] > diagonal_values[2] > 0
    assert 10**10 * sum(v**2 for v in diagonal_values[1:]) < 362**2 * sum(
        v**2 for v in diagonal_values
    )
    target = acb_mat([
        [arb(diagonal_values[row]) / (32 * 10**8) if row == col else 0]
        for row in range(3) for col in range(3)
    ])
    site_readout = submatrix(readout, range(9), site_indices([0]))
    assert not site_readout.det().contains(0)
    site_field = site_readout.solve(target)
    field_norm = column_norm(site_field)
    assert 0 < field_norm < 1

    # S=(0,1) and E=(2,3,4,5), all in the public station order.
    support_field = acb_mat([[site_field[i, 0] if i < 9 else 0] for i in range(18)])
    f = linear * support_field
    direction = -f / column_norm(f)
    empty_readout = submatrix(readout, range(9), site_indices(range(2, 6)))
    residual = empty_readout * direction
    assert all(residual[row, 0].contains(0) for row in range(9))

    site_matrix = acb_mat([[site_field[3 * row + col, 0] for col in range(3)] for row in range(3)])
    zero_site = acb_mat(3, 3)
    field = model["diagonal"]([site_matrix] + [zero_site] * 5)
    delta_blocks = [zero_site] * 2 + [
        acb_mat([[direction[9 * site + 3 * row + col, 0] for col in range(3)] for row in range(3)])
        for site in range(4)
    ]
    delta = model["diagonal"](delta_blocks)
    operator = model["full"](a, b, field)
    zero_hop = acb_mat(18, 18)
    perturbation = model["full"](zero_hop, zero_hop, delta)
    trace = model["trace"]
    assert trace_power_derivative(operator, perturbation, 2, eye, trace).contains(0)
    slope = (
        trace_power_derivative(operator, perturbation, 6, eye, trace)
        - 12 * trace_power_derivative(operator, perturbation, 4, eye, trace)
    )
    normalized = slope / field_norm
    assert normalized < -2

    site_cubic = site_matrix * adjoint(site_matrix) * site_matrix
    cubic_field = acb_mat([[site_cubic[row, col]] for row in range(3) for col in range(3)] + [[0]] * 9)
    predicted = 2 * (adjoint(direction) * (f + cubic * cubic_field))[0, 0].real
    assert slope.overlaps(predicted)
    return field_norm, slope, normalized


def check_public_conventions(sextic, q, readout, a, b):
    # The public quadratic map accepts B and inserts (-1)^k on right hops.
    difference = q - (sextic["quadratic"](a, b, 6) - 12 * sextic["quadratic"](a, b, 4))
    assert all(difference[row, col].contains(0) for row in range(54) for col in range(54))
    # A dense, nonsymmetric complex probe checks the entry and transpose order.
    probe = acb_mat([[acb(k + 1, (k * k + 3) % 31)] for k in range(54)])
    compressed = sextic["compressed_yukawa"](probe)
    vector = readout * probe
    assert all((vector[3 * i + j, 0] - compressed[i, j]).contains(0) for i in range(3) for j in range(3))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the interval checks are active.")
    source = Path(__file__).with_name("ch39-shell-gw-sextic-spectral-mode.py")
    sextic = run_path(str(source))
    model = sextic["w"]
    ctx.prec = 288
    counts = certify_ordinate()
    assert counts == (42, 43)
    yukawa = model["m"]["yuk"]
    selected = yukawa["model"]
    for sign in (1, -1):
        _, kernel = selected["action_kernel"](sign, model["p"], model["q"])
        gap = arb(1) / 100
        count = selected["model"]["model"]["count"]
        assert count(kernel, -gap) == count(kernel, gap) == 18 - 3 * sign
        selected["model"]["calc"]["opposite_modes"](kernel, 3 * sign, gap)

    eye = yukawa["identity"]
    a, b = sextic["a"], sextic["b"]
    q, j = empty_site_maps(a, -b, eye)
    readout = yukawa_readout(model["phases"], yukawa["zero_basis"](1), yukawa["zero_basis"](-1))
    check_public_conventions(sextic, q, readout, a, b)
    totals = [0, 0, 0]
    pairs = 0
    for stations in combinations(SITES, 2):
        support = site_indices(stations)
        empty = site_indices(site for site in SITES if site not in stations)
        alpha, beta = ("16.6", "14.5") if (stations[0] ^ 1) == stations[1] else ("14.5", "13.5")
        linear, cubic, checks = certify_pair(readout, q, j, support, empty, arb(alpha), arb(beta), eye)
        totals = [total + checked for total, checked in zip(totals, checks)]
        pairs += 1
        if stations == (0, 1):
            example_maps = linear, cubic
    assert pairs == 15 and totals == [135, 270, 270]
    norm, slope, normalized = verify_synthetic_example(model, a, b, readout, *example_maps, eye)

    print(f"python-flint {flint.__version__}, {ctx.prec} bits")
    print(f"positive zero 43, endpoint counts {counts}")
    print("public quadratic and Yukawa conventions checked")
    print(f"{pairs} station pairs, positive leading minors (readout, linear, cubic) = {totals}")
    print(f"synthetic example, Frobenius norm = {norm.str(18)}")
    print(f"direct trace slope = {slope.str(18)}")
    print(f"normalized slope = {normalized.str(18)}")


if __name__ == "__main__":
    main()
