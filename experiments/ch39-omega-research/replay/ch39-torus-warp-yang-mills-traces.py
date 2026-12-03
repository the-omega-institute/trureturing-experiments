"""Exact checks for the metric traces and the rank-five split normalization."""
from itertools import combinations, product
import json

import sympy as s


def check(actual, expected):
    if isinstance(actual, s.MatrixBase) or isinstance(expected, s.MatrixBase):
        difference = (actual - expected).applyfunc(s.simplify)
        if not difference.is_zero_matrix:
            raise AssertionError((actual, expected))
    elif s.simplify(actual - expected) != 0:
        raise AssertionError((actual, expected))


def diagonal_ricci(signs, scales, log_gradients, log_hessians):
    """Ricci at diagonal exponential metric jets via coordinate Christoffels."""
    count = len(signs)
    coord = range(count)
    # Each diagonal entry is signs[i] * scales[i] * exp(log_i - log_i at the point).
    metric = [sign * scale for sign, scale in zip(signs, scales)]
    delta = s.KroneckerDelta
    connection = {}
    derivative = {}
    for i, j, k in product(coord, repeat=3):
        ratio = metric[j] / metric[i]
        gradient = log_gradients[j][i]
        connection[i, j, k] = (
            delta(i, k) * log_gradients[i][j]
            + delta(i, j) * log_gradients[i][k]
            - delta(j, k) * ratio * gradient
        ) / 2
        for l in coord:
            derivative[l, i, j, k] = (
                delta(i, k) * log_hessians[i][j, l]
                + delta(i, j) * log_hessians[i][k, l]
                - delta(j, k) * ratio * (
                    log_hessians[j][i, l]
                    + gradient * (log_gradients[j][l] - log_gradients[i][l])
                )
            ) / 2
    return s.Matrix(count, count, lambda j, k: s.expand(sum(
        derivative[i, i, j, k] - derivative[k, i, j, i]
        + sum(connection[i, i, l] * connection[l, j, k]
              - connection[i, k, l] * connection[l, j, i] for l in coord)
        for i in coord
    )))


def geometry():
    gradient = s.Matrix(s.symbols("a:4", real=True))
    hessian = s.zeros(4)
    for i in range(4):
        for j in range(i, 4):
            hessian[i, j] = hessian[j, i] = s.Symbol(f"a{i}{j}", real=True)
    laplacian = s.trace(hessian)
    gradient_sq = gradient.dot(gradient)
    warp = s.Symbol("w", positive=True)
    grad8 = s.zeros(4, 1).col_join(gradient)
    hess8 = s.diag(s.zeros(4), hessian)
    flat_fiber = s.diag(-1, 1, 1, 1)
    ricci = diagonal_ricci(
        (-1, 1, 1, 1, 1, 1, 1, 1), [warp] * 4 + [s.S.One] * 4,
        [2 * grad8] * 4 + [s.zeros(8, 1)] * 4,
        [2 * hess8] * 4 + [s.zeros(8)] * 4,
    )
    # At normal-coordinate centers the omitted intrinsic second jets add
    # Ric(g4) and Ric(h) to their own blocks, by linearity in second jets.
    check(ricci[:4, :4], -warp * flat_fiber * (laplacian + 4 * gradient_sq))
    check(ricci[:4, 4:], s.zeros(4))
    check(ricci[4:, 4:], -4 * (hessian + gradient * gradient.T))
    scale = s.Symbol("conformal_scale", positive=True)
    change = s.Rational(4, 3)
    conformal_ricci = diagonal_ricci(
        (1, 1, 1, 1), [scale] * 4, [change * gradient] * 4, [change * hessian] * 4
    )
    check(s.trace(conformal_ricci), -4 * laplacian - s.Rational(8, 3) * gradient_sq)

    cosmological, kappa, rho = s.symbols("Lambda kappa rho")
    external, internal = s.symbols("E I")
    total = external + internal
    traces = s.solve(
        [external - 2 * total + 4 * cosmological + 4 * kappa * rho,
         internal - 2 * total + 4 * cosmological],
        (external, internal),
    )
    check(traces[external], 4 * (cosmological - kappa * rho) / 3)
    check(traces[internal], 4 * (cosmological + 2 * kappa * rho) / 3)
    check(traces[internal] + 4 * gradient_sq / 3,
          4 * (cosmological + 2 * kappa * rho + gradient_sq) / 3)
    curvature, scalar_h = s.symbols("lambda R_h")
    equations = [
        4 * (curvature / warp - laplacian - 4 * gradient_sq) - traces[external],
        scalar_h - 4 * (laplacian + gradient_sq) - traces[internal],
    ]
    lap_symbol = hessian[0, 0]
    eliminated = s.solve(equations, (lap_symbol, rho))
    check(3 * eliminated[lap_symbol] + 3 * (laplacian - lap_symbol) + 9 * gradient_sq,
          2 * curvature / warp + scalar_h / 4 - cosmological)


def action_and_frame():
    a, sigma = s.symbols("a sigma")
    # The pure internal norm uses two inverse metrics.
    matter_factor = a**2 * sigma**2 * sigma**-2
    check(s.diff(matter_factor, a).subs(a, 1), 2)
    check(s.diff(matter_factor, sigma), 0)
    y = s.Symbol("y")
    warp = s.Function("A")(y)
    check(s.diff(s.exp(4 * warp), y, 2) / (4 * s.exp(4 * warp)),
          s.diff(warp, y, 2) + 4 * s.diff(warp, y)**2)
    v0, v2, v4, kappa, lam, shift = s.symbols("V0 V2 V4 kappa lambda shift", positive=True)
    frame_scale = v2 / v0
    check(v2 / (kappa * frame_scale), v0 / kappa)
    check((lam / frame_scale) / (v0 / kappa), kappa * lam / v2)
    check(kappa * lam * shift**2 / (v2 * shift**2), kappa * lam / v2)
    check(v4 * shift**4 / (v2 * shift**2)**2, v4 / v2**2)

    # F and C need not commute. This example has nonzero trace-free stress.
    field = s.zeros(5)
    field[0, 1], field[1, 0] = 1, -1
    filter_sum = s.diag(1, 3, 0, 0, 0)
    weight = 17 * s.eye(5) + filter_sum**2
    square_norm = s.trace(field.H * field)
    energy = s.trace(weight * field.H * field)
    check(energy, 17 * square_norm + s.trace((field * filter_sum).H * (field * filter_sum)))
    check(energy, 44)
    check(s.trace((field * filter_sum - filter_sum * field).H
                  * (field * filter_sum - filter_sum * field)), 8)
    check(s.trace(s.diag(energy, energy, -energy, -energy)), 0)


def flux_checks():
    pairs = list(combinations(range(4), 2))

    def form(coefficients):
        matrix = s.zeros(4)
        for (i, j), coefficient in zip(pairs, coefficients):
            matrix[i, j], matrix[j, i] = coefficient, -coefficient
        return matrix

    def inner(first, second, metric):
        inverse = metric.inv()
        return s.trace(first.T * inverse * second * inverse) / 2

    def charge(curvatures):
        return sum((field[0, 1] * field[2, 3] - field[0, 2] * field[1, 3]
                    + field[0, 3] * field[1, 2]) for field in curvatures)

    u = form([1, 0, 0, 0, 0, 0])
    v = form([0, 1, -1, 1, -1, 3])
    split = (u, v, -u - v, u, -u)
    steps = [s.eye(4)[:, i] for i in range(4)] + [-s.ones(4, 1)]
    counts = [sum((steps[i].dot(field * steps[j]) % 169) == 0
                  for i, j in combinations(range(5), 2)) for field in split]
    if counts != [7, 3, 0, 7, 7]:
        raise AssertionError(counts)
    weights = [17 + count**2 for count in counts]
    native_metric = s.eye(4) - s.ones(4) / 5
    check(native_metric.det(), s.Rational(1, 5))
    norms = [inner(field, field, native_metric) for field in split]
    check(s.Matrix(norms), s.Matrix([3, 15, 18, 3, 3]))
    weighted_norm = sum(weight * norm for weight, norm in zip(weights, norms))
    check(weighted_norm, 1290)
    check(charge(split), 3)

    def stress(field):
        return 2 * field * native_metric.inv() * field.T - native_metric * inner(field, field, native_metric)

    check(sum((weight * stress(field) for weight, field in zip(weights, split)), s.zeros(4)),
          s.zeros(4))
    check(sum((stress(field) for field in split), s.zeros(4)), -6 * stress(u))
    check(stress(u)[0, 0], s.Rational(8, 5))
    # A nonzero F with k=0 gives a strict classical bound even without topological input.
    check(charge([u]), 0)
    check(inner(u, u, s.eye(4)), 1)

    first = form([0, 1, 0, 0, -1, 0])
    second = form([0, 0, 1, 1, 1, 0])
    alternative = (first, second, -first - second)
    block = s.Matrix([[2, 1], [1, 2]])
    metric = s.diag(block, block)
    volume = s.sqrt(metric.det())
    check(volume, 3)
    check(charge(alternative), 3)
    for field in alternative:
        # The pointwise equality between norm and signed wedge forces self-duality.
        check(volume * inner(field, field, metric), 2 * charge([field]))
    return {"split_ch2": 3, "split_norm": int(sum(norms)), "split_weighted_norm": int(weighted_norm),
            "split_weights": weights, "self_dual_ch2": 3, "self_dual_volume_at_L_1": int(volume)}


if __name__ == "__main__":
    geometry()
    action_and_frame()
    result = flux_checks()
    result["internal_trace_coefficients"] = ["4/3", "8/3"]
    result["conformal_gradient_coefficient"] = "4/3"
    result["external_trace_coefficients"] = ["1/3", "-1/3"]
    print(json.dumps(result, sort_keys=True))
