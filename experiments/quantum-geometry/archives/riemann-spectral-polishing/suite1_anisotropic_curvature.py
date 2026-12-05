"""Exact curvature algebra, Cartan curvature witnesses, and Arb geometry."""

from functools import lru_cache
from itertools import combinations, product
from random import Random

import sympy as sp
from flint import arb, fmpq, fmpq_mat

from compare import maximum, rounds_to, run


def indices(n, rank):
    return product(range(n), repeat=rank)


def delta(i, j):
    return int(i == j)


def constant_curvature(n):
    return {(i, j, k, l): delta(i, k) * delta(j, l) - delta(i, l) * delta(j, k)
            for i, j, k, l in indices(n, 4)}


def decomposition(n, curvature, simplify):
    ricci = {(i, k): simplify(sum(curvature[i, j, k, j] for j in range(n)))
             for i, k in indices(n, 2)}
    scalar = simplify(sum(ricci[i, i] for i in range(n)))
    k_star = scalar / (n * (n - 1))
    tracefree = {(i, j): simplify(ricci[i, j] - scalar * delta(i, j) / n)
                 for i, j in indices(n, 2)}
    scalar_part = {ij: simplify(k_star * value)
                   for ij, value in constant_curvature(n).items()}
    ricci_part = {}
    for i, j, k, l in indices(n, 4):
        kn = (tracefree[i, k] * delta(j, l) + delta(i, k) * tracefree[j, l]
              - tracefree[i, l] * delta(j, k) - delta(i, l) * tracefree[j, k])
        ricci_part[i, j, k, l] = simplify(kn / (n - 2)) if n > 2 else 0
    weyl = {ij: simplify(value - scalar_part[ij] - ricci_part[ij])
            for ij, value in curvature.items()}
    return ricci, scalar, k_star, tracefree, scalar_part, ricci_part, weyl


def check_symmetries(n, r, simplify):
    for i, j, k, l in indices(n, 4):
        v = r[i, j, k, l]
        assert simplify(v + r[j, i, k, l]) == 0
        assert simplify(v + r[i, j, l, k]) == 0
        assert simplify(v - r[k, l, i, j]) == 0
        assert simplify(v + r[i, k, l, j] + r[i, l, j, k]) == 0


def curvature_basis(n):
    pairs = list(combinations(range(n), 2))
    positions = [(a, b) for a in pairs for b in pairs if a <= b]
    constraints = [((i, j), (k, l), (i, k), (j, l), (i, l), (j, k))
                   for i, j, k, l in combinations(range(n), 4)]
    dependent = {(e, f) for a, b, c, d, e, f in constraints}
    for pos in positions:
        if pos in dependent:
            continue
        coefficients = dict.fromkeys(positions, 0)
        coefficients[pos] = 1
        for a, b, c, d, e, f in constraints:
            coefficients[e, f] = coefficients[c, d] - coefficients[a, b]
        tensor = {}
        for i, j, k, l in indices(n, 4):
            a, b = tuple(sorted((i, j))), tuple(sorted((k, l)))
            sign = (int(i < j) - int(i > j)) * (int(k < l) - int(k > l))
            tensor[i, j, k, l] = fmpq(sign * coefficients.get(tuple(sorted((a, b))), 0))
        yield tensor


def zero_matrix(mat):
    return not any(mat.entries())


def bilinear_checks(n, out):
    vectors = list(curvature_basis(n))
    assert len(vectors) == n * n * (n * n - 1) // 12
    for r in vectors:
        check_symmetries(n, r, lambda v: v)
    parts = [decomposition(n, r, lambda v: v) for r in vectors]
    r = fmpq_mat([list(t.values()) for t in vectors])
    unit = fmpq_mat([list(constant_curvature(n).values())])
    scalars = fmpq_mat([[p[1]] for p in parts])
    tf, sr, tr, w = (fmpq_mat([list(p[k].values()) for p in parts])
                     for k in (3, 4, 5, 6))
    sym = fmpq_mat([[(t[i, k, j, l] + t[i, l, j, k]) / 2
                     for i, j, k, l in indices(n, 4)] for t in vectors])
    for left, right in combinations((sr, tr, w), 2):
        assert zero_matrix(left * right.transpose())
    for p in parts:
        assert all(sum(p[6][i, j, k, j] for j in range(n)) == 0
                   for i, k in indices(n, 2))
    assert sr == (scalars * unit) * fmpq(1, n * (n - 1))
    assert unit * unit.transpose() == fmpq_mat([[2 * n * (n - 1)]])
    assert r * unit.transpose() == scalars * 2
    assert r * r.transpose() == (w * w.transpose() + tr * tr.transpose()
                                 + (scalars * scalars.transpose()) * fmpq(2, n * (n - 1)))
    assert sym * sym.transpose() == (r * r.transpose()) * fmpq(3, 4)
    if n > 2:
        assert tr * tr.transpose() == (tf * tf.transpose()) * fmpq(4, n - 2)
    else:
        assert zero_matrix(tf) and zero_matrix(tr)
    if n <= 3:
        assert zero_matrix(w)
    else:
        assert not zero_matrix(w)
    random = Random(20261123 + n)
    for trial in range(12):
        a = fmpq_mat([[fmpq(random.randint(-11, 11), random.randint(1, 13))
                       for _ in vectors]])
        k = fmpq(random.randint(-11, 11), random.randint(1, 13))
        tensor = a * r
        sym_tensor = a * sym
        norm_sq = (tensor * tensor.transpose())[0, 0]
        assert norm_sq > 0
        assert (sym_tensor * sym_tensor.transpose())[0, 0] / norm_sq == fmpq(3, 4)
        shifted = tensor - unit * k
        actual = (shifted * shifted.transpose())[0, 0]
        scalar = (a * scalars)[0, 0]
        if n == 2:
            expected = 4 * (scalar / 2 - k) ** 2
        else:
            a_tf, a_w = a * tf, a * w
            expected = ((a_w * a_w.transpose())[0, 0]
                        + fmpq(4, n - 2) * (a_tf * a_tf.transpose())[0, 0]
                        + fmpq(2, n * (n - 1)) * (scalar - n * (n - 1) * k) ** 2)
        assert actual == expected
        out.zero(f"basis/n{n}/sample{trial}/shifted_norm_squared", arb(actual) - arb(expected))
    out.fact(f"basis/n{n}", {"dimension": len(vectors), "exact_rational_samples": 12,
                           "symmetrized_ratio": "3/4", "jet_ratio": "1/12"})


@lru_cache(maxsize=None)
def simplify(value):
    return sp.simplify(value)


def cartan(n, exterior, frame_derivative):
    """From de^i to omega^i_j and Omega^i_j(e_k,e_l)=R_ijkl."""
    def bracket(i, j, k):
        return -exterior.get((i, j, k), -exterior.get((i, k, j), 0))

    connection = {(i, j, k): simplify(sp.Rational(1, 2) *
                  (bracket(i, k, j) - bracket(k, j, i) + bracket(j, i, k)))
                  for i, j, k in indices(n, 3)}
    for i, j, k in indices(n, 3):
        assert simplify(connection[i, j, k] + connection[j, i, k]) == 0
        torsion = -bracket(i, j, k) + connection[i, k, j] - connection[i, j, k]
        assert simplify(torsion) == 0
    curvature = {}
    for i, j, k, l in indices(n, 4):
        if k >= l:
            continue
        d_omega = (frame_derivative(k, connection[i, j, l])
                   - frame_derivative(l, connection[i, j, k])
                   - sum(connection[i, j, a] * bracket(a, k, l) for a in range(n)))
        omega_wedge = sum(connection[i, a, k] * connection[a, j, l]
                          - connection[i, a, l] * connection[a, j, k] for a in range(n))
        curvature[i, j, k, l] = simplify(d_omega + omega_wedge)
        curvature[i, j, l, k] = -curvature[i, j, k, l]
    for i, j, k in indices(n, 3):
        curvature[i, j, k, k] = sp.S.Zero
    return connection, dict(sorted(curvature.items()))


def diagonal_check(n, tensor, expected):
    pairs = list(combinations(range(n), 2))
    off_diagonal = [(i, j, k, l) for (i, j), (k, l) in product(pairs, repeat=2)
                    if (i, j) != (k, l)]
    assert all(tensor[p] == 0 for p in off_diagonal)
    for (i, j), value in zip(pairs, expected, strict=True):
        assert simplify(tensor[i, j, i, j] - value) == 0


def arb_eval(expr, values):
    expr = sp.sympify(expr)
    if expr in values:
        return values[expr]
    if expr.is_Rational:
        return arb(fmpq(int(expr.p), int(expr.q)))
    if expr.is_Add:
        return sum((arb_eval(arg, values) for arg in expr.args), arb(0))
    if expr.is_Mul:
        result = arb(1)
        for arg in expr.args:
            result *= arb_eval(arg, values)
        return result
    if expr.is_Pow:
        base, exponent = expr.args
        if exponent.is_Integer:
            return arb_eval(base, values) ** int(exponent)
        return arb_eval(base, values) ** arb_eval(exponent, values)
    if expr.func == sp.Abs:
        return abs(arb_eval(expr.args[0], values))
    raise ValueError(expr)


def form_record(coefficients):
    return {",".join(str(i + 1) for i in key): str(value)
            for key, value in coefficients.items()
            if key[0] < key[1] and value != 0
            and (len(key) == 3 or key[2] < key[3])}


def witness(out, name, n, connection, curvature, sectionals, expected_ric,
            expected_scal, expected_tf, expected_tf_sq, expected_sq, cases, positive=None):
    check_symmetries(n, curvature, simplify)
    diagonal_check(n, curvature, sectionals)
    ric, scal, k, tf, r_scal, _, weyl = decomposition(n, curvature, simplify)
    assert simplify(scal - expected_scal) == 0
    for i, j in indices(n, 2):
        assert simplify(ric[i, j] - expected_ric[i] * delta(i, j)) == 0
        assert simplify(tf[i, j] - expected_tf[i] * delta(i, j)) == 0
    if n == 3:
        assert all(value == 0 for value in weyl.values())
    else:
        assert weyl == curvature
    norm_sq = simplify(sum((curvature[key] - r_scal[key]) ** 2 for key in curvature))
    tf_sq = simplify(sum(value ** 2 for value in tf.values()))
    assert simplify(norm_sq - expected_sq) == 0
    assert simplify(tf_sq - expected_tf_sq) == 0
    out.fact(name, {
        "connection_forms": form_record(connection),
        "curvature_forms": form_record(curvature),
        "sectionals_lexicographic": [str(simplify(value)) for value in sectionals],
        "Ric": [str(simplify(value)) for value in expected_ric],
        "Scal": str(scal), "K_star": str(simplify(k)),
        "Ric_tracefree": [str(simplify(value)) for value in expected_tf],
        "Ric_tracefree_norm_sq": str(tf_sq),
        "W_norm_sq": str(simplify(sum(value ** 2 for value in weyl.values()))),
        "curvature_defect_norm_sq": str(norm_sq),
    })
    for case, values in cases:
        key = f"{name}/{case}"
        if positive is not None:
            metric_factor = arb_eval(positive, values)
            assert metric_factor > 0
            out.ball(f"{key}/metric_factor", metric_factor)
        r_numerical = {ij: arb_eval(value, values) for ij, value in curvature.items()}
        evaluated = decomposition(n, r_numerical, lambda x: x)
        for ij, expected in ric.items():
            out.zero(f"{key}/Ric_check/{ij}", evaluated[0][ij] - arb_eval(expected, values))
        for ij, expected in tf.items():
            out.zero(f"{key}/Ric_tracefree_check/{ij}",
                     evaluated[3][ij] - arb_eval(expected, values))
        for ij, expected in weyl.items():
            assert (evaluated[6][ij] - arb_eval(expected, values)).contains(0)
        direct_sq = sum((value - evaluated[4][ij]) ** 2 for ij, value in r_numerical.items())
        out.zero(f"{key}/defect_norm_sq_check", direct_sq - arb_eval(expected_sq, values))
        out.ball(f"{key}/Scal", evaluated[1])
        out.ball(f"{key}/K_star", evaluated[2])
        out.ball(f"{key}/Ric_tracefree_norm_sq", arb_eval(tf_sq, values))
        out.ball(f"{key}/defect_norm_sq", arb_eval(norm_sq, values))
        out.ball(f"{key}/defect_norm", arb_eval(norm_sq, values).sqrt())
        for (i, j), value in zip(combinations(range(n), 2), sectionals, strict=True):
            out.zero(f"{key}/K{i+1}{j+1}_check", r_numerical[i, j, i, j] - arb_eval(value, values))
            out.ball(f"{key}/K{i+1}{j+1}", r_numerical[i, j, i, j])


def berger(out):
    lam = sp.Symbol("lambda", positive=True)
    exterior = {(0, 1, 2): -2 * lam, (1, 2, 0): -2 / lam, (2, 0, 1): -2 / lam}
    omega, curvature = cartan(3, exterior, lambda i, x: 0)
    expected_forms = {(0, 1, 2): -lam, (0, 2, 1): lam, (1, 2, 0): lam - 2 / lam}
    for i, j in combinations(range(3), 2):
        for k in range(3):
            assert simplify(omega[i, j, k] - expected_forms.get((i, j, k), 0)) == 0
    a = lam ** 2
    cases = [(tag, {lam: value}) for tag, value in
             (("1/2", arb(fmpq(1, 2))), ("1", arb(1)), ("sqrt2", arb(2).sqrt()),
              ("2", arb(2)), ("3", arb(3)))]
    witness(out, "Berger", 3, omega, curvature, [a, a, 4 - 3 * a],
            [2 * a, 4 - 2 * a, 4 - 2 * a], 8 - 2 * a,
            [8 * (a - 1) / 3, -4 * (a - 1) / 3, -4 * (a - 1) / 3],
            32 * (a - 1) ** 2 / 3, 128 * (a - 1) ** 2 / 3, cases)


def schwarzschild(out):
    r, mass, theta = sp.symbols("r m theta", positive=True)
    f = 1 - 2 * mass / r
    radial = sp.sqrt(f)
    horizon_gap = sp.Symbol("horizon_gap", positive=True)
    above_horizon = simplify(f.subs(r, 2 * mass + horizon_gap))
    assert above_horizon.is_positive and (1 / above_horizon).is_positive
    tidal = mass / r ** 3
    cases = [(f"r/m={j}", {r: arb(j), mass: arb(1)}) for j in (3, 6, 10)]
    # Frame orders are (r, theta, phi) and (tau, r, theta, phi).
    for n in (3, 4):
        i, j, k = range(n - 3, n)
        exterior = {(j, i, j): radial / r,
                    (k, i, k): radial / r, (k, j, k): sp.cot(theta) / r}
        if n == 4:
            exterior[0, i, 0] = mass / (r ** 2 * radial)

        def derivative(axis, value):
            if axis == i:
                return radial * sp.diff(value, r)
            if axis == j:
                return sp.diff(value, theta) / r
            return 0

        omega, curvature = cartan(n, exterior, derivative)
        if n == 3:
            ri = [-2 * tidal, tidal, tidal]
            witness(out, "Schwarzschild_slice", n, omega, curvature,
                    [-tidal, -tidal, 2 * tidal], ri, 0, ri,
                    6 * tidal ** 2, 24 * tidal ** 2, cases, f)
        else:
            witness(out, "Euclidean_Schwarzschild", n, omega, curvature,
                    [2 * tidal, -tidal, -tidal, -tidal, -tidal, 2 * tidal],
                    [0] * 4, 0, [0] * 4, 0, 48 * tidal ** 2, cases, f)
    out.fact("positive_definiteness", "r>2*m>0 and 0<theta<pi imply f>0, 1/f>0, r^2>0 and r^2*sin(theta)^2>0 in polar coordinates")


def extrinsic(out):
    angle = sp.Symbol("t", real=True)
    h, d, k = sp.symbols("H d k", real=True)
    normal_curvature = h + d * sp.cos(2 * angle) / 2
    average = simplify(sp.integrate((normal_curvature - k) ** 2, (angle, 0, 2 * sp.pi)) / (2 * sp.pi))
    assert simplify(average - ((h - k) ** 2 + d ** 2 / 8)) == 0
    x = sp.Symbol("x", real=True)
    positive = sp.Symbol("a", nonnegative=True)
    # For x=|k-H| and a=d/2, the endpoints are |x+a| and |x-a|.
    assert sp.simplify((x + positive) ** 2 - (x - positive) ** 2) == 4 * x * positive
    out.fact("extrinsic_identities", {
        "gap": "d=kappa_1-kappa_2>=0",
        "D_infinity": "d/2+abs(k-H)", "D_2_sq": "(H-k)^2+d^2/8",
        "unique_minimizer": "H=(kappa_1+kappa_2)/2",
    })
    for label, center, expected in (("0", arb(0), 1), ("1/2", arb(fmpq(1, 2)), fmpq(1, 2)),
                                    ("1", arb(1), 1)):
        d_inf = maximum((abs(1 - center), abs(center)))
        d2 = ((arb(fmpq(1, 2)) - center) ** 2 + arb(fmpq(1, 8))).sqrt()
        out.zero(f"cylinder/{label}/D_infinity_check", d_inf - arb(expected))
        out.ball(f"cylinder/{label}/D_infinity", d_inf)
        out.ball(f"cylinder/{label}/D_2", d2)
    out.ball("cylinder/H", arb(fmpq(1, 2)))
    out.ball("cylinder/R_star", arb(2))
    out.zero("cylinder/minimal_D_2_check", arb(fmpq(1, 8)).sqrt() - 1 / (2 * arb(2).sqrt()))

    pi = arb.pi()
    n, m = 6, 36
    half_arc = pi / n
    height = arb(fmpq(1, m))
    radial_gap = 1 - half_arc.cos()
    # A triangle has base 2 sin(pi/n), and altitude sqrt(h^2 + gap^2).
    altitude = (height ** 2 + radial_gap ** 2).sqrt()
    tilt = (radial_gap / height).atan()
    limit_slope = pi ** 2 / 2
    dot = 1 / arb(5).sqrt()
    jump = dot.acos()
    kappa = (1 + dot) / 2
    metrics = {
        "lantern/radial_gap": radial_gap,
        "lantern/area_ratio": n * m * half_arc.sin() * altitude / pi,
        "lantern/tilt_rad": tilt, "lantern/tilt_deg": tilt * 180 / pi,
        "lantern/limit_area_ratio": (1 + limit_slope ** 2).sqrt(),
        "lantern/limit_tilt_rad": limit_slope.atan(),
        "lantern/limit_tilt_deg": limit_slope.atan() * 180 / pi,
        "dodecahedron/jump_rad": jump, "dodecahedron/jump_deg": jump * 180 / pi,
        "dodecahedron/kappa": kappa, "dodecahedron/dist_sq": 4 * (1 - kappa),
        "dodecahedron/corner_drift": (15 - 6 * arb(5).sqrt()).sqrt() - 1,
        "dodecahedron/vertex_deficit_deg": arb(360 - 3 * 108),
        "dodecahedron/total_deficit_rad": 4 * pi,
    }
    for key, decimal in {
        "lantern/radial_gap": "0.1340", "lantern/area_ratio": "4.7037",
        "lantern/tilt_deg": "78.29", "lantern/limit_area_ratio": "5.0351",
        "lantern/limit_tilt_deg": "78.54", "dodecahedron/jump_deg": "63.4349",
        "dodecahedron/kappa": "0.7236", "dodecahedron/dist_sq": "1.1056",
        "dodecahedron/corner_drift": "0.2584",
    }.items():
        assert rounds_to(metrics[key], decimal)
    for key, value in metrics.items():
        assert value.rel_accuracy_bits() >= 204, (key, value)
        out.ball(key, value)


def calculate(out):
    for n in range(2, 6):
        bilinear_checks(n, out)
    berger(out)
    schwarzschild(out)
    extrinsic(out)


if __name__ == "__main__":
    run("suite1", calculate)
