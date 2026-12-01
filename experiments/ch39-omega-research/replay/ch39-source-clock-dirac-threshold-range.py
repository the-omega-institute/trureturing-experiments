"""精确复算双钟相对 Dirac 行列式的格点、对数系数与逃逸方向。"""

import json
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path


INPUTS = {
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-native-three-flavor-flux-orbits-kinetic-gap.py":
        "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f",
    "ch39-native-dirac-tower-gauge-threshold-projection.py":
        "b1bbd28d1867c0e47dc2476b9a48eddc9d994cb6ed0d9c496051464f306f3d6f",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.py":
        "38f6deaebdba50b1f97ca6560451c2c1471fae59a3fb7e5deb582203bf956467",
}


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def geometry(native, flux):
    apply, inverse, skew = (native[name] for name in ("apply", "inverse", "skew"))
    metric = tuple(tuple(F(int(i == j)) - F(1, 5) for j in range(4)) for i in range(4))
    cotangent = inverse(metric)
    u = flux["SHORT"]
    v = apply(native["rational_star"](metric), u)
    forms = flux["signed_triplet"](u, v)
    assert v == (0, 1, -1, 1, -1, 3)
    assert tuple(map(native["index"], forms)) == (0, 0, 3)
    assert native["determinant"](skew(forms[2])) == 9
    form_metric = native["exterior_square"](cotangent)
    assert (dot(u, apply(form_metric, u)), dot(v, apply(form_metric, v))) == (3, 15)

    zero = (0, 0, 0, 0)
    cycle = (0, 0, 1, -1)
    character = cycle  # 在标记余切基上同系数的 e^3-e^4。
    eta_x = ((0, 0, 1, 0), (1, 0, -3, 0))
    eta_y = ((0, 0, 0, 1), (0, 0, 1, 0))
    assert apply(skew(u), cycle) == zero
    assert (dot(eta_x[0], cycle), dot(eta_y[0], cycle)) == (1, -1)
    metrics = []
    for form, basis, x, y, bare, twist in zip(
        forms[:2], flux["NULL_BASES"], eta_x, eta_y,
        ((0, 0), (0, F(1, 2))), ((1, -1), (0, 0)), strict=True,
    ):
        assert all(apply(skew(form), n) == zero for n in basis)
        assert gcd(*flux["area"](*basis, native["PAIRS"])) == 1
        assert tuple(native["null_cycle_phase"](form, zero, n)[1] for n in basis) == bare
        assert tuple(dot(character, n) for n in basis) == twist
        assert tuple(dot(x, n) for n in basis) == (1, 0)
        assert tuple(dot(y, n) for n in basis) == (0, 1)
        metrics.append(tuple(tuple(dot(a, apply(metric, b)) for b in basis) for a in basis))

    dual = inverse(metrics[0])
    assert dual == ((F(4, 3), F(1, 3)), (F(1, 3), F(4, 3)))
    assert native["determinant"](dual) == F(5, 3)
    assert apply(dual, (1, 1)) == (F(5, 3), F(5, 3))
    assert apply(dual, (1, -1)) == (1, -1)
    return {"null_gram": metrics, "u_dual_gram": dual, "flux_indices": (0, 0, 3)}


def clock_arithmetic():
    numerators = tuple(867 - chord // 2 for chord in (244, 724, 804))
    radicands = tuple(867**2 - a**2 for a in numerators)
    assert radicands == (196664, 496664, 535464)
    nonsquares = radicands + tuple(a * b for a, b in combinations(radicands, 2))
    assert all(0 < isqrt(n)**2 < n for n in nonsquares)
    assert all(F(2 * a, 867).denominator > 1 for a in numerators)
    return {"cosine_numerators": numerators, "radicands": radicands,
            "nonsquare_floors": tuple(map(isqrt, nonsquares))}


def projections(native, gauge):
    fields = {name: values for name, values in gauge["FIELDS"].items() if values[2]}
    traces = gauge["check_gauge"](native["determinant"])["dynkin_traces"]
    assert tuple(fields) == ("Q", "u^c", "d^c", "L", "e^c")
    assert tuple(map(sum, zip(*(traces[name] for name in fields), strict=True))) == (2, 2, 2)
    project, apply = gauge["project"], native["apply"]
    weights = {name: project(traces[name]) for name in fields}
    assert tuple(weights.values()) == (
        (F(-7, 5), F(1, 2)), (F(4, 5), F(-1, 2)), (F(1, 5), F(-1, 2)),
        (F(-1, 5), F(1, 2)), (F(3, 5), 0),
    )
    orders, points, matrices = {}, defaultdict(list), {}
    for name, (_, _, charge, sign) in fields.items():
        r = sign * charge
        matrix = ((1 + r, -r), (-r, 1 + r))
        signed_order = native["determinant"](matrix)
        order = abs(signed_order)
        matrices[name] = matrix
        orders[name] = signed_order
        assert apply(matrix, (1, 1)) == (1, 1)
        assert apply(matrix, (1, -1)) == (signed_order, -signed_order)
        assert gcd(*sum(matrix, ())) == 1  # Smith 因子为 1 和 |det M|。
        kernel = [F(j, order) for j in range(order)]
        for s in kernel:
            assert all(value % 1 == 0 for value in apply(matrix, (s, -s)))
            points[s].append(name)

    assert tuple(orders.values()) == (3, 9, -3, -5, -11)
    assert matrices["Q"] == matrices["d^c"][::-1]  # 格自同构交换两坐标。
    assert tuple(points.pop(F(0))) == tuple(fields)
    groups = defaultdict(list)
    for s, active in sorted(points.items()):
        groups[tuple(active)].append(s)
    third, ninth, fifth, eleventh = (("Q", "u^c", "d^c"), ("u^c",), ("L",), ("e^c",))
    assert {g: len(ss) for g, ss in groups.items()} == {third: 2, ninth: 6, fifth: 4, eleventh: 10}
    beta = (F(41, 10), F(-19, 6), -7)
    b12, b23 = project(beta)
    scalar = (b23, -b12)
    assert scalar == (F(23, 6), F(-109, 15))
    assert dot(scalar, project(beta)) == 0
    expected = {
        third: ((F(-2, 5), F(-1, 2)), F(21, 10)),
        ninth: ((F(4, 5), F(-1, 2)), F(67, 10)),
        fifth: ((F(-1, 5), F(1, 2)), F(-22, 5)),
        eleventh: ((F(3, 5), 0), F(23, 10)),
    }
    results = {}
    for group, locations in groups.items():
        residue = tuple(map(sum, zip(*(weights[name] for name in group), strict=True)))
        assert (residue, dot(scalar, residue)) == expected[group]
        results["+".join(group)] = {"s_in_antidiagonal": locations, "log_residue": residue,
                                   "scalar_log_residue": dot(scalar, residue),
                                   "escape_direction": tuple(-v for v in residue)}
    assert len(points) == 22
    assert sum(len(locations) for group, locations in groups.items() if expected[group][0][1]) == 12

    # 三分点的横向对数比读数，以及原点反对角有限极限的素数指数。
    assert dot((5, -4), expected[third][0]) == 0
    assert dot((5, -4), weights["u^c"]) == 6
    exponents = {3: (F(4, 5), -2), 5: (F(-2, 5), 1), 11: (F(6, 5), 0)}
    for prime, expected_exponents in exponents.items():
        powers = {3: {3: 1, 9: 2}, 5: {5: 1}, 11: {11: 1}}[prime]
        weighted = (tuple(2 * powers.get(abs(orders[name]), 0) * c for c in weights[name])
                    for name in fields)
        assert tuple(map(sum, zip(*weighted, strict=True))) == expected_exponents

    # 在 U、L、E 的指定奇点，将横向导数化为 0<s<1/2 上 g'(s) 的正和。
    transverse = ((ninth, F(2, 9), (5, 8)), (fifth, F(1, 5), (5, 2)),
                  (eleventh, F(1, 11), (0, 1)))
    derivative_witnesses = {}
    for group, s, functional in transverse:
        assert s in groups[group] and dot(functional, expected[group][0]) == 0
        terms = defaultdict(F)
        for name, signed_order in orders.items():
            k = abs(signed_order)
            coefficient = k * dot(functional, weights[name])
            phase = (k * s) % 1
            if phase == 0:
                assert coefficient == 0
                continue
            if phase > F(1, 2):
                phase, coefficient = 1 - phase, -coefficient
            terms[phase] += coefficient
        terms = {phase: coefficient for phase, coefficient in terms.items() if coefficient}
        assert terms and all(0 < phase < F(1, 2) and coefficient > 0
                             for phase, coefficient in terms.items())
        derivative_witnesses["+".join(group)] = {str(phase): coefficient
                                                  for phase, coefficient in sorted(terms.items())}

    return {"matrices": matrices, "signed_orders": orders, "projected_dynkin_traces": weights,
            "scalar_functional": scalar, "singularities": results,
            "origin_antidiagonal_log_prime_coefficients": exponents,
            "transverse_derivative_positive_terms": derivative_witnesses}


def main():
    if not __debug__:
        raise SystemExit("请用启用 assert 的 Python 运行。")
    root = Path(__file__).resolve().parent
    paths = [root / name for name in INPUTS]
    for path, expected in zip(paths, INPUTS.values(), strict=True):
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"固定输入摘要不符：{path.name}")
    native, flux, gauge = (run_path(str(path)) for path in paths[:3])
    result = {"geometry": geometry(native, flux), "clock": clock_arithmetic(),
              "threshold": projections(native, gauge), "input_sha256": INPUTS}
    print(json.dumps(result, default=str, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
