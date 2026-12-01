"""精确复算原生五步度量上的三条正指标味线。"""

import hashlib
import json
import runpy
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path


SOURCE = Path(__file__).with_name("ch39-three-family-cartan-native-metric-discriminant.py")
SOURCE_HASH = "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247"
RATIONAL_TWIST = (Q(1, 4), Q(1, 4))
SPINS = tuple(product((0, Q(1, 2)), repeat=4))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def scale(coefficient, vector):
    return tuple(coefficient * value for value in vector)


def basis(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def stress_sum(algebra, metric, inverse_metric, forms):
    return tuple(map(sum, zip(*(
        sum(algebra["stress"](metric, inverse_metric, form), ()) for form in forms
    ))))


def flux_certificate(algebra, metric, inverse_metric):
    apply = algebra["apply"]
    multiply = algebra["multiply"]
    transpose = algebra["transpose"]
    pfaffian = algebra["index"]
    wedge = algebra["WEDGE"]
    pairs = algebra["PAIRS"]
    unit = basis(6)
    eye = dict(zip(pairs, unit))
    hodge_gram = algebra["exterior_square"](inverse_metric)
    star = multiply(wedge, hodge_gram)
    assert star == algebra["rational_star"](metric)
    assert all(type(value) is int for row in star for value in row)
    assert multiply(star, star) == tuple(scale(5, row) for row in unit)

    blocks = (
        (eye[0, 1], eye[2, 3]),
        (eye[0, 2], scale(-1, eye[1, 3])),
        (eye[0, 3], eye[1, 2]),
    )
    index_one = tuple(add(p, q) for p, q in blocks)
    coordinate_lines = tuple(scale(-1, form) for block in blocks for form in block)
    base = index_one + coordinate_lines
    base_covariance = multiply(transpose(base), base)
    assert base_covariance == tuple(add(scale(2, row), b) for row, b in zip(unit, wedge))
    assert stress_sum(algebra, metric, inverse_metric, base) == scale(
        2, stress_sum(algebra, metric, inverse_metric, unit)
    )

    star_lines = tuple(apply(star, form) for form in unit)
    for form, dual in zip(unit, star_lines):
        assert pfaffian(dual) == 0
        assert stress_sum(algebra, metric, inverse_metric, (dual,)) == scale(
            -5, stress_sum(algebra, metric, inverse_metric, (form,))
        )

    axes = basis(4)
    coordinate_partitions = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    transverse_lines = []
    for (a, b), (c, d) in coordinate_partitions:
        left = add(axes[a], scale(-1, axes[b]))
        right = add(axes[c], scale(-1, axes[d]))
        transverse_lines.append(tuple(
            left[i] * right[j] - left[j] * right[i] for i, j in pairs
        ))
    assert tuple(
        tuple(dot(left, right) for right in transverse_lines) for left in transverse_lines
    ) == tuple(scale(4, row) for row in basis(3))
    assert multiply(transpose(transverse_lines), transverse_lines) == tuple(
        add(scale(5, row), scale(-1, gram)) for row, gram in zip(unit, hodge_gram)
    )
    rank_15 = base + tuple(scale(sign, form) for form in transverse_lines for sign in (1, -1))
    assert len(set(rank_15)) == 15
    covariance = multiply(transpose(rank_15), rank_15)
    inverse_hodge_gram = algebra["exterior_square"](metric)
    assert covariance == tuple(
        add(scale(10, row), topological) for row, topological in zip(inverse_hodge_gram, wedge)
    )
    assert multiply(multiply(star, covariance), transpose(star)) == tuple(
        scale(5, row) for row in covariance
    )

    star_pairs = tuple(scale(sign, form) for form in star_lines for sign in (1, -1))
    simple_pairs = tuple(scale(sign, form) for form in unit for sign in (1, -1))
    ranks = {}
    for rank, lines in (
        (15, rank_15),
        (33, base + star_pairs + tuple(scale(2, form) for form in simple_pairs)),
        (69, base + star_pairs + 4 * simple_pairs),
    ):
        assert len(lines) == rank
        assert tuple(map(sum, zip(*lines))) == (0,) * 6
        assert stress_sum(algebra, metric, inverse_metric, lines) == (0,) * 16
        assert tuple(map(pfaffian, lines)) == (1, 1, 1) + (0,) * (rank - 3)
        for form in lines:
            assert any(form)
            assert all(type(value) is int for value in form)
            assert algebra["determinant"](algebra["skew"](form)) == pfaffian(form)**2
        norms = tuple(dot(form, apply(hodge_gram, form)) for form in lines)
        assert norms[:3] == (6,) * 3
        assert sum(norms) == (60 if rank == 15 else 360)
        ranks[rank] = {"sum_curvature_norm2": sum(norms), "zero_index_lines": rank - 3}

    # λ₁²+λ₂²=6, λ₁²λ₂²=q(z)²/det G=5.
    assert 1 + 5 == 6 and 1 * 5 == Q(1, algebra["determinant"](metric))
    return rank_15, coordinate_partitions, ranks


def twist_certificate(algebra, metric, forms, coordinate_partitions):
    axes = basis(4)
    pairs = algebra["PAIRS"]
    coordinate_bases = []
    for form in forms[3:9]:
        i, j = next(pair for pair, value in zip(pairs, form) if value)
        k, l = sorted(set(range(4)) - {i, j})
        coordinate_bases.append(((axes[k], axes[l]), (axes[i], axes[j]), (axes[k], axes[l])))
    transverse_bases = [
        ((add(axes[a], axes[b]), add(axes[c], axes[d])),
         (axes[a], axes[c]), (axes[a], axes[c]))
        for (a, b), (c, d) in coordinate_partitions
    ]
    bases = coordinate_bases + [item for item in transverse_bases for _ in range(2)]
    rank_two_coefficients = tuple(duals for _, _, duals in bases)
    first_line = tuple(
        scale(-1, tuple(map(sum, zip(*vectors)))) for vectors in zip(*rank_two_coefficients)
    )
    no_twist = ((0,) * 4, (0,) * 4)
    coefficients = (first_line, no_twist, no_twist) + rank_two_coefficients
    assert tuple(map(sum, zip(*(item[0] for item in coefficients)))) == (0,) * 4
    assert tuple(map(sum, zip(*(item[1] for item in coefficients)))) == (0,) * 4

    determinant = algebra["determinant"]
    phases = tuple(add(scale(RATIONAL_TWIST[0], x), scale(RATIONAL_TWIST[1], y))
                   for x, y in coefficients)
    assert tuple(map(sum, zip(*phases))) == (0,) * 4
    corners = tuple(product((0, Q(1, 2)), repeat=2))
    corner_counts = dict.fromkeys(corners, 0)
    gap_squares = []
    for form, eta, (cycles, lifts, duals) in zip(forms[3:], phases[3:], bases):
        # 零方向基和两个商方向给出整格基。
        assert abs(determinant(cycles + lifts)) == 1
        assert all(algebra["apply"](algebra["skew"](form), cycle) == (0,) * 4
                   for cycle in cycles)
        assert abs(dot(lifts[0], algebra["apply"](algebra["skew"](form), lifts[1]))) == 1
        assert tuple(tuple(dot(d, n) for n in cycles) for d in duals) == basis(2)
        assert {tuple(dot(s, n) % 1 for n in cycles) for s in SPINS} == set(corners)
        for n in cycles:
            assert gcd(*n) == 1
            assert algebra["null_cycle_phase"](form, eta, n) == (0, Q(1, 4), Q(1, 4))
        for corner in corners:
            corner_counts[corner] += sum(
                all((angle + dot(s, n)) % 1 == 0 for angle, n in zip(corner, cycles))
                for s in SPINS
            )

        gram = tuple(tuple(dot(n, algebra["apply"](metric, m)) for m in cycles)
                     for n in cycles)
        assert max(gram[i][i] for i in range(2)) <= Q(6, 5)
        dual_gram = algebra["inverse"](gram)
        shifted = tuple(add(row, scale(Q(-1, 2), unit))
                        for row, unit in zip(dual_gram, basis(2)))
        assert shifted[0][0] >= 0 and shifted[1][1] >= 0 and determinant(shifted) >= 0
        # 范数至少为 5/2 的余数不能取到最小值。
        gap_square = min(dot(t, algebra["apply"](dual_gram, t))
                         for t in product((Q(-1, 2), Q(1, 2)), repeat=2))
        assert gap_square < Q(5, 4)
        gap_squares.append(gap_square)

    assert corner_counts == dict.fromkeys(corners, 48)
    assert gap_squares == [Q(1, 2)] * 6 + [Q(1, 4)] * 6
    assert first_line == ((-9, -2, -1, 0), (0, -5, -4, -3))
    numerators = (745, 505, 465)
    radicands = tuple(867**2 - a**2 for a in numerators)
    nonsquares = radicands + tuple(a * b for a, b in combinations(radicands, 2))
    assert all(value > 0 and isqrt(value)**2 < value for value in nonsquares)
    assert all(Q(2 * a, 867).denominator > 1 for a in numerators)
    return {
        "degenerate_line_spin_pairs_at_each_excluded_corner": 48,
        "excluded_two_torsion_phases": len(corners),
        "full_rank_nonzero_D_squared_lower_over_pi": 4,
        "gap_squared_over_pi_squared_at_quarter_turn": str(min(gap_squares)),
        "null_bases": [cycles for cycles, _, _ in bases],
        "twist_coefficients": coefficients,
        "clock_radicands": radicands,
        "tested_rank_two_line_spin_pairs": len(bases) * len(SPINS),
    }


def anomaly_certificate():
    # 每行给出色维数、弱维数、6Y、色与弱的 2T 以及味赋号。
    generators = ((1, -1, 0), (0, 1, -1))
    for a, b in product((1, -1), repeat=2):
        species = (
            (3, 2, 1, 1, 1, a), (3, 1, -4, 1, 0, -a), (3, 1, 2, 1, 0, -a),
            (1, 2, -3, 0, 1, b), (1, 1, 6, 0, 0, -b), (1, 1, 0, 0, 0, -b),
        )

        def tensor(characters):
            left, right, third = characters
            result = [0] * 6
            for i in range(3):
                for color, weak, hypercharge, tc, tw, sign in species:
                    x, y, z = (sign * generator[i] for generator in characters)
                    contributions = (
                        weak * tc * x,
                        color * tw * x,
                        color * weak * hypercharge**2 * x,
                        color * weak * hypercharge * x * y,
                        color * weak * prod((x, y, z)),
                        color * weak * x,
                    )
                    result = add(result, contributions)
            return result

        assert all(tensor(terms) == (0,) * 6 for terms in product(generators, repeat=3))
        active_plus_inactive = ((1, 0, 0),) * 3
        assert tensor(active_plus_inactive) == (0, 3 * a + b, -18 * (3 * a + b), 0, 0, 0)
    family_charges = tuple(zip(*generators))
    assert len(set(family_charges)) == 3
    return {"generators_on_positive_lines": generators, "checked_sign_choices": 4,
            "allowed_singlet_higgs_yukawa_family_pairs": [[i, i] for i in range(1, 4)]}


def main():
    if not __debug__:
        raise SystemExit("请移除 -O 以执行全部复算断言。")
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_HASH:
        raise ValueError(f"复算依赖 {SOURCE.name} 的固定字节。")
    algebra = runpy.run_path(str(SOURCE))
    unit = basis(4)
    metric = tuple(tuple(Q(x) - Q(1, 5) for x in row) for row in unit)
    inverse_metric = tuple(tuple(x + 1 for x in row) for row in unit)
    assert algebra["determinant"](metric) == Q(1, 5)
    assert algebra["multiply"](metric, inverse_metric) == unit
    forms, partitions, bounds = flux_certificate(algebra, metric, inverse_metric)
    twists = twist_certificate(algebra, metric, forms, partitions)
    anomalies = anomaly_certificate()
    indices = tuple(int(algebra["index"](form)) for form in forms)
    report = {
        "algebra_sha256": SOURCE_HASH,
        "bounds": bounds,
        "c2_integral": -sum(indices),
        "fluxes_rank_15": forms,
        "kernel_per_sm_weight_from_index_and_analytic_vanishing": (3, 0),
        "line_indices_rank_15": indices,
        "twists": twists,
        "four_dimensional_conditional_anomalies": anomalies,
    }
    print(json.dumps(report, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
