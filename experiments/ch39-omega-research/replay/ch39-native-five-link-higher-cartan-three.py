"""用精确算术复算等权五步度量上的整 Cartan 通量。"""

import hashlib
import json
import runpy
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd
from pathlib import Path


SOURCE_COMMIT = "fe82fa6cd4333c2c3ac336bc130f57335867de47"
SOURCE_HASH = "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247"
SOURCE = Path(__file__).with_name("ch39-three-family-cartan-native-metric-discriminant.py")

U = (1, 0, 0, 0, 0, 0)
U_EVEN_INDEX = (1, -1, 0, 0, 0, 0)
E3 = (0, 0, 1, 0)
E4 = (0, 0, 0, 1)
V_NULL = (1, -1, 0, 0)
ZERO_PHASE = (0, 0, 0, 0)
QUARTER = Fraction(1, 4)


def check_small_index_arithmetic():
    # 至多有三个非零分量的零和向量可补成 (a,b,-a-b)。
    zeros = [
        (a, b) for a, b in product(range(5), repeat=2)
        if (a * a + a * b + b * b) % 5 == 0
    ]
    assert zeros == [(0, 0)]

    # 四个 t_i 均非零时，s 的支撑恰是正积的支撑。
    # 这些非负积的总和整除总指标。
    support_counts = {}
    for total_index in (1, 3):
        cases = set()
        for products in product(range(total_index + 1), repeat=4):
            product_sum = sum(products)
            if not product_sum or total_index % product_sum:
                continue
            positive = tuple(sorted(value for value in products if value))
            cases.add(positive)
        support_counts[total_index] = sorted(cases)
    assert support_counts == {1: [(1,)], 3: [(1,), (1, 1, 1), (1, 2), (3,)]}
    assert all(sum(signs) for signs in product((-1, 1), repeat=3))

    # 对正积 (1,2)，重排和同时换号后 s=(1,-1,0,0)。
    # s=0 处的两个 t 分量的平方和是剩余的 5。
    remainder = 5 * (1**2 + (-1)**2) - (1**2 + 2**2)
    possible_absolute_values = [
        (a, b) for a, b in combinations_with_replacement(range(1, 3), 2)
        if a * a + b * b == remainder
    ]
    assert possible_absolute_values == [(1, 2)]
    assert gcd(*possible_absolute_values[0]) == 1
    return support_counts


def check_witness(source, metric, inverse, star, base, lattice_index, t, s,
                  phases, cycles, expected):
    apply = source["apply"]
    dot_wedge = source["WEDGE"]
    multiply = source["multiply"]
    transpose = source["transpose"]
    v = apply(star, base)
    assert gcd(*base) == gcd(*v) == 1
    assert apply(star, v) == tuple(5 * value for value in base)
    assert source["index"](base) == source["index"](v) == 0
    minors = [base[i] * v[j] - base[j] * v[i] for i, j in combinations(range(6), 2)]
    assert gcd(*minors) == lattice_index
    wedge_pair = sum(x * y for x, y in zip(base, apply(dot_wedge, v)))
    assert wedge_pair > 0 and wedge_pair % lattice_index**2 == 0
    assert sum(t) == sum(s) == 0
    assert sum(value * value for value in t) == 5 * sum(value * value for value in s)

    numerators = tuple(tuple(a * ui + b * vi for ui, vi in zip(base, v))
                       for a, b in zip(t, s))
    assert all(value % lattice_index == 0 for line in numerators for value in line)
    forms = tuple(tuple(value // lattice_index for value in line) for line in numerators)
    assert tuple(map(sum, zip(*forms))) == (0,) * 6
    assert tuple(map(sum, zip(*phases))) == ZERO_PHASE
    columns = transpose(forms)
    star_columns = multiply(star, columns)
    assert multiply(star_columns, transpose(star_columns)) == tuple(
        tuple(5 * value for value in row) for row in multiply(columns, forms)
    )
    stresses = [source["stress"](metric, inverse, form) for form in forms]
    assert not any(map(sum, zip(*(sum(tensor, ()) for tensor in stresses))))
    assert tuple(source["index"](form) for form in forms) == expected
    indices = expected
    assert indices == tuple(wedge_pair // lattice_index**2 * a * b for a, b in zip(t, s))
    assert tuple(i for i, index in enumerate(indices) if not index) == tuple(cycles)
    for i, direction in cycles.items():
        assert gcd(*direction) == 1
        bare, holonomy, distance = source["null_cycle_phase"](forms[i], phases[i], direction)
        assert (bare, holonomy, distance) == (0, QUARTER, QUARTER)
    for form, index in zip(forms, indices):
        assert source["determinant"](source["skew"](form)) == index**2

    return {
        "wedge_pair": wedge_pair,
        "null_basis_saturation_index": lattice_index,
        "null_basis": (base, v),
        "fluxes": forms,
        "phases_in_turns": tuple(tuple(map(str, phase)) for phase in phases),
        "null_periods_by_zero_based_line": cycles,
        "line_indices": indices,
        "kernel_from_index_and_analytic_vanishing": (
            sum(max(0, index) for index in indices),
            sum(max(0, -index) for index in indices),
        ),
    }


def main():
    if not __debug__:
        raise SystemExit("复算需执行全部断言，请去掉 -O。")
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_HASH:
        raise ValueError(f"请使用提交 {SOURCE_COMMIT} 中的 {SOURCE.name}。")
    source = runpy.run_path(str(SOURCE))
    source["check_general_discriminant"]()
    source["check_stress_cross_basis"]()

    identity = source["IDENTITY"]
    multiply = source["multiply"]
    transpose = source["transpose"]
    steps = identity + ((-1, -1, -1, -1),)
    inverse = multiply(transpose(steps), steps)
    metric = tuple(tuple(entry - Fraction(1, 5) for entry in row) for row in identity)
    assert source["determinant"](metric) == Fraction(1, 5)
    assert multiply(metric, inverse) == identity
    hodge_rational_factor = source["rational_star"](metric)
    assert all(value.denominator == 1 for row in hodge_rational_factor for value in row)
    star = tuple(tuple(int(value) for value in row) for row in hodge_rational_factor)
    wedge = source["WEDGE"]
    hodge_gram = multiply(wedge, star)
    assert multiply(star, star) == tuple(tuple(5 * entry for entry in row) for row in
                                        multiply(wedge, wedge))
    assert multiply(transpose(star), wedge) == hodge_gram
    assert multiply(multiply(transpose(star), wedge), star) == tuple(
        tuple(5 * entry for entry in row) for row in wedge
    )
    # Hodge Gram 的特征值为 1 和 5，各坐标单位向量的 H 范数平方为 3。
    hodge_shift = tuple(tuple(entry - int(i == j) for j, entry in enumerate(row))
                        for i, row in enumerate(hodge_gram))
    assert hodge_shift == transpose(hodge_shift)
    assert multiply(hodge_shift, hodge_shift) == tuple(
        tuple(4 * entry for entry in row) for row in hodge_shift
    )
    assert all(hodge_gram[i][i] == 3 for i in range(6))
    small_index_cases = check_small_index_arithmetic()

    def witness(base, lattice_index, t, s, phases, cycles, expected):
        return check_witness(source, metric, inverse, star, base, lattice_index, t, s,
                             phases, cycles, expected)

    quarter_e3 = (0, 0, QUARTER, 0)
    quarter_e4 = (0, 0, 0, QUARTER)
    su4_two = witness(
        U_EVEN_INDEX, 2, (1, -1, 2, -2), (1, -1, 0, 0),
        ((0, 0, 0, -2 * QUARTER), ZERO_PHASE, quarter_e4, quarter_e4),
        {2: E4, 3: E4}, (1, 1, 0, 0),
    )
    su4_mirror = witness(
        U, 1, (2, 1, -2, -1), (1, -1, 0, 0),
        ((0, 0, -2 * QUARTER, 0), ZERO_PHASE, quarter_e3, quarter_e3),
        {2: E3, 3: E3}, (6, -3, 0, 0),
    )
    su5_three = witness(
        U, 1, (1, 0, 2, -2, -1), (1, -1, 0, 0, 0),
        ((-QUARTER, 0, -3 * QUARTER, 0), (QUARTER, 0, 0, 0),
         quarter_e3, quarter_e3, quarter_e3),
        {1: V_NULL, 2: E3, 3: E3, 4: E3}, (3, 0, 0, 0, 0),
    )
    bare_phase, bare_holonomy, _ = source["null_cycle_phase"](
        su5_three["fluxes"][1], ZERO_PHASE, (3, 0, 1, 1)
    )
    assert (bare_phase, bare_holonomy) == (Fraction(-3, 2), Fraction(1, 2))
    degrees = tuple(form[0] for form in su5_three["fluxes"][2:])
    assert degrees == (2, -2, -1)
    assert all(form[1:] == (0,) * 5 for form in su5_three["fluxes"][2:])
    pairs = sum(map(abs, degrees))
    su5_three["bare_periodic_spin_kernel_from_two_dimensional_reduction"] = (3 + pairs, pairs)

    print(json.dumps({
        "source_commit": SOURCE_COMMIT,
        "source_sha256": SOURCE_HASH,
        "metric_determinant": "1/5",
        "S": star,
        "checked_spin_structures_per_null_period": 16,
        "su4_small_index_positive_product_cases": small_index_cases,
        "su4_minimum_positive_mirror_free_witness": su4_two,
        "su4_net_three_with_mirror_witness": su4_mirror,
        "su5_exact_three_witness": su5_three,
    }, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
