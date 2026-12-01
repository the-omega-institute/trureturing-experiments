"""复算五步度量上 (0,0,3) 见证的正谱权、应力和行列式。"""

import hashlib
import json
import runpy
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path


ANCHOR = Path(__file__).with_name("ch39-native-five-link-coupled-seven-weight-obstruction.py")
ANCHOR_SHA256 = "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55"
GENERATORS = ((1, 0, -1), (0, 1, -1))


def quadratic(weights, coefficients):
    """返回对称矩阵的三个独立条目 (11,12,22)。"""
    return tuple(
        sum(c * weight[i] * weight[j] for weight, c in zip(weights, coefficients, strict=True))
        for i, j in ((0, 0), (0, 1), (1, 1))
    )


def determinant(matrix):
    a, b, c = matrix
    return a * c - b * b


def defect(matrix):
    a, _, c = matrix
    return 5 * c - a


def check_native_stress():
    assert hashlib.sha256(ANCHOR.read_bytes()).hexdigest() == ANCHOR_SHA256
    anchor = runpy.run_path(str(ANCHOR))
    source_path = anchor["SOURCE"]
    assert hashlib.sha256(source_path.read_bytes()).hexdigest() == anchor["SOURCE_HASH"]
    source = runpy.run_path(str(source_path))
    metric, inverse, star = anchor["check_native_metric"](source)
    witness = anchor["check_counterexample"](source, metric, inverse, star)
    u, v, _ = witness["fluxes"]
    t_u = source["stress"](metric, inverse, u)
    t_v = source["stress"](metric, inverse, v)
    t_uv = source["stress"](metric, inverse, tuple(a + b for a, b in zip(u, v)))
    assert any(any(row) for row in t_u)
    assert all(b == -5 * a and d == a + b
               for a, b, d in zip(sum(t_u, ()), sum(t_v, ()), sum(t_uv, ())))

    forms = (u, v)
    wedge = source["flux_gram"](source["transpose"](forms))
    starred_forms = tuple(source["apply"](star, form) for form in forms)
    pair = source["flux_gram"](source["transpose"](forms + starred_forms))
    # 固有 L² Gram 为此矩阵除以 sqrt(5)。
    integrated = tuple(row[2:] for row in pair[:2])
    assert wedge == ((0, 3), (3, 0))
    assert integrated == ((3, 0), (0, 15))
    assert source["determinant"](metric) == Fraction(1, 5)
    return witness["line_indices"], integrated


def check_weights():
    fundamental = tuple(zip(*GENERATORS))
    dual = tuple(tuple(-x for x in row) for row in fundamental)
    roots = tuple(tuple(fundamental[i][k] - fundamental[j][k] for k in range(2))
                  for i, j in ((0, 1), (0, 2), (1, 2)))
    assert roots == ((1, -1), (2, 1), (1, 2))
    assert fundamental == ((1, 0), (0, 1), (-1, -1))
    root_rows = tuple(quadratic((row,), (1,)) for row in roots)
    fundamental_rows = tuple(quadratic((row,), (1,)) for row in fundamental)
    assert fundamental_rows == tuple(quadratic((row,), (1,)) for row in dual)
    assert tuple(map(defect, root_rows)) == (4, 1, 19)
    assert tuple(map(defect, fundamental_rows)) == (-1, 5, 4)
    baseline = quadratic(fundamental, (1, 1, 1))
    assert baseline == (2, 1, 2)
    assert defect(baseline) == 8
    assert determinant(baseline) == 3
    assert quadratic(roots, (1, 1, 1)) == tuple(3 * entry for entry in baseline)
    assert quadratic(roots + roots, (1,) * 6) == tuple(6 * entry for entry in baseline)

    # Cauchy–Binet 将行列式写成每对权行的二维子式平方乘权重乘积。
    for sector, expected in ((roots, 9), (fundamental, 1)):
        for (x1, y1), (x2, y2) in combinations(sector, 2):
            assert (x1 * y2 - x2 * y1)**2 == expected

    # 逐射线证明根扇区的两个归一化下界。
    assert tuple(4 * c - a for a, _, c in root_rows) == (3, 0, 15)
    assert tuple(5 * defect(row) - row[0] - row[2] for row in root_rows) == (18, 0, 90)
    assert tuple(Fraction(defect(row), row[2]) for row in root_rows) == (4, 1, Fraction(19, 4))
    assert tuple(9 * defect(row) - row[0] - 5 * row[2] for row in root_rows) == (30, 0, 150)
    assert tuple(Fraction(b, c) for _, b, c in root_rows) == (-1, 2, Fraction(1, 2))
    assert tuple(Fraction(b, c) for _, b, c in fundamental_rows if c) == (0, 1)
    assert quadratic(roots, (0, 1, 0)) == (4, 2, 1)
    assert determinant(quadratic(roots, (1, 1, 0))) > 0

    # 分母二范数平方为 26，且保留 K22 和 K12 可以精确移动到正定零应力。
    assert 1 + 5**2 == 26
    assert all(determinant((5, cross, 1)) > 0 for cross in (-1, 2))
    # 允许有符号权时，三根已能形成正定零应力矩阵。
    assert quadratic(roots, (Fraction(4, 3), 1, Fraction(-1, 3))) == (5, 0, 1)
    return fundamental, roots, root_rows, fundamental_rows, baseline


def check_completions(fundamental, roots, baseline):
    uniform = (1, 1, 1)
    skewed = (Fraction(27, 11), Fraction(3, 11), Fraction(3, 11))
    assert sum(uniform) == sum(skewed)
    first, second = (quadratic(fundamental, weights) for weights in (uniform, skewed))
    assert first == baseline and defect(first) == 8
    assert second == (Fraction(30, 11), Fraction(3, 11), Fraction(6, 11))
    assert defect(second) == 0 and determinant(second) == Fraction(171, 121)
    assert max(skewed) / min(skewed) == 9
    other_weights = tuple(Fraction(value, 17) for value in (42, 6, 3))
    other = quadratic(fundamental, other_weights)
    assert sum(other_weights) == sum(skewed) and defect(other) == 0
    assert other[1] / other[2] == Fraction(1, 3) != second[1] / second[2]

    # 同一质量平方多重集上的两种固定权线分配，共同正逆平方质量核。
    masses = ((1, 9, 9), (9, 1, 9))
    assert sorted(masses[0]) == sorted(masses[1])
    slopes = tuple(quadratic(fundamental, tuple(Fraction(1, m) for m in levels))
                   for levels in masses)
    assert slopes == ((Fraction(10, 9), Fraction(1, 9), Fraction(2, 9)),
                      (Fraction(2, 9), Fraction(1, 9), Fraction(10, 9)))
    assert tuple(map(defect, slopes)) == (0, Fraction(16, 3))
    assert all(determinant(k) == Fraction(19, 81) for k in slopes)

    # 基本权、根和迹项同时存在的一个精确混合例子。
    root_mix = quadratic(roots, (1, 2, 3))
    required_w1 = 9 + defect(root_mix) + defect(baseline)
    assert required_w1 == 80
    mixed = tuple(sum(row) for row in zip(quadratic(fundamental, (required_w1, 1, 1)),
                                          root_mix, baseline))
    assert defect(mixed) == 0 and determinant(mixed) == 1684
    assert quadratic(fundamental, (9, 1, 1)) == (10, 1, 2)
    assert determinant((10, 1, 2)) == 19
    # 根、基本权和迹基线给出交叉比两端与行列式最大点的见证。
    assert quadratic(roots + fundamental, (1, 0, 0, 4, 0, 0)) == (5, -1, 1)
    assert quadratic(roots + fundamental, (0, 1, 0, 1, 0, 0)) == (5, 2, 1)
    assert quadratic(fundamental, (5, 1, 0)) == (5, 0, 1)
    assert tuple(determinant((5, r, 1)) for r in (-1, 0, 2)) == (4, 5, 1)
    # Q 的非零条目为 Q12=Q21=3，检查 det(KQ) 与判别式。
    for a, b, c in (second, mixed, slopes[0]):
        det_kq = (3 * b)**2 - (3 * a) * (3 * c)
        assert det_kq == -9 * determinant((a, b, c))
        assert (6 * b)**2 - 4 * det_kq == 180 * c**2
    return first, second, other, slopes, mixed


def main():
    if not __debug__:
        raise SystemExit("请启用断言运行复算程序。")
    indices, gram = check_native_stress()
    fundamental, roots, root_rows, fundamental_rows, baseline = check_weights()
    first, second, other, slopes, mixed = check_completions(fundamental, roots, baseline)
    # 积分 z²，其中 z=ξ(1-ξ)，为同源固有时关系的无量纲因子。
    dirac_moment = sum(Fraction((-1)**j * comb(2, j), j + 3) for j in range(3))
    assert dirac_moment == Fraction(1, 30)
    result = {
        "witness_indices": indices,
        "integrated_form_gram_times_sqrt5": gram,
        "root_defect_rows": tuple(map(defect, root_rows)),
        "fundamental_defect_rows": tuple(map(defect, fundamental_rows)),
        "trace_defect": defect(baseline),
        "root_defect_min_over_k22": 1,
        "root_defect_max_over_k22": "19/4",
        "root_defect_min_over_coordinate_trace": "1/5",
        "root_defect_min_over_energy": "1/9",
        "fundamental_weight_ratio_min": 9,
        "equal_total_weight_responses_11_12_22": (first, second),
        "second_stress_zero_equal_total_response_11_12_22": other,
        "isospectral_mass_assignment_responses_11_12_22": slopes,
        "mixed_response_11_12_22": mixed,
        "dirac_fermi_parameter_moment": str(dirac_moment),
        "stress_zero_mixed_cross_ratio_range": (-1, 2),
        "stress_zero_mixed_det_over_k22_squared_range": (1, 5),
    }
    print(json.dumps(result, default=str, sort_keys=True))


if __name__ == "__main__":
    main()
