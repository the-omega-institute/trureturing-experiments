"""第 39 章欧氏标量曲率符号的交配对、指标及曲率界复算。"""

import json
from fractions import Fraction


def intersection(left, right):
    """在两条因子方向的正整数上同调生成元下计算交配对。"""
    return left[0] * right[1] + left[1] * right[0]


def check_cover(k, n):
    """计算度数为 k 和 n² 的因子覆盖上的特征数。"""
    alpha = (1, 0)
    beta = (0, 1)
    basis = (alpha, beta)
    pairing = [[intersection(left, right) for right in basis] for left in basis]
    assert pairing == [[0, 1], [1, 0]]

    degree = k * n**2
    pulled_back_alpha = (k, 0)
    pulled_back_beta = (0, n**2)
    assert intersection(pulled_back_alpha, pulled_back_beta) == degree

    surface_euler = k * (2 - 2 * 3)
    genus = 1 - surface_euler // 2
    assert genus == 1 + 2 * k
    assert surface_euler % 2 == 0
    # p₁(TX) 是两个因子切丛 Euler 类的平方和。环面的 Euler 类为零。
    p1_number = intersection((surface_euler, 0), (surface_euler, 0))
    ahat_four = Fraction(-p1_number, 24)
    chern = (1, 1)
    chern_square = intersection(chern, chern)
    index = Fraction(chern_square, 2) + ahat_four
    assert (p1_number, chern_square, index) == (0, 2, 1)
    return {
        "k": k,
        "n": n,
        "degree": degree,
        "surface_genus": genus,
        "intersection": pairing,
        "p1_number": p1_number,
        "chern_square": chern_square,
        "index": int(index),
    }


def check_curvature_example(k, n):
    lower_metric_ratio = Fraction(1, 2)
    scalar_min = Fraction(1)
    # 对 A_Σ = 8π、A_T = 1 使用 π < 22/7，整个比较保留有理数。
    pi_upper = Fraction(22, 7)
    surface_bound = 1 / (4 * lower_metric_ratio * k)
    torus_upper = 2 * pi_upper / (lower_metric_ratio * n**2)
    twist_upper = surface_bound + torus_upper
    gap = scalar_min / 4 - twist_upper
    assert twist_upper == Fraction(151, 1008)
    assert gap == Fraction(101, 1008) > 0
    return {"twist_upper": str(twist_upper), "positivity_margin": str(gap)}


def check_explicit_solution():
    # 沿用 Einstein–Maxwell 例中以 2π 为单位的两因子面积。
    area_surface, area_torus = Fraction(16, 9), Fraction(2)
    flux = 3
    kappa = 1
    field_strength = flux / area_torus
    surface_curvature = -4 / area_surface
    scalar = 2 * surface_curvature
    cosmological = scalar / 4
    stress = kappa * field_strength**2 / 2
    assert (cosmological - stress, cosmological + stress) == (surface_curvature, 0)
    # 同一标量曲率由 Kähler 积分除以体积给出。
    assert scalar == -8 / area_surface
    assert cosmological == Fraction(-9, 8)
    first_betti = 2 * 3 + 2
    assert first_betti == 8 > 4
    return {"scalar": str(scalar), "Lambda": str(cosmological), "b1": first_betti}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请启用断言后运行复算。")
    report = {
        "covers": [check_cover(k, n) for k, n in ((1, 1), (8, 12), (32, 24))],
        "curvature_example_k8_n12": check_curvature_example(8, 12),
        "explicit_solution": check_explicit_solution(),
    }
    print(json.dumps(report, indent=2, ensure_ascii=False))
