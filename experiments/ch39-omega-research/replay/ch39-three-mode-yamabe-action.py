"""以标准库有理数复算 Yamabe 常数与欧氏 Einstein–Maxwell 作用的代数关系。"""

from fractions import Fraction as Q
from math import isqrt


def check_product_metrics():
    # A 是平坦环面面积，计算 A/π、V/π² 和 Y²/π²。
    curvature = -1
    euler_characteristic = 2 - 2 * 3
    surface_area_over_pi = Q(2 * euler_characteristic, curvature)
    scalar = 2 * curvature
    assert surface_area_over_pi == 8 and scalar == -2
    for denominator in (1, 4, 16, 64):
        torus_area_over_pi = Q(1, denominator)
        volume_over_pi2 = surface_area_over_pi * torus_area_over_pi
        assert scalar**2 * volume_over_pi2 == Q(32, denominator)
    print("双曲曲面与平坦环面乘积：4 组归一化标量平方相符")


def check_action_integrals():
    # 有理 Kähler 类使两项作用都能直接复算。由场方程确定各样例的 κ。
    cases = ((0, 1), (0, -3), (3, 1), (-2, -3), (5, -4))
    for m, n in cases:
        u, v = Q(2), Q(1, 7)
        horizontal = m - Q(3, n)
        index = 3 - m * n
        s, t = horizontal / u, n / v
        cosmological_constant = -2 / u
        kappa = 2 * cosmological_constant / (s**2 - t**2)
        assert kappa > 0

        # 检查 Ricci 方程的两个块。第二个块是平坦的。
        stress = (s**2 - t**2) / 2
        assert cosmological_constant + kappa * stress == -4 / u
        assert cosmological_constant - kappa * stress == 0
        scalar = 2 * (-4 / u)
        assert scalar == 4 * cosmological_constant < 0
        volume_over_pi2 = 4 * u * v
        yamabe_square_over_pi2 = scalar**2 * volume_over_pi2

        # 杯积计算与常本征密度的逐点自对偶分解相互核对。
        kahler_square = 2 * u * v
        flux_pairing = horizontal * v + n * u
        flux_square = 2 * horizontal * n
        assert flux_square == -2 * index
        maxwell = (2 * flux_pairing**2 / kahler_square - flux_square) / 2
        plus = u * v * (s + t)**2 / 2
        minus = u * v * (s - t)**2 / 2
        assert plus - minus == flux_square
        assert (plus + minus) / 2 == maxwell
        gravity = -cosmological_constant * volume_over_pi2 / (4 * kappa)
        assert gravity == yamabe_square_over_pi2 / (64 * kappa * abs(cosmological_constant))

        action = gravity + maxwell
        assert action > 0 and action == u * n**2 / v
        assert action == gravity + abs(flux_square) / 2 + min(plus, minus)
        assert action**2 == index**2 + 4 * u * n**2 / kappa
        assert yamabe_square_over_pi2 * action == 256 * n**2
        assert volume_over_pi2 * action == 4 * u**2 * n**2
    print("5 组单场鞍点：Ricci、杯积、对偶能量、作用与 Yamabe 恒等式相符")


def check_independent_fields():
    u, v, n = Q(2), Q(1, 7), 3
    cosmological_constant = -2 / u
    vertical_density = n / v
    kappa = -2 * cosmological_constant / vertical_density**2
    gravity = -cosmological_constant * u * v / kappa
    vertical_maxwell = u * v * vertical_density**2 / 2
    mixed_maxwell = Q(6, 2)  # 反自对偶混合场，c²=-6。
    action = gravity + vertical_maxwell + mixed_maxwell
    yamabe_square_over_pi2 = (4 * cosmological_constant)**2 * 4 * u * v
    assert yamabe_square_over_pi2 * (action - mixed_maxwell) == 256 * n**2
    print("独立混合场与垂直场：双场作用的 3P 偏移相符")


def check_fixed_index():
    b = Q(7, 5)
    for index in (3, -3, 0, 2, 18):
        # I=3 的无穷族取 12 个样例，其余四族取完整正因数集。
        target = abs(3 - index)
        if target:
            magnitudes = [k for k in range(1, target + 1) if target % k == 0]
        else:
            magnitudes = list(range(1, 13))
        values = []
        for k in magnitudes:
            for n in (k, -k):
                m = (3 - index) // n
                assert 3 - m * n == index
            action_square = index**2 + b * k**2
            values.append((action_square, k**4 / action_square))
        # 第二个分量为 Y⁴/(256π²)²，固定 Λ 下亦与 V² 成正比。
        assert values[0] == (index**2 + b, 1 / (index**2 + b))
        assert all(
            first[0] < second[0] and first[1] < second[1]
            for first, second in zip(values, values[1:])
        )
    print("5 个固定净指标：单位通量同时给出作用、体积与 |Y| 的最小值")


def check_threshold_action():
    thresholds = (
        (Q(16), Q(3), 0),
        (Q(16), Q(4), 0),
        (Q(16), Q(5), 3),
        (Q(1, 64), Q(1, 5), 1),
        (Q(1), Q(5), 5),
        (Q(3, 2), Q(20), 20),
    )
    for b, threshold, expected_index in thresholds:
        gap = max(Q(0), threshold**2 - b)
        floor = isqrt(gap.numerator // gap.denominator)
        min_index = floor + (floor**2 < gap)
        assert min_index == expected_index
        expected = min_index**2 + b
        assert expected >= threshold**2
        if min_index:
            assert (min_index - 1)**2 + b < threshold**2
            assert expected < (threshold + 1)**2

        # 独立枚举有符号 (m,n)；D² ≥ L²n⁴ 恰为 |Y|≤ε 的条件。
        candidates = {}
        for m in range(-30, 31):
            for n in range(-12, 13):
                if n == 0:
                    continue
                index = 3 - m * n
                action_square = index**2 + b * n**2
                if action_square >= threshold**2 * n**4:
                    candidates[m, n] = action_square
                    if abs(n) > 1:
                        unit_action_square = index**2 + b
                        assert action_square / n**4 < unit_action_square < action_square
        assert min(candidates.values()) == expected
        minimizers = {pair for pair, value in candidates.items() if value == expected}
        assert minimizers == {
            ((3 - index) // n, n) for index in (min_index, -min_index) for n in (1, -1)
        }
    print("6 组阈值：整通量最小作用与阈值取整公式相符")


def check_collapse_sequence():
    u, b = Q(2), Q(7, 5)
    for sign in (1, -1):
        previous_normalized_action, previous_volume = None, None
        for magnitude in (1, 10, 100, 10**6):
            index = sign * magnitude
            n, m = 1, 3 - index
            action_square = (3 - m * n)**2 + b * n**2
            assert magnitude**2 < action_square < (magnitude + 1)**2
            volume_square_over_pi4 = (4 * u**2)**2 / action_square
            yamabe_fourth_over_pi4 = 256**2 / action_square
            normalized_action_square = action_square / magnitude**2
            assert normalized_action_square == 1 + b / magnitude**2
            cosmological_constant = -2 / u
            assert yamabe_fourth_over_pi4 == (4 * cosmological_constant)**4 * volume_square_over_pi4
            if previous_normalized_action is not None:
                assert 1 < normalized_action_square < previous_normalized_action
                assert 0 < volume_square_over_pi4 < previous_volume
            previous_normalized_action = normalized_action_square
            previous_volume = volume_square_over_pi4
    print("两种指标符号各 4 个样例：作用平方增长，体积平方与 Y⁴ 反比下降")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("精确断言需要启用，请去掉 -O。")
    check_product_metrics()
    check_action_integrals()
    check_independent_fields()
    check_fixed_index()
    check_threshold_action()
    check_collapse_sequence()
