"""用有理数核对紧 Kähler 单场鞍点的经典作用、首个严格作用隙及有符号通量计数。"""

from fractions import Fraction as Q


def action_square(m, n, b):
    """返回作用除以 4π²/e² 后的平方。"""
    assert n != 0 and b > 0
    index = 3 - m * n
    return index**2 + b * n**2


def check_integrals():
    # 在允许类上选有理 (u,v)，由场方程恢复正耦合。所有作用以 4π²/e² 为单位。
    for m, n in ((0, 1), (0, -3), (3, 1), (-2, -3), (5, -4)):
        u, v = Q(2), Q(1, 7)
        horizontal = m - Q(3, n)
        s, t = horizontal / u, n / v
        lam = -2 / u
        kappa = 2 * lam / (s**2 - t**2)
        assert kappa > 0
        volume = u * v  # 真实体积再乘 (2π)²。
        w_square = 2 * volume
        flux_w = horizontal * v + n * u
        flux_square = 2 * horizontal * n
        maxwell = (2 * flux_w**2 / w_square - flux_square) / 2
        gravity = -lam * volume / kappa
        assert maxwell == volume * (s**2 + t**2) / 2
        total = gravity + maxwell
        assert total == volume * t**2 and total > 0
        assert total**2 == action_square(m, n, 4 * u / kappa)
    print("五组有理鞍点的引力项与 Maxwell 杯积之和逐项相符")


def check_gaps():
    # 枚举用于核对代表点及分界；无穷格上的界见报告。
    sectors = [(m, n) for m in range(-10, 11) for n in range(-10, 11) if n]
    for b in (Q(1, 16), Q(1, 8), Q(1), Q(12)):
        values = {pair: action_square(*pair, b) for pair in sectors}
        levels = sorted(set(values.values()))
        assert levels[:2] == [b, min(b + 1, 9 * b)]
        lowest = {pair for pair, value in values.items() if value == b}
        assert lowest == {(-3, -1), (3, 1)}
        three = {pair: value for pair, value in values.items() if 3 - pair[0] * pair[1] == 3}
        assert sorted(set(three.values()))[:2] == [9 + b, 9 + 4 * b]
        assert {pair for pair, value in three.items() if value == 9 + b} == {(0, -1), (0, 1)}
        print("b =", b, "最低两个不同的归一化作用平方", *levels[:2])


def check_signed_pairs():
    plus, minus = {}, {}
    for n in range(-12, 13):
        if n:
            plus[n] = 0
            if 6 % n == 0:
                minus[n] = 6 // n
    assert sorted(n for n in minus if n > 0) == [1, 2, 3, 6]
    assert all(3 - m * n == -3 for n, m in minus.items())
    assert all(action_square(m, n, Q(3)) == action_square(plus[n], n, Q(3))
               for n, m in minus.items())
    assert 4 in plus and 4 not in minus
    print("负三指标容许的有符号 n", sorted(minus), "，正三指标另含 n=±4 等扇区")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("精确断言需要启用，请去掉 -O。")
    check_integrals()
    check_gaps()
    check_signed_pairs()
