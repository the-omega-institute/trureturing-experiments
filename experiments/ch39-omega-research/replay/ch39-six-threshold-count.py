"""用规范投影、区间变号数与切比雪夫系检验六块阈值的最少重数。"""

from fractions import Fraction
from functools import cache, reduce
from itertools import permutations, product
from math import comb, factorial, gcd, perm, prod

# 统一乘 15 的三支一圈系数，依次为 Q、U、D、L、E。
DIRAC = ((2, 30, 20), (16, 0, 10), (4, 0, 10), (6, 10, 0), (12, 0, 0))
SCALAR = (2, 10, 5)
GAUGE_PROJECTIONS = ((0, 1, 0), (0, 0, 1), (5, 5, -8), (5, 1, -2),
                     (0, 2, -3), (-5, 3, 8), (-5, 3, 2))
ZERO_TARGET = (5, -3, 4)


def projection(functional):
    """在五个费米表示与已知的标量方向上求同一个三支线性泛函。"""
    def evaluate(row):
        return sum(a * b for a, b in zip(functional, row))

    values = tuple(map(evaluate, DIRAC))
    divisor = reduce(gcd, values)
    return tuple(value // divisor for value in values), Fraction(evaluate(SCALAR), divisor)


def interval_weights(row, counts):
    return tuple(sorted(abs(w) for w, count in zip(row, counts) if w for _ in range(count)))


@cache
def maximum_changes(weights):
    """穷举至多三个区间的方向和严格端点序。合并端点只会删去中间状态。"""
    count = len(weights)
    assert count <= 3
    best = 0
    for order in permutations(range(2 * count)):
        if any(order.index(i) > order.index(i + count) for i in range(count)):
            continue
        for signs in product((-1, 1), repeat=count):
            jumps = tuple(w * sign for w, sign in zip(weights, signs))
            jumps += tuple(-w for w in jumps)
            previous = level = changes = 0
            for endpoint in order:
                level += jumps[endpoint]
                if level:
                    changes += int(previous * level < 0)
                    previous = level
            best = max(best, changes)
    return best


def check_wronskians():
    # 缩放 s=Ht 后，k 次修正的系数绝对值至多 binom(n+k,n) r^k。
    # 模型四个动量节点均不大于 x_3；费曼参数 x(1-x) 不大于 1/4。
    r = Fraction(28, 1000) * Fraction(3, 10**7) / 4
    epsilon = Fraction(6, 10**7)
    for n in range(1, 4):
        for j in range(4):
            def term(k):
                return comb(n + k, n) * perm(n + k, j) * r**k

            # k>=4 时相邻项比为 r*(k+n+1)/(k+1)*(k+n+1)/(k+n+1-j) < 4r。
            bound = sum(term(k) for k in range(1, 4)) + term(4) / (1 - 4*r)
            assert bound < epsilon

    for size in range(1, 4):
        # 除去常数核 f_0 的首列；用 Leibniz 展开与逐项扰动控制其余子式。
        error = 0
        for degrees in permutations(range(1, size + 1)):
            entries = [perm(n, j) for j, n in enumerate(degrees, 1)]
            error += prod(x + epsilon for x in entries) - prod(entries)
        monomial_wronskian = prod(factorial(n) for n in range(1, size + 1))
        assert error < Fraction(4, 10_000) < monomial_wronskian
        print("Wronskian 基准、绝对误差上界", monomial_wronskian, error)


def verify():
    check_wronskians()
    candidates = [c for c in product(range(7), repeat=5) if sum(c) <= 6]
    for functional, expected in zip(GAUGE_PROJECTIONS, (121, 68, 27, 13, 11, 7, 5)):
        row, scalar = projection(functional)
        assert scalar == Fraction(row[0] + row[3], 4) and scalar != 0
        assert max(abs(w / scalar) for w in row) <= 8
        remaining = []
        for counts in candidates:
            weights = interval_weights(row, counts)
            # 伴随的谱计算要求至少三次变号。四个以上活动区间在此放行。
            if len(weights) >= 4 or maximum_changes(weights) >= 3:
                remaining.append(counts)
        candidates = remaining
        assert len(candidates) == expected
        print("规范投影、剩余重数组数", row, len(candidates))

    expected = [(1, 1, 1, 2, 1), (2, 0, 1, 2, 1), (2, 1, 0, 2, 1),
                (2, 1, 1, 1, 1), (2, 1, 1, 2, 0)]
    assert candidates == expected
    row, scalar = projection(ZERO_TARGET)
    assert row == (0, 2, 1, 0, 1) and scalar == 0
    changes = [maximum_changes(interval_weights(row, c)) for c in candidates]
    assert changes == [3, 1, 2, 3, 2]
    # 四个零矩迫使 2u+d+e 几乎处处为零。单条 U 移动时 D、E 必须在同一区间反移。
    assert all(u == d + e for u, d, e in zip(DIRAC[1], DIRAC[2], DIRAC[4]))
    assert all(c[1] <= 1 and c[2] <= 1 and c[4] <= 1 for c in candidates)
    assert [c for c in candidates if c[1] == 0] == [(2, 0, 1, 2, 1)]
    print("零目标投影的最大变号数", changes)
    print("唯一未排除的组成 2Q+2L+D+E")


if __name__ == "__main__":
    verify()
