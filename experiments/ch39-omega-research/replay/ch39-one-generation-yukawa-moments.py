"""用有理幂和与有限符号变化检验冻结单代狄拉克模型的汤川模长辨识阶数。"""
from fractions import Fraction as F
from itertools import accumulate, pairwise, permutations
from math import comb


def two_root_powers(total, product, degree):
    values = [F(2), F(total)]
    for _ in range(2, degree+1):
        values.append(total*values[-1]-product*values[-2])
    return values[:degree+1]


def shift(moments, offset):
    return [sum(comb(n, j)*offset**(n-j)*moments[j] for j in range(n+1))
            for n in range(len(moments))]


def majorana_pair():
    # 移动到 4 两侧；原夸克偏移是 z²−z−8/3 的两个实根。
    quarks = two_root_powers(F(1), F(-8, 3), 5)
    centered = [(-3)**j+3*q for j, q in enumerate(quarks)]
    left = shift(centered, 4)
    right = shift([(-1)**j*v for j, v in enumerate(centered)], 4)
    # 判定两根都在 (−4,4)，两个电子平方也严格为正。
    assert 16-4-F(8, 3) > 0 and 16+4-F(8, 3) > 0
    assert left[:5] == right[:5] and left[5]-right[5] == F(-560, 3)
    print("固定非零马约拉纳块：五次带权幂和的两例之差", left[5]-right[5])


def zero_majorana_pair():
    # 两组轻子成对放在 4±√8、4±√2；夸克成对放在 4±2、4±√6。
    def moments(lepton_variance, quark_variance):
        raw = [0 if j % 2 else 2*(lepton_variance**(j//2)+3*quark_variance**(j//2))
               for j in range(7)]
        return shift(raw, 4)
    left, right = moments(8, 4), moments(2, 6)
    assert left[:6] == right[:6] and left[6]-right[6] == 96
    walk_orders = set(permutations((1, 1, 3, 3, -1, -1, -3, -3)))
    counts = []
    for steps in walk_orders:
        path = [v for v in accumulate(steps) if v]
        counts.append(sum(x*y < 0 for x, y in pairwise(path)))
    assert len(walk_orders) == 2520 and max(counts) == 5
    print("零马约拉纳块：六次幂和之差、步序数、最大换号数", left[6]-right[6],
          len(walk_orders), max(counts))


if __name__ == "__main__":
    majorana_pair()
    zero_majorana_pair()
