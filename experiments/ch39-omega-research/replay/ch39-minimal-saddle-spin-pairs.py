"""最低作用单场扇区的有理群运算、二挠平面与自旋配对计数。"""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def check_curve():
    group = run_path(str(Path(__file__).with_name("ch39-three-cover-spin-fourier-support.py")))
    add, negate = group["add"], group["negate"]
    q = (Fraction(0), Fraction(1))
    p = (Fraction(1, 4), Fraction(7, 8))
    twice = add(q, q)
    thrice = add(twice, q)
    assert twice == negate(p) and twice[0].denominator == 4
    assert thrice == (56, 419)
    difference = add(p, negate(q))
    assert difference == negate(thrice) and add(difference, difference) is not None
    assert [fixed for fixed in range(3) if (8 - fixed) % 3 == 0] == [2]
    print("2Q =", group["format_point"](twice), "3Q =", group["format_point"](thrice),
          "P−Q 的二倍非零")


def check_spins():
    # 前一对辛坐标张成 h*E[2]。沿横向自旋的平移只动这两个特征标位。
    distribution = Counter()
    by_transverse = Counter()
    by_mode = Counter()
    for a, b in product(range(8), repeat=2):
        odd_count = 0
        for x, y in product(range(2), repeat=2):
            parity = ((a ^ x) & (b ^ y)).bit_count() % 2
            by_transverse[x, y, parity] += 1
            by_mode[parity] += 1
            odd_count += parity
        distribution[odd_count] += 1
    for x, y in product(range(2), repeat=2):
        assert (by_transverse[x, y, 1], by_transverse[x, y, 0]) == (28, 36)
    assert distribution == {1: 40, 3: 24}
    assert by_mode == {0: 144, 1: 112}
    for n in (-1, 1):
        m = 3 * n
        assert 3 - m*n == 0 and m - Fraction(3, n) == 0
        for r in (0, 1):
            b0, b1 = (1, 0) if n > 0 else (0, 1)
            dolbeault = (r*b0, r*b0 + r*b1, r*b1)
            assert (dolbeault[1], dolbeault[0] + dolbeault[2]) == (r, r)
    print("固定横向自旋时 28 奇、36 偶；全部 256 个自旋的成对态、空态", by_mode[1], by_mode[0])
    print("固定纵向自旋，四种横向选择中有一对的次数 -> 纵向自旋数", dict(sorted(distribution.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请去掉 -O 以运行断言。")
    check_curve()
    check_spins()
