"""同一个连续时间壳闭路生成元，分别读一次与两次绕行。"""
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))


def verify():
    ctx.prec = 320
    # 十二阶群：六荷先迫使 m 奇 n 偶；四荷再迫使 3 | n、3 ∤ m。
    for m in range(12):
        for n in range(12):
            conflicts = []
            for q, target_sign in ((6, 1), (4, 1), (2, -1)):
                p, r = m*q % 12, n*q % 12
                conflicts.append(p in (r, -r % 12)
                                 or (p == 0 and target_sign > 0)
                                 or (r == 0 and target_sign < 0))
            assert any(conflicts)
    walk = (14, 0, 7, 5, 14)
    real, imag = shell["path_phase"](walk)
    squared_norm = real**2 + 3*imag**2
    norm = isqrt(squared_norm)
    assert norm*norm == squared_norm and Fraction(real, norm) == Fraction(299, 301)
    powers = (3, 6, 10, 13, 16, 19, 22, 26)
    tested = (1, 2, 3, 4, 6, 7, 8, 12)
    # 全部余弦用有理递推，避免区间递推多步后的额外误差。
    cosine = Fraction(real, norm)
    values = [Fraction(1), cosine]
    for _ in range(2, max(tested)*max(powers)+1):
        values.append(2*cosine*values[-1]-values[-2])

    def row(q):
        exact = [1-values[q*k] for k in powers]
        return [arb(x.numerator)/x.denominator for x in exact]

    a, h = arb(1)/20, arb(1)/2
    targets = (h+a/2, h, h-a/2, h-a/3, h, h, h, h+2*a)
    matrix = arb_mat([row(q) for q in tested])
    rates = matrix.solve(arb_mat([[-v.log()] for v in targets]))
    assert all(arb(".023") < t < arb(".167") for t in rates.entries())

    def transfer(q):
        return (-(arb_mat([row(q)]) * rates)[0, 0]).exp()

    for q, contrast, dimension in zip((1, 4, 2, 3, 6), (3, -1, 1, -1, -2), (6, 3, 3, 2, 1)):
        diff = transfer(2*q) - transfer(q)
        assert abs(diff + a*contrast/dimension) < arb("1e-75")
    holdout = transfer(10) - transfer(5)
    assert arb("-.0156498870") < holdout < arb("-.0156498869")
    print("同一生成元乘子在荷五的留出差", holdout.str(18))


if __name__ == "__main__":
    verify()
