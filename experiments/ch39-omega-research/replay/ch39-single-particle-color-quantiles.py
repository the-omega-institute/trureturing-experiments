"""用独立均匀单粒子和可复位的一位记忆读出有重数的原壳端谱。"""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb

from flint import arb, ctx


def verify_quantiles():
    levels = (2, 2, 3, 7)
    n = len(levels)
    count = 12
    checked = 0
    for sample in combinations_with_replacement(sorted(set(levels)), count):
        if any(abs(Fraction(sum(z <= x for z in sample), count)
                   - Fraction(sum(z <= x for z in levels), n)) >= Fraction(1, 2*n)
               for x in set(levels)):
            continue
        for i, expected in enumerate(levels):
            index = ((2*i + 1)*count - 1) // (2*n)
            assert sample[index] == expected
        checked += 1
    assert checked > 0


def median_tail(r):
    return arb(sum(comb(r, k) * 7 ** (r-k) for k in range(r//2+1, r+1))) / 8 ** r


def verify():
    verify_quantiles()
    ctx.prec = 256
    n = 43
    for s, exponent, target in ((36, 40, "6.26e-10"), (76, 70, "5.70e-22")):
        samples = 2*n*n*exponent
        empirical_tail = 2*n*arb(-exponent).exp()
        allowed = arb(target)

        def error(per_sample_failure):
            failure = empirical_tail + samples * per_sample_failure
            return 40 * ((1 + arb(2) ** -s).log() + 25*arb(2).log()*failure)

        rounds = next(r for r in range(1, 251, 2) if error(median_tail(r)) < allowed)
        # 固定时长的 Ramsey 读数。分辨率含概率估计及反求能量的有限舍入。
        delta = Fraction(1, 2 ** (s + 29))
        fixed_calls = 64 * (s+exponent) * 2 ** (2*s+54)
        assert 2 * fixed_calls * delta ** 2 == 8*(s+exponent)
        fixed_tail = 2 * arb(-8*(s+exponent)).exp()
        assert delta * 16 * 2 ** 20 / 7 + Fraction(1, 2 ** (s+8)) < Fraction(1, 2 ** (s+6))
        assert error(fixed_tail) < allowed
        print("独立单粒子、相位位数、中位数轮数、全动量误差上界",
              samples, s+32, rounds, error(median_tail(rounds)).str(12))
        print("固定时长方案每粒子的短脉冲数、全动量误差上界",
              fixed_calls, error(fixed_tail).str(12))


if __name__ == "__main__":
    verify()
