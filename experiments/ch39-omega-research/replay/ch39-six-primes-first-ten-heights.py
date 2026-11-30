"""以六个素数的相位、十四项截断和两端计数恢复前十枚正零点的有理高度盒。"""
from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent


def verify():
    hardy = run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))["hardy"]
    grid = run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))
    ctx.prec = 192
    logs = {p: arb(p).log() for p in (2, 3, 5, 7, 11, 13)}
    smallest = arb(10**6)

    @cache
    def sign(q):
        nonlocal smallest
        value = hardy(grid["real"](q), 32, cutoff=14, prime_logs=logs)
        smallest = smallest.min(abs(value).lower())
        assert not value.contains(0)
        return 1 if value > 0 else -1

    assert (grid["count"](10), grid["count"](51)) == (0, 10)
    depth, brackets = grid["initial_boxes"](10, 51, 10, sign)
    assert depth == 0 and len(brackets) == 10
    den = 2**30
    cells = []
    for a, b in brackets:
        while b-a > Fraction(1, den):
            mid = (a+b)/2
            if sign(mid) == sign(a):
                a = mid
            else:
                b = mid
        assert sign(a)*sign(b) == -1 and (b-a)*den == 1
        cells.append(int(a*den))
    assert cells == [15177045555,22572243185,26855203837,32668461986,35363753102,
                     40357851493,43936139987,46522090693,51545138268,53444245672]
    assert sign.cache_info().currsize == 342 and smallest > 0
    print("有理盒的左分子", cells, "共同分母", den)
    print("342 个符号区间的共同绝对值下界", smallest.str(14))


if __name__ == "__main__":
    with patch.object(acb, "zeta_zero", side_effect=AssertionError), patch.object(
        acb, "zeta_zeros", side_effect=AssertionError
    ):
        verify()
