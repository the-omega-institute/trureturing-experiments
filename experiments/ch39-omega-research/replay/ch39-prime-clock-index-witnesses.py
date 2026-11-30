"""用十八个素数的相位夹住留出零点高度，再计算严格闭合五链的整格指数。"""
from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
WITNESSES = (37,38,57,64,68,71)


def prime_heights():
    hardy = run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
    ctx.prec = 192
    prime_logs = {p:arb(p).log() for p in range(2,65) if hardy["spf"][p] == p}
    assert len(prime_logs) == 18
    def real(t):
        return arb(t.numerator)/t.denominator

    @cache
    def count(t):
        n = real(t).zeta_nzeros().unique_fmpz()
        assert n is not None
        return int(n)

    @cache
    def sign(t):
        val = hardy["hardy"](real(t), 32, cutoff=64, prime_logs=prime_logs)
        assert not val.contains(0)
        return 1 if val > 0 else -1

    heights = {}
    for n in WITNESSES:
        left, right = Fraction(10), Fraction(250)
        while (count(left),count(right)) != (n-1,n):
            midpoint = (left+right)/2
            if count(midpoint) < n:
                left = midpoint
            else:
                right = midpoint
        assert sign(left)*sign(right) == -1
        while right-left > Fraction(1,1<<32):
            midpoint = (left+right)/2
            if sign(midpoint) == sign(left):
                left = midpoint
            else:
                right = midpoint
        assert sign(left)*sign(right) == -1
        heights[n] = real(left).union(real(right))
        print(n, "有限素数和的变号区间",str(left),str(right),flush=True)
    print("用于组织编号的有理端点计数",count.cache_info().currsize,
          "有限和严格符号总数",sign.cache_info().currsize,flush=True)
    return heights


def verify():
    heights = prime_heights()
    reveal = run_path(str(ROOT/"ch39-index-clock-holdout-reveal.py"))
    edges, sites = reveal["frozen"]["geometries"]()[1]
    targets = [(n,reveal["frozen"]["angles"](heights[n])) for n in WITNESSES]
    ctx.prec = 128
    labels = reveal["certify_family"]("有限素数双钟", edges, sites, targets)
    assert [index for index,_ in labels] == [2,3,3,2,3,3]


if __name__ == "__main__":
    with patch.object(acb,"zeta_zero",side_effect=AssertionError), patch.object(
        acb,"zeta_zeros",side_effect=AssertionError
    ):
        verify()
