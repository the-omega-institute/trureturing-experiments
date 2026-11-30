"""无平移最短弧相位与原双钟的独立性及同一对有限频格上的实际零点见证。"""
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, acb, ctx

here = Path(__file__).resolve().parent
shell = run_path(str(here/"ch39-arc-relative-determinant.py"))


def squarefree(n):
    result = 1
    for p in range(2,isqrt(n)+1):
        odd = False
        while n%p==0:
            n //= p
            odd = not odd
        if odd:
            result *= p
    return result*n


def verify():
    ctx.prec = 192
    classes = []
    for d in (12,244,724,804):
        cosine = 1-Fraction(d,2*867)
        classes.append(squarefree(cosine.denominator**2-cosine.numerator**2))
        assert (2*cosine).denominator != 1
    assert classes == [2,2*13*31*61,2*7*181,2*3*37*67]
    # 四个不同的虚二次子域给四个不同的符号特征标。
    assert len(set(classes))==4
    freq = [shell["a"],shell["b"],6*shell["theta"](12)]
    ref = None
    row = []
    for n in (9357,57992):
        t = acb.zeta_zero(n).imag
        phases = [t*w/(2*arb.pi()) for w in freq]
        cells = [int((x*1024).floor().unique_fmpz())%1024 for x in phases[:2]]
        assert cells == [732,368]
        if ref is None:
            ref = phases[2]
        else:
            diff = phases[2]-ref
            dist = abs(diff-(diff+arb(1)/2).floor())
            assert arb(".48865") < dist < arb(".48866")
            print("最短弧六次相位相距的周数",dist.str(14))
        row.append((n,cells))
    print("四平方类与同格的两个真实零点",classes,row)


if __name__=="__main__":
    verify()
