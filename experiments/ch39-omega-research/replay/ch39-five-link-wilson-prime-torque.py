"""在原五链十个等权方环上，用同一有限显式公式测量整段转轴的 Wilson 作用。"""
from collections import defaultdict
from fractions import Fraction
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

prior = run_path(str(Path(__file__).with_name("ch39-yukawa-loop-prime-square.py")))
band, shell = prior["band"], prior["shell"]


def coefficients(r, s):
    # sin^{2r}(at) sin^{2s}(bt) 的复指数系数。
    return {(i, j): Fraction((-1)**abs(i+j)*comb(2*r, r+i)*comb(2*s, s+j), 4**(r+s))
            for i in range(-r, r+1) for j in range(-s, s+1)}


def term(polynomial, high, a, b, cutoff_error):
    arithmetic = defaultdict(lambda: arb(0))
    baseline = linear = norm = arb(0)
    for (i, j), rational in polynomial.items():
        if (i, j) <= (0, 0) or not rational:
            continue
        assert polynomial[-i, -j] == rational
        c = arb(2*rational.numerator)/rational.denominator
        f = 2*abs(i*a+j*b)
        assert arb(1)/32 < f < 5
        norm += abs(c)
        baseline += c*band["window"]["nonprime"](f)
        linear += c*(f/2).exp()*band["window"]["hyperbolic_window"](arb(1)/2)
        for n, (g, _) in band["prime"]["prime_band"](f).items():
            p = band["prime"]["prime_base"](n)
            arithmetic[n] += c*arb(p).log()/arb(n).sqrt()*band["finite"]["density"](g, 12)
    const = polynomial[0, 0]
    center = arb(const.numerator)/const.denominator
    observed = baseline - sum(w*(z-center) for w, z in high)
    expected = sum(arithmetic.values(), arb(0))
    assert abs(expected-observed) < norm*cutoff_error
    print("各素数幂贡献", [(n, v.str(10)) for n, v in sorted(arithmetic.items())])
    return expected, observed, linear


def first_bands(first, second, a, b, shape):
    rows = []
    for (i, j), q in second.items():
        if (i, j) <= (0, 0):
            continue
        freq = 2*abs(i*a+j*b)
        assert freq+arb(1)/16 < arb(40).log()
        for n in range(2, 40):
            if not band["prime"]["prime_base"](n):
                continue
            gap = abs(freq-arb(n).log())
            if gap < arb(1)/16:
                rows.append((gap, n, 2*first[i, j], 2*q))
            else:
                assert gap > arb(1)/16
    rows.sort(key=lambda row: float(row[0]))
    assert all(left[0] < right[0] for left, right in zip(rows, rows[1:]))
    assert [(n, p, q) for _, n, p, q in rows] == [
        (13, Fraction(-1,2), 1), (2, Fraction(-1,2), 1),
        (5, 1, Fraction(-3,2)), (3, Fraction(-1,2), 1), (32, 0, Fraction(-1,4))]
    assert rows[1][0] < arb(1)/32 < rows[2][0]
    assert arb(1)/4 < shape < arb(1)/3
    print("前五个通带门槛", [(n, gap.str(15)) for gap, n, _, _ in rows])


def verify():
    ctx.prec = 160
    a, b = shell["a"], shell["b"]
    hs = prior["certified_heights"](4000)
    tail = band["tail"](4000, arb(5))
    first = defaultdict(Fraction)
    for (r, s, amplitude) in ((1,1,8), (2,1,16), (1,2,16)):
        for index, c in coefficients(r, s).items():
            first[index] += amplitude*c
    second = {index: -32*c for index, c in coefficients(2, 2).items()}
    first_data, second_data = [], []
    for h in hs:
        v = 2*(h/384).sinc()**12
        x, y = (a*h).sin()**2, (b*h).sin()**2
        first_data.append((v, 8*x*y*(1+2*x+2*y)))
        second_data.append((v, -32*(x*y)**2))
    l1 = term(first, first_data, a, b, tail)
    l2 = term(second, second_data, a, b, tail)
    shape = 1-arb(8741547)/12563572
    first_bands(first, second, a, b, shape)
    assert abs(2*l1[0]+l2[0]) < arb("1e-40")
    assert l1[0] < 0 and l2[0] > 0
    for method, c, d in zip(("算术", "3474枚零点", "线性主项"), l1, l2):
        minimum = -c/(2*d)
        assert d > 0 and 0 < minimum < 1
        if method == "线性主项":
            assert arb(".86706") < minimum < arb(".86707") and c+2*d*shape < -7
        else:
            assert abs(minimum-arb(1)/4) < arb("1e-9") and c+2*d*shape > arb(".00578")
        print(method, "极小的平方正弦与锐角度数", minimum.str(12), (minimum.sqrt().asin()*180/arb.pi()).str(11))
        print(method, "一次、二次系数、原轴读数、原轴导数、垂直轴导数",
              *(x.str(14) for x in (c, d, shape*(c+d*shape), c+2*d*shape, c+2*d)))


if __name__ == "__main__":
    verify()
