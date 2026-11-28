"""十二阶闭路相位群上，对称连续时间随机游走产生质量源的最大倍率。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-shell-casimir-mass-source.py")))
TRACE = shell["TRACE"]


def cosine(k):
    a, b = TRACE[k % 12]
    return (a + b*arb(3).sqrt())/2


def eigenvalues(rates):
    return [(-sum(rate*(1-cosine(k*q)) for k, rate in rates.items())).exp() for q in range(7)]


def verify():
    ctx.prec = 256
    x = (3-arb(5).sqrt())/2
    amplitude = (1-x**4)/2
    assert arb(".4893568818738") < amplitude < arb(".4893568818740")
    assert (x*x-3*x+1).contains(0) and 0 < x < arb(2)/5
    # F'(x)<0 所用的有理上界，作用域为 0≤x≤2/5, a≤1/2。
    r = Fraction(2, 5)
    assert 4*r**3*(Fraction(1, 6)+r**3) + 3*r*r*(1+r**4) < 1
    for k in range(1, 7):
        # 对三个偶荷，余弦均半整数，用原单位根表整数核对。
        assert all(TRACE[(q*k) % 12][1] == 0 for q in (2, 4, 6))
        e2, e4, e6 = (2-TRACE[(q*k) % 12][0] for q in (2, 4, 6))
        assert e6 <= 4*e2 and e4 <= 3*e2 and e2 <= e4+e6

    b = x-amplitude/3
    s = x*x+amplitude/2
    v = (b*s+amplitude/2)/(x*x)
    assert 0 < b < 1 and 0 < s < 1 and 1 < v < 1/x
    total = -2*x.log()
    imbalance = v.log()/arb(3).sqrt()
    positive = {1: total/2+imbalance, 5: total/2-imbalance}
    reference = {4: -2*b.log()/3, 6: -s.log()/2}
    assert all(rate > 0 for rate in (*positive.values(), *reference.values()))
    transfer_plus = (arb(1), x*x*v, x, x*x, x**3, x*x/v, x**4)
    transfer_minus = (arb(1), b*s, b, s, b, b*s, arb(1))
    for rates, exact in ((positive, transfer_plus), (reference, transfer_minus)):
        roots = eigenvalues(rates)
        assert all(abs(a-b) < arb("1e-65") for a, b in zip(roots, exact))
        # 逆离散 Fourier 直接给出时长一的有限转移矩阵首行。
        probabilities = [(exact[0] + exact[6]*(-1)**k
                          + 2*sum(exact[q]*cosine(k*q) for q in range(1, 6)))/12
                         for k in range(12)]
        if rates is positive:
            assert all(p > 0 for p in probabilities)
        else:
            assert all(p.contains(0) if k % 2 else p > 0 for k, p in enumerate(probabilities))
        assert sum(probabilities).contains(1)
    for q, c, dim in zip((1, 4, 2, 3, 6), (3, -1, 1, -1, -2), (6, 3, 3, 2, 1)):
        assert abs(transfer_minus[q]-transfer_plus[q]+amplitude*c/dim) < arb("1e-65")
    print("连续时间最大倍率、荷二正核乘子", amplitude.str(16), x.str(16))


if __name__ == "__main__":
    verify()
