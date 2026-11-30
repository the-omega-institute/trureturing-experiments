"""十三格单位规范刚度的联合角力。按重复访问权求和周期返回余尾。"""
from collections import Counter
from itertools import product

from flint import arb


def adjacency_spectrum():
    def absolute_index(k):
        return min(k % 13, (-k) % 13)

    counts = Counter()
    for k in product(range(13), repeat=4):
        counts[tuple(sorted(absolute_index(i) for i in (*k, -sum(k))))] += 1
    cosines = [2*(2*arb.pi()*j/13).cos() for j in range(7)]
    return [(sum(cosines[j] for j in key), n) for key, n in counts.items()]


def local_weights(temperature):
    eps = 1/temperature.sqrt()
    a = 8*eps
    i0 = arb.pi().sqrt()/2*(a*a/4).exp()*(a/2).erfc()
    i1 = (1-a*i0)/2
    i2 = (i0-a*i1)/2
    i3 = (2*i1-a*i2)/2
    z = eps*i2/(2*i1)
    eta = eps*i3/(3*i2*z)
    assert 0 < eta < 1 and (9+eta)*z < 1
    return z, eta


def tail(z, eta, spectrum):
    h = 1-eta
    b = h*(9+eta)*z*z
    total = arb(0)
    for eig, multiplicity in spectrum:
        q = eig*z
        full = (1-h*h*z*z)/(1-q+b)
        previous, current = arb(1), q
        partial = 1+q
        for n in range(2, 11):
            back = 10*h*z*z if n == 2 else b
            previous, current = current, q*current-back*previous
            partial += current
        total += multiplicity*(full-partial)
    return total/(13**4*eta)


def verify():
    spectrum = adjacency_spectrum()
    ends = list(map(arb, ("3.46", "3.5", "4", "5", "7", "10", "20", "50")))
    lower = arb(1)
    for lo, hi in zip(ends, ends[1:]):
        z, eta = local_weights(lo)
        # 四至十步的半迹导数小于 10^-36。十方向粗界足以覆盖舍入误差。
        short_error = 2*hi*arb("1e-36")*sum((10*z)**n/n for n in range(4,11))
        sign = arb(".0294555")-hi*arb(".236")*tail(z, eta, spectrum)-short_error
        print("温度段、联合角导数下界",lo.str(4),hi.str(4),sign.lower().str(10))
        lower = lower.min(sign)
    assert lower > arb(".00191471")
    print("全段最小联合下界", lower.lower().str(12))


if __name__ == "__main__":
    verify()
