"""保留完整有限整数模塔的连续结点，实现五个零点窗所需的点接触数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, fmpz


def arc_cosines(squared_chord, count):
    # cos(theta)=(1734-d)/1734；本壳弦长平方均为偶数。
    p, q = 867 - squared_chord//2, 867
    previous_numerator, numerator, denominator = fmpz(1), fmpz(p), fmpz(q)
    for _ in range(count):
        yield arb(numerator)/denominator
        previous_numerator, numerator = numerator, 2*p*numerator - q**2*previous_numerator
        denominator *= q


def contact_coefficients(t, reference):
    a = (t-reference)*(t+reference)/reference
    entries = {}
    total = arb(0)
    for k in range(1,20001):
        total += a*k**2 / (((t-k)*(t+k))*((reference-k)*(reference+k)))
        if k in (11090,11091,11092,20000):
            entries[k] = total
    # 对任意更高有限截止，用 sum 1/k² <= 1/20000 外包额外偏移。
    top = arb(11092)
    assert t < top and reference < top
    tail = a / (20000*(1-(top/20000)**2)**2)
    return a, [entries[11090], entries[11091], entries[11092].union(entries[20000]),
               entries[20000]+arb(0).union(tail)]


def verify():
    root = Path(__file__).resolve().parent
    previous = run_path(str(root/"ch39-integer-ring-load.py"))
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    centers = {n: acb.zeta_zero(n).imag for n in range(11428,11435)}
    eps, reference = arb(".005"), arb("11089.75")

    def levels(t):
        c, s, labels = data(modes, t)
        assert not s.contains(0)
        return [(v-c)/s for v in labels]

    assert centers[11431]-eps > 11089 and centers[11432]+eps < 11091
    for n, sign in ((11431,-1),(11432,1)):
        lo = centers[n]-eps
        for k in range(16):
            t = (lo+eps*k/8).union(lo+eps*(k+1)/8)
            assert all(sign*x > 0 for x in levels(t))
    cases = [[()] for _ in range(4)]
    floor = previous["scaled_floor"]
    for n in range(11429,11434):
        lo, hi = centers[n]-eps, centers[n]+eps
        bands = None
        for k in range(32):
            t = (lo+eps*k/16).union(lo+eps*(k+1)/16)
            values = [t*x/reference for x in levels(t)]
            bands = values if bands is None else [a.union(b) for a,b in zip(bands,values,strict=True)]
        m_lo, w_lows = contact_coefficients(lo, reference)
        m_hi, w_highs = contact_coefficients(hi, reference)
        for i, prefixes in enumerate(cases):
            strips = [(tuple(floor(v) for v in (y,m_lo,w_lows[i])),
                       tuple(-floor(-v) for v in (y,m_hi,w_highs[i]))) for y in bands]
            cases[i] = [(*p,s) for p in prefixes for s in strips if previous["feasible"]((*p,s))]
    assert not any(cases)
    print("单点任意强度：四种截止范围都排除五窗")

    # cos(theta)=745/867。用整数 Chebyshev 递推生成各傅里叶权重。
    weights = [(44+38*c)/25 for c in arc_cosines(244,11090)]
    assert all(w > 0 for w in weights)

    def reaction(t):
        return (arb(7287620)/t-arb(".06")*t +
                sum(w*t/((t-n)*(t+n)) for n,w in enumerate(weights,1)))

    for n, label in ((11429,1),(11430,5),(11431,5),(11432,4),(11433,2)):
        h = centers[n]
        lo, hi = (reaction(t)-levels(t)[label] for t in (h-eps,h+eps))
        assert lo*hi < 0
        print(n, "双点同分支两端", lo.str(10), hi.str(10))
    for n in (11428,11434):
        lo, hi = centers[n]-eps, centers[n]+eps
        assert lo.floor().unique_fmpz() == hi.floor().unique_fmpz() is not None
        # 正权使每个无极点窗内的反应递减；端点值包住整个时间格。
        points = [lo+eps*k/16 for k in range(33)]
        values = [reaction(t) for t in points]
        for k in range(32):
            x = values[k].union(values[k+1])
            assert all(not x.overlaps(v) for v in levels(points[k].union(points[k+1])))
        print(n, "双点固定后整窗排除")


if __name__ == "__main__":
    verify()
