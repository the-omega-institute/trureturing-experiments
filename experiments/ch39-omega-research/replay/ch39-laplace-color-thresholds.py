"""阈值对数作双侧指数展宽时单位公共矩形预算的临界尺度。"""
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def envelope(left, right, length, depth):
    # 区间内无原子，各分量是端点值的双曲正弦插值。
    weight = (length/2).tanh()/2
    lower = weight*max((a+b).lower() for a, b in zip(left, right))
    upper = weight*(max(a.upper() for a in left)+max(b.upper() for b in right))
    if depth == 0 or upper-lower < arb("1e-17"):
        return lower.lower(), upper.upper()
    factor = 1/(2*(length/2).cosh())
    middle = [(a+b)*factor for a, b in zip(left, right)]
    ll, lu = envelope(left, middle, length/2, depth-1)
    rl, ru = envelope(middle, right, length/2, depth-1)
    return ll+rl, lu+ru


def mass(events, scale, grids, positive_reference):
    x = [v[0] for v in events]
    lengths = [(b-a)/scale for a, b in zip(x, x[1:])]
    assert all(d > 0 for d in lengths)
    decay = [(-d).exp() for d in lengths]
    width = grids + int(positive_reference)
    left = []
    value = [arb(0)]*width
    for k, (_, index, sign) in enumerate(events):
        if k:
            value = [z*decay[k-1] for z in value]
        value[index] += sign
        left.append(value.copy())
    value = [arb(0)]*width
    rows = [None]*len(events)
    for k in reversed(range(len(events))):
        if k < len(decay):
            value = [z*decay[k] for z in value]
        rows[k] = [a+b for a, b in zip(left[k], value)]
        value[events[k][1]] += events[k][2]
    lower = sum(max(x.lower() for x in row) for row in (rows[0], rows[-1]))/2
    upper = sum(max(x.upper() for x in row) for row in (rows[0], rows[-1]))/2
    for l, r, length in zip(rows, rows[1:], lengths):
        lo, hi = envelope(l, r, length, 19)
        lower += lo
        upper += hi
    assert upper-lower < arb("2e-10")
    return lower, upper


def verify():
    data = source["endpoints"]()
    events = sorted(((s.log(), j, 2*i-1) for j, pair in enumerate(data)
                     for i, row in enumerate(pair) for s in row), key=lambda p: p[0].mid())
    for index, x in enumerate((".20410322", ".20410326")):
        low, high = mass(events, arb(x), len(data), True)
        if index == 0:
            assert low > 1
        else:
            assert high < 1
        print("指定对数展宽、正参考最小质量包围", x, low.str(13), high.str(13))


if __name__ == "__main__":
    verify()
