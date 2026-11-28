"""十四枚真实零点的线性降权何时改变裸迹制备，以及等权的总变差半径。"""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpq

bare = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))
graph = bare["graph"]
A, B = bare["profiles"]
C = (-8, 4, 4)


def norm(row):
    return sum(k*k for k in row)


def verify():
    ctx.prec = 256
    heights = [z.imag for z in acb.zeta_zeros(1, 14)]
    identity = acb_mat([[int(i == j) for j in range(19)] for i in range(19)])
    degree = Counter(i for u, v, _, _ in graph["geo"]["edges"] for i in (u, v))
    ceiling = 12 * sum(arb(1 + degree[i]).log() for i in range(19))

    @cache
    def logarithms(charge):
        values = []
        for height in heights:
            det = (identity + graph["laplacian"](charge, height)).det()
            assert det.imag.contains(0) and det.real > 0
            values.append(det.real.log())
        return values

    @cache
    def scores(row):
        components = [logarithms(abs(q + sign*k))
                      for q, sign in ((1, 1), (1, 1), (-4, -1), (2, -1)) for k in row]
        return tuple(map(sum, zip(*components, strict=True)))

    @cache
    def endpoints(row):
        values = scores(row)
        return (sum(values) / 14,
                sum((14-i)*v for i, v in enumerate(values)) / 105)

    def average(row, blend):
        u, v = endpoints(row)
        return u + blend*(v-u)

    def gap_to_c(blend):
        a = average(A, blend)
        return (average(B, blend)-a)/98 - (average(C, blend)-a)/72

    start, end = gap_to_c(0), gap_to_c(1)
    assert start > 0 > end
    threshold = start / (start-end)
    rows = [(x, y, -x-y) for x in range(-63, 64) for y in range(x, 64)
            if y <= -x-y < 64]
    assert len(rows) == 2048
    for blend, other, ties in ((0, B, (A, B)), (threshold, B, (A, B, C)), (1, C, (A, C))):
        a = average(A, blend)
        slope = (average(other, blend)-a)/(norm(other)-24)
        assert slope > 0 and a + (6144-24)*slope > ceiling
        gaps = [a + (norm(row)-24)*slope - average(row, blend)
                for row in rows if row not in ties]
        assert all(g > 0 for g in gaps)
    print("线性降权参数临界点、相应总变差", threshold.str(15), (7*threshold/30).str(15))

    # 小于 1/14 的总变差都可一次从最大分量转至最小分量。
    a, b = scores(A), scores(B)
    slopes = [(y-x)/98 for x, y in zip(a, b, strict=True)]
    gaps = {}
    for row in rows:
        if row not in (A, B):
            gaps[row] = [x + (norm(row)-24)*s - y
                         for x, s, y in zip(a, slopes, scores(row), strict=True)]
    candidate = (-6, 1, 5)
    values = gaps[candidate]
    high, low = 1, 3
    assert all(values[high] > v for i,v in enumerate(values) if i != high)
    assert all(values[low] < v for i,v in enumerate(values) if i != low)
    radius = sum(values) / (14*(values[high]-values[low]))
    print("最近接触谱型、移出和移入的零点编号、总变差", candidate, high+1, low+1, radius.str(15))
    assert arb("0.01976032948407") < radius < arb("0.01976032948408")
    assert arb("0.99662821313012") < threshold < arb("0.99662821313014")

    def positive_through_ball(v):
        average_value = sum(v)/14
        span = max(x.upper() for x in v) - min(x.lower() for x in v)
        return average_value > radius*span

    assert all(positive_through_ball(v) for row,v in gaps.items() if row != candidate)
    assert positive_through_ball(slopes)
    assert positive_through_ball([x + (6144-24)*s - ceiling
                                 for x, s in zip(a, slopes, strict=True)])

    def shifted_score(row):
        v = scores(row)
        return sum(v)/14 + (v[low]-v[high])/50

    base = shifted_score(A)
    slope = (shifted_score(candidate)-base)/(norm(candidate)-24)
    assert slope > 0 and base + (6144-24)*slope > ceiling
    assert all(base + (norm(row)-24)*slope > shifted_score(row)
               for row in rows if row not in (A, candidate))
    for row, fourth in ((B, 2904), (C, 2592), (candidate, 2184)):
        weight = fmpq(6,norm(row)-24)
        moment = 4*((1-weight)*sum(k**4 for k in A) + weight*sum(k**4 for k in row))
        assert moment == fourth
    print("从第二枚向第四枚移动恰好 1/50 后的全格唯一支持", A, candidate)



if __name__ == "__main__":
    verify()
