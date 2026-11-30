"""同一物质同时匹配色响应和固有时真空差时，三个等权中性质量的必要与达到。"""
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def absolute_rows(matrix):
    return [sum(abs(x) for x in row) for row in matrix.tolist()]


def jacobian(values):
    return arb_mat([[arb(1) for _ in values], [2*x for x in values],
                    [x*(1+2*x.log()) for x in values]])


def verify():
    data = source["endpoints"]()
    profiles = []
    for widths, shifted in data:
        ref, target = ([1/s for s in row] for row in (widths, shifted))
        def difference(f):
            return sum(f(z) for z in target)-sum(f(z) for z in ref)
        # 原跃迁的迹及平方迹与钟相严格无关。
        assert difference(lambda z: z).contains(0)
        assert difference(lambda z: z**2).contains(0)
        profiles.append((difference(lambda z: z*z.log()), difference(lambda z: z**2*z.log())))
    pairs = [(a[0]-b[0], a[1]-b[1]) for a in profiles[:4] for b in profiles[4:]]
    assert min(abs(u) for u, _ in pairs) > arb("1.6679e-8")
    assert min(v for _, v in pairs) > arb("3.2921e-6")
    assert max(v for _, v in pairs) < arb("8.4707e-6")
    positive = sum(u > 0 for u, _ in pairs)
    negative = sum(u < 0 for u, _ in pairs)
    assert positive + negative == 32 and positive > 0 and negative > 0
    print("一次质量矩差的正负配对数、对数真空矩差区间", positive, negative,
          min(v for _, v in pairs).str(13), max(v for _, v in pairs).str(13))

    base = [arb(k) for k in (1, 2, 3)]
    inverse = jacobian(base).inv()
    radius = arb(".001")
    box = [x+arb(0, radius) for x in base]
    identity = arb_mat([[int(i==j) for j in range(3)] for i in range(3)])
    contraction = max(absolute_rows(identity-inverse*jacobian(box)))
    worst = max(max(absolute_rows(inverse*arb_mat([[profiles[0][0]-a], [0],
                                                   [profiles[0][1]-b]]))) for a, b in profiles)
    assert contraction < 1 and worst + contraction*radius < radius
    print("三中性场的盒半径、中心位移上界、压缩常数",
          radius.str(5), worst.str(12), contraction.str(12))


if __name__ == "__main__":
    verify()
