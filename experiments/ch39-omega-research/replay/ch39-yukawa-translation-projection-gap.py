"""用整数算术核验十三格平移余类投影的最小正强度。"""

from collections import Counter
from fractions import Fraction
from itertools import product
import json


P = 13
SCALE = 10**15
FULL = (1 << P) - 1
H = (3, -4, -4, 4)
F = (4, 5, -4, -5)
SHIFT = (0, 0, 5, 5)
WITNESS = (2, 3, 5, 6, 10, 11)


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True)) % P


def polynomial(x):
    # 1 + Σ_{d=1}^6 (z^d+z^-d)，其中 x=z+z^-1。
    previous, current = 2, x
    value = 1 + current
    for _ in range(2, 7):
        previous, current = current, x*current - previous
        value += current
    return value


def cosine_intervals():
    # 在 [-2,2] 的有理网格上找到六个不同的根，再将各根隔离至一单位末位。
    points = range(-2*SCALE, 2*SCALE+1, SCALE//10)
    def sign(tick):
        value = polynomial(Fraction(tick, SCALE))
        assert value != 0
        return value > 0
    brackets = []
    for lo, hi in zip(points, points[1:]):
        if sign(lo) == sign(hi):
            continue
        while hi-lo > 1:
            mid = (lo+hi)//2
            if sign(mid) == sign(lo):
                lo = mid
            else:
                hi = mid
        brackets.append((lo, hi))
    assert len(brackets) == 6
    return list(reversed(brackets))


def histogram_signature(indices):
    # 在乘 -7 后的圆周位掩模上，旋转交集的大小数出给定无向距离的配对。
    mask = sum(1 << ((-7*j) % P) for j in indices)
    counts = []
    for d in range(1, 7):
        shifted = ((mask << d) | (mask >> (P-d))) & FULL
        counts.append((mask & shifted).bit_count())
    assert sum(counts) == len(indices)*(len(indices)-1)//2
    return (len(indices), *counts)


def subset_minimum():
    roots = cosine_intervals()
    histogram = Counter()
    for mask in range(1, FULL):
        if mask.bit_count() <= 6:
            histogram[histogram_signature([j for j in range(P) if mask & (1 << j)])] += 1
    def interval(row):
        m, *counts = row
        return tuple(m*SCALE + sum(n*root[side] for n, root in zip(counts, roots))
                     for side in (0, 1))
    ordered = sorted((interval(row), row) for row in histogram)
    (lo, hi), signature = ordered[0]
    runner_up = min(bounds[0] for bounds, _ in ordered[1:])
    assert 0 < lo < hi < runner_up
    assert sum(histogram.values()) == 4095 and len(histogram) == 186
    assert signature == (6, 1, 3, 2, 4, 2, 3) and histogram[signature] == P
    assert histogram_signature(WITNESS) == signature
    return {"subsets": sum(histogram.values()), "signatures": len(histogram),
            "min_signature": signature, "min_multiplicity": histogram[signature],
            "subset_interval": [lo, hi], "other_lower": runner_up,
            "scaled_energy_interval": [2*lo, 2*hi], "denominator": SCALE}


def audit_projection():
    # 在原四维坐标上直接相减，独立于三维字符正交化简。
    assert dot(H, SHIFT) == 0 and dot(F, SHIFT) == 7
    sites = [((0, 1, 5*j % P, (5*j+1) % P) if j in WITNESS
              else (0, 0, 5*j % P, 5*j % P)) for j in range(P)]
    assert sites[0] == (0, 0, 0, 0) and sites[1] == SHIFT
    moved = {tuple((v+a) % P for v, a in zip(x, SHIFT)) for x in sites}
    commutator_count = len(set(sites).symmetric_difference(moved))
    assert commutator_count == 12

    def times(k):
        return Counter((dot(H, site)-dot(k, site)) % P for site in sites)

    one_each = Counter(range(P))
    assert times(F) == times(tuple(-f for f in F)) == one_each
    coset = {k for k in product(range(P), repeat=4) if dot(k, SHIFT) == 7}
    expected = {((3+7*x) % P, (-4+7*y) % P, -7*z % P, (4+7*z) % P)
                for x, y, z in product(range(P), repeat=3)}
    assert coset == expected and len(coset) == P**3
    direct = [0]*P
    for k in coset:
        counts = times(k)
        for p, n in counts.items():
            for q, m in counts.items():
                direct[(p-q) % P] += n*m
    # 相同横向位移的站点，才对纤维范数和有贡献。
    fiber = [0]*P
    for j, l in product(range(P), repeat=2):
        if (j in WITNESS) == (l in WITNESS):
            fiber[(-7*(j-l)) % P] += P**3
    difference = {v-w for v, w in zip(direct, fiber)}
    assert len(difference) == 1  # 差多项式为 Φ13 的整数倍。
    return {"site_indices": WITNESS, "coset_size": len(coset),
            "zero_channels": ["+f", "-f"], "shift_symmetric_difference": commutator_count,
            "cyclotomic_multiple": difference.pop()}


def main():
    if not __debug__:
        raise RuntimeError("重放需要启用整数断言")
    print("GAP", json.dumps(subset_minimum(), separators=(",", ":")))
    print("WITNESS", json.dumps(audit_projection(), separators=(",", ":")))


if __name__ == "__main__":
    main()
