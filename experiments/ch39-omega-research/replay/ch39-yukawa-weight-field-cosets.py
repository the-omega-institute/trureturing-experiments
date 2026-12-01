"""在 Z[ζ13] 内复算权重域的频率轨道、多项式及漏测反例。"""

from collections import Counter
import json


P = 13


def reduce_phi(c):
    # ζ^13=1，再用 Φ13 消去 ζ^12，返回唯一的十二维整数系数。
    return tuple(x-c[-1] for x in c[:-1])


def scalar(n):
    return (n,) + (0,)*11


def add(x, y):
    return tuple(a+b for a, b in zip(x, y, strict=True))


def multiply(x, y):
    c = [0]*P
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            c[(i+j) % P] += a*b
    return reduce_phi(c)


def power_map(x, unit):
    c = [0]*P
    for i, a in enumerate(x):
        c[(unit*i) % P] += a
    return reduce_phi(c)


def period(orbit, j):
    c = [0]*P
    for t in orbit:
        c[t*j % P] += 1
    return reduce_phi(c)


def period_polynomial(orbits):
    polynomial = [scalar(1)]
    for orbit in orbits:
        root = period(orbit, 1)
        updated = [scalar(0)]*(len(polynomial)+1)
        for i, a in enumerate(polynomial):
            updated[i+1] = add(updated[i+1], a)
            updated[i] = add(updated[i], multiply(tuple(-v for v in root), a))
        polynomial = updated
    assert all(a == scalar(a[0]) for a in polynomial)
    return [a[0] for a in reversed(polynomial)]


def check_mask(orbit, subgroup):
    # 共用横向偏移零；所存整数环元素等于权重的 2|O| 倍。
    scale = 2*len(orbit)
    weights = [add(scalar(scale), period(orbit, j)) for j in range(P)]
    assert weights[0] == scalar(scale+len(orbit)) and weights[0] != weights[1]
    assert all(power_map(w, h) == w for w in weights for h in subgroup)
    spectrum = []
    for s in range(P):
        c = [0]*P
        for j, w in enumerate(weights):
            for i, a in enumerate(w):
                c[(i-s*j) % P] += a
        v = reduce_phi(c)
        assert v == scalar(v[0])
        spectrum.append(v[0])
    assert spectrum[0] == 13*scale
    assert all(spectrum[s] == (13 if s in orbit else 0) for s in range(1, P))
    return [s for s in range(1, P) if spectrum[s]]


def field_row(degree):
    subgroup = sorted({pow(2, degree*i, P) for i in range(12//degree)})
    assert len(subgroup) == 12//degree and P-1 in subgroup
    orbits = sorted({tuple(sorted(s*h % P for h in subgroup)) for s in range(1, P)})
    assert len(orbits) == degree
    minimal = period_polynomial(orbits)
    eta = period(subgroup, 1)
    stabilizer = [h for h in range(1, P) if power_map(eta, h) == eta]
    assert stabilizer == subgroup
    masks = []
    for orbit in orbits:
        support = check_mask(orbit, subgroup)
        masks.append(sum(1 << (s-1) for s in support))
    counts = Counter(bits.bit_count() for bits in range(1 << 12)
                     if all(bits & mask for mask in masks))
    assert min(counts) == degree and counts[degree] == len(subgroup)**degree
    assert sum(counts.values()) == (2**len(subgroup)-1)**degree
    return {"degree": degree, "orbits": orbits, "period_minpoly_descending": minimal,
            "sufficient_sets": sum(counts.values()), "minimum": min(counts),
            "minimal_size_sets": counts[degree], "omission_witnesses": len(masks)}


def main():
    if not __debug__:
        raise RuntimeError("请启用精确算术断言")
    for degree in (1, 2, 3, 6):
        print("FIELD", json.dumps(field_row(degree), separators=(",", ":")))


if __name__ == "__main__":
    main()
