"""以整数和有理区间复算十三切片正有理权的投影分辨率。"""

from fractions import Fraction
from itertools import product
import json


P = 13
SCALE = 10**15


def cosine_intervals():
    # 六个有理开区间按 2cos(2πd/13) 降序；逐一验证端点异号。
    ticks = (1770912051306419, 1136129493462311, 241073360510646,
             -709209774085072, -1497021496342203, -1941883634852105)
    def polynomial(n):
        x = Fraction(n, SCALE)
        return x**6 + x**5 - 5*x**4 - 4*x**3 + 6*x**2 + 3*x - 1
    assert all(polynomial(n)*polynomial(n+1) < 0 for n in ticks)
    assert all(a > b+1 for a, b in zip(ticks, ticks[1:]))
    return [(n, n+1) for n in ticks]


def norm(weights):
    # 在 Q(ζ) 中精确相乘十二个伽罗瓦共轭。每步用 Φ13 消去十二次项。
    value = [1] + [0]*12
    for k in range(1, P):
        convolution = [0]*P
        for i, a in enumerate(value):
            for j, b in enumerate(weights):
                convolution[(i-7*k*j) % P] += a*b
        value = [c-convolution[-1] for c in convolution]
    assert all(c == 0 for c in value[1:])
    return value[0]


def witness(denominator, pairs, cosines):
    # 在 j 与 -j 放同一整数权，j=0 处补足。常数基线的非零频率为零。
    center = P*denominator-2*sum(pairs)
    weights = (center, *pairs, *reversed(pairs))
    assert sum(weights) == P*denominator and min(weights) >= 1 and len(set(weights)) > 1
    shifts = [v-denominator for v in pairs]
    terms = []
    for d, (lo, hi) in zip(shifts, cosines, strict=True):
        terms.append(sorted((d*lo, d*hi)))
    common = (center-denominator)*SCALE
    left = common+sum(lo for lo, _ in terms)
    right = common+sum(hi for _, hi in terms)
    assert left*right > 0
    lo, hi = sorted((left**2, right**2))
    divisor = denominator**2*SCALE**2
    lower_tick = lo*SCALE//divisor
    upper_tick = -(-hi*SCALE//divisor)
    algebraic_norm = norm([w-denominator for w in weights])
    assert algebraic_norm >= 1 and Fraction(lower_tick, SCALE) > Fraction(1, 13**10*denominator**12)
    return {"M": denominator, "weights": weights, "energy_ticks": [lower_tick, upper_tick],
            "tick_denominator": SCALE, "integer_norm": algebraic_norm}


def pigeonhole(denominator, cosines):
    L = (denominator-1)//12
    points = []
    for b in product(range(L+1), repeat=6):
        lo = sum(i*(l-2*SCALE) for i, (l, _) in zip(b, cosines))
        hi = sum(i*(r-2*SCALE) for i, (_, r) in zip(b, cosines))
        points.append((lo, hi, b))
    points.sort()
    best = None
    for (lo, hi, b), (other_lo, other_hi, c) in zip(points, points[1:]):
        assert hi < other_lo
        gap_bound = other_hi-lo
        if best is None or gap_bound < best[0]:
            best = (gap_bound, tuple(y-x for x, y in zip(b, c)))
    length = Fraction(13*L, (L+1)**6-1)
    assert best and Fraction(best[0], SCALE) <= length
    assert (length/denominator)**2 <= Fraction(169*12**10, denominator**12)
    return witness(denominator, [denominator+x for x in best[1]], cosines)


def algebraic_fourier():
    # 四倍权重是 4+ζ^j+ζ^-j，逐个频率直接对 Φ13 化简。
    spectrum = []
    for k in range(P):
        coefficients = [0]*P
        for j in range(P):
            coefficients[-k*j % P] += 4
            coefficients[(1-k)*j % P] += 1
            coefficients[(-1-k)*j % P] += 1
        reduced = [v-coefficients[-1] for v in coefficients]
        assert not any(reduced[1:])
        spectrum.append(reduced[0])
    assert spectrum[0] == 52 and spectrum[1] == spectrum[-1] == 13 and spectrum[7] == 0
    return spectrum


def main():
    if not __debug__:
        raise RuntimeError("请启用有理区间断言")
    roots = cosine_intervals()
    directions = [min(7*j % P, -7*j % P) for j in range(1, 7)]
    assert sorted(directions) == list(range(1, 7))
    cosines = [roots[d-1] for d in directions]
    rows = [witness(2, (2, 2, 2, 1, 1, 4), cosines)]
    rows.extend(pigeonhole(m, cosines) for m in (13, 25))
    for row in rows:
        print("WITNESS", json.dumps(row, separators=(",", ":")))
    print("ALGEBRAIC_4DFT", json.dumps(algebraic_fourier(), separators=(",", ":")))


if __name__ == "__main__":
    main()
