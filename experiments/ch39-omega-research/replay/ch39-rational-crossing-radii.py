"""共壳横交弧的等半径障碍与有限有理二分取点。"""

from fractions import Fraction
from math import gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path

geom = run_path(str(Path(__file__).with_name("ch39-rational-arc-intersections.py")))
dot, cross, sites = geom["dot"], geom["cross"], geom["sites"]


def primitive_normal(edge):
    i, j, _ = edge
    n = cross(sites[i], sites[j])
    divisor = gcd(*n)
    return tuple(v//divisor for v in n)


def cayley(point, normal, t):
    tangent = cross(normal, point)
    h = t*t*dot(normal, normal)
    return tuple(((1-h)*p+2*t*v)/(1+h) for p, v in zip(point, tangent))


def smallest_denominator(ratio, last):
    allowed = Fraction(1, 10**6)
    lower, upper = ratio*(1-allowed)**2, ratio*(1+allowed)**2
    for q in range(1, last+1):
        mid = isqrt(ratio.numerator*q*q//ratio.denominator)
        for p in (mid, mid+1):
            if lower < Fraction(p, q)**2 < upper:
                return p, q
    raise AssertionError("未找到指定相对精度的参数比")


def verify():
    cases = {136: (Fraction(49, 4429), 69, 656), 372: (Fraction(3999, 1267), 2823, 1589)}
    seen = set()
    scale = 1
    for point, pair in geom["rational_crossings"]().items():
        first, second = sorted(pair, key=lambda e: e[2])
        one, two = primitive_normal(first), primitive_normal(second)
        ratio = Fraction(dot(one, one), dot(two, two))
        expected, p, q = cases[first[2]]
        assert ratio == expected
        assert (isqrt(ratio.numerator)**2 != ratio.numerator or
                isqrt(ratio.denominator)**2 != ratio.denominator)
        assert smallest_denominator(ratio, q) == (p, q)
        max_radius_sq = max(Fraction(dot(one, one), 2**32),
                            Fraction(dot(two, two)*p*p, 2**32*q*q))
        assert 16*867*max_radius_sq < Fraction(26, 1000) < 544
        assert 2*max_radius_sq < Fraction(373, 10**8)
        scale = lcm(scale, *(x.denominator for x in point))
        for j in range(12):
            t = Fraction(1, 2**(16+j))
            for edge, normal, step in [(first, one, t), (second, two, Fraction(p, q)*t)]:
                for sign in (-1, 1):
                    x = cayley(point, normal, sign*step)
                    assert dot(x, x) == 867 and geom["inside"](edge, x)
                    assert x != point
                    cosine = dot(x, point)/867
                    assert (1-cosine)/(1+cosine) == step**2*dot(normal, normal)
                    scale = lcm(scale, *(v.denominator for v in x))
        seen.add((ratio, p, q))
    assert len(seen) == 2
    print("两类法向平方范数比及百万分之一相对容差下的最小分母见证", sorted(seen))
    print("十二层、十二处交点与全部所造弧点的共同倍率十进制位数", len(str(scale)))


if __name__ == "__main__":
    verify()
