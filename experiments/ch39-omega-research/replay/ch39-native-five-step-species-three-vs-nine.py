"""五步 Wilson 符号、周期磁链及秩三应力的有限整数／有理数复算。"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ALGEBRA = "ch39-three-family-cartan-native-metric-discriminant.py"
CERTIFICATES = {
    ALGEBRA:
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-simplex-overlap.py":
        "3eee21bb706020b70fd88d6e5079308efa8a270f4be9b9501462361b378d786c",
    "ch39-smooth-flux-index.py":
        "370ba9b27d26e017a5c1df4c9b812b1a5afc6d582aad19562195d7b15db501bd",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.py":
        "38f6deaebdba50b1f97ca6560451c2c1471fae59a3fb7e5deb582203bf956467",
}
PAIRS = tuple(combinations(range(4), 2))
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))


def phase_diagram(determinant):
    # 余弦及质量用 (有理部分, sqrt(5) 的有理系数) 表示。
    real = {0: (1, 0), 5: (Q(1, 2), 0), 6: (-Q(1, 4), Q(1, 4)),
            12: (-Q(1, 4), -Q(1, 4)), 15: (-1, 0)}
    phases = {}
    for minority in range(3):
        factor = 5 - 2 * minority
        for major in range(30):
            if (factor * major - 15 * minority) % 30:
                continue
            minor = (15 - major) % 30
            assert major != minor
            a, b = real[min(major, 30 - major)]
            for slots in combinations(range(5), minority):
                theta = tuple(minor if j in slots else major for j in range(5))
                assert sum(theta) % 30 == 0 and theta not in phases
                signs = tuple(-1 if j in slots else 1 for j in range(5))
                jacobian = tuple(tuple(signs[4] + (signs[i] if i == j else 0)
                                       for j in range(4)) for i in range(4))
                assert determinant(jacobian) == (-1)**minority * factor
                phases[theta] = ((5 - factor*a, -factor*b), (-1)**minority)
    critical = ((0, 0), (Q(25, 4), -Q(5, 4)), (Q(7, 2), 0), (4, 0), (8, 0),
                (Q(25, 4), Q(5, 4)))
    counts = Counter(phases.values())
    assert [counts[(mass, sign)] for mass, sign in zip(critical, (1, 1, -1, 1, -1, 1))] == [
        1, 2, 10, 10, 5, 2]
    assert sum(counts.values()) == 30
    # 精确隔离质量次序及书中质量的位置。
    lo, hi = Q(2236, 1000), Q(2237, 1000)
    assert lo*lo < 5 < hi*hi
    enclosures = [sorted((a+b*lo, a+b*hi)) for a, b in critical]
    assert all(left[1] < right[0] for left, right in zip(enclosures, enclosures[1:]))
    assert enclosures[1][1] < Q(139, 40) < enclosures[2][0]
    degree = [0]
    for mass in critical:
        degree.append(degree[-1] - counts[mass, 1] + counts[mass, -1])
    assert degree == [0, -1, -3, 7, -3, 2, 0]
    assert [theta for theta in phases if all(13*p % 30 == 0 for p in theta)] == [(0,)*5]
    print("Wilson 临界锥数 1,2,10,10,5,2，顺次开窗南极度数", degree)


def scale(number, vector):
    return tuple(number*x for x in vector)


def add(left, right):
    return tuple(x+y for x, y in zip(left, right))


def flux_and_stress(algebra):
    apply, index = algebra["apply"], algebra["index"]
    metric = tuple(tuple(int(i == j) - Q(1, 5) for j in range(4)) for i in range(4))
    inverse = algebra["inverse"](metric)
    star = algebra["rational_star"](metric)
    assert algebra["determinant"](metric) == Q(1, 5)
    assert algebra["multiply"](star, star) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6))
    hodge_norm = algebra["exterior_square"](inverse)
    assert hodge_norm == algebra["multiply"](algebra["WEDGE"], star)
    assert all(hodge_norm[i][i] == 3 for i in range(6))

    u = (1, 0, 0, 0, 0, 0)
    v = apply(star, u)
    assert v == (0, 1, -1, 1, -1, 3)
    forms = (u, v, scale(-1, add(u, v)))
    assert tuple(map(index, forms)) == (0, 0, 3)
    z = (1, 0, 0, 1, 0, 1)
    sz = apply(star, z)
    mixed = (z, add(sz, scale(-2, z)), add(z, scale(-1, sz)))
    assert tuple(map(index, mixed)) == (1, -1, 1)

    def total_stress(lines, weights):
        tensors = [sum(algebra["stress"](metric, inverse, line), ()) for line in lines]
        return tuple(sum(weight*x for weight, x in zip(weights, entries)) for entries in zip(*tensors))

    assert any(total_stress(forms, (1, 1, 1)))
    assert not any(total_stress(forms, (99, 19, 1)))
    assert any(total_stress(mixed, (1, 1, 1)))
    assert not any(total_stress(mixed, (5, 1, 1)))
    assert tuple(map(sum, zip(*mixed))) == (0,)*6
    assert {(a, b) for a, b in product(range(5), repeat=2) if not (a*a+a*b+b*b)%5} == {(0, 0)}
    for indices in product(range(-3, 4), repeat=3):
        a, b, c = indices
        assert algebra["partition_data"](indices)[-1] == 16*((a-b)**2+(a-b)*(b-c)+(b-c)**2)

    coordinates = tuple(algebra["apply"](algebra["skew"](
        tuple(int(k == i) for k in range(6))), (1,)*4) for i in range(6))
    assert all(hodge_norm[i][j] == int(i == j) + sum(a*b for a, b in
               zip(coordinates[i], coordinates[j])) for i, j in product(range(6), repeat=2))
    assert all(sum(x*x for x in add(coordinates[i], scale(sign, coordinates[j]))) >= 2
               for i, j in combinations(range(6), 2) for sign in (-1, 1))

    nulls = (((0, 0, 1, 0), (0, 0, 0, 1)), ((1, -1, 0, 0), (3, 0, 1, 1)))
    zero, x_unit, y_unit = (0, 0, 0, 0), (1, 0, -3, 0), (0, 0, 1, 0)
    eta_coefficients = ((y_unit, (0, 0, 0, 1)), (x_unit, y_unit))
    assert all(algebra["apply"](coeffs, n) == axis
               for coeffs, periods in zip(eta_coefficients, nulls)
               for n, axis in zip(periods, ((1, 0), (0, 1))))
    bare = tuple(tuple(algebra["null_cycle_phase"](f, zero, n)[0] for n in ns)
                 for f, ns in zip(forms, nulls))
    assert bare == ((0, 0), (0, Q(3, 2)))
    print("003 指标 (0,0,3)。加权混合见证通量", mixed, "指标 (1,-1,1)。")
    return forms


def check_finite_links(forms, determinant, skew):
    side = 13
    order = side**2
    sites = list(product(range(side), repeat=4))
    forward = [[tuple((x[i]+step[i]) % side for i in range(4)) for x in sites] for step in STEPS]
    addresses = {x: k for k, x in enumerate(sites)}
    target = [[addresses[y] for y in axis] for axis in forward]
    for form, expected_rank in zip(forms, (2, 2, 4)):
        entries = dict(zip(PAIRS, form))
        # 链周数的非平坦部分乘 N^2 后为整数。平坦项在每个坐标步加常数。
        link = [
            [-sum(entries[a, i]*x[a] for a in range(i))
             + side*(x[i] == side-1)*sum(entries[i, b]*x[b] for b in range(i+1, 4))
             for x in sites] for i in range(4)
        ]
        for i, j in PAIRS:
            for k in range(len(sites)):
                ki, kj = target[i][k], target[j][k]
                assert target[i][kj] == target[j][ki]
                loop = link[i][k]+link[j][ki]-link[i][kj]-link[j][k]
                assert (loop + entries[i, j]) % order == 0
        for k, x in enumerate(sites):
            end, phase = k, 0
            for i in range(4):
                phase += link[i][end]
                end = target[i][end]
            assert sites[end] == tuple((q+1) % side for q in x)
            # 比较同端点的正对角直线。接缝统一作用于两个路径的终点。
            winding = tuple(int(q == side-1) for q in x)
            seam = side*sum(z*winding[i]*sites[end][j] for (i, j), z in entries.items())
            straight = seam - sum(z*(x[i]+Q(1, 2)) for (i, j), z in entries.items())
            assert (phase - straight + Q(sum(form), 2)) % order == 0
        det = determinant(skew(form))
        assert (det, expected_rank) in {(0, 2), (9, 4)}
        assert any(q % side for q in form)
        if expected_rank == 4:
            assert det % side and order**2 == len(sites)
    assert tuple(sum(form) for form in forms) == (1, 3, -4)
    minimum = isqrt(3*2**29 - 1)+1
    assert minimum == 40133
    assert Q(3, minimum**2) <= Q(1, 2**29) < Q(3, (minimum-1)**2)
    print("13^4 格六类含接缝方格与第五步修正复算通过。最大 3/169，光滑边长门槛", minimum)


def main():
    for name, expected in CERTIFICATES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    algebra = run_path(str(HERE / ALGEBRA))
    phase_diagram(algebra["determinant"])
    forms = flux_and_stress(algebra)
    check_finite_links(forms, algebra["determinant"], algebra["skew"])


if __name__ == "__main__":
    main()
