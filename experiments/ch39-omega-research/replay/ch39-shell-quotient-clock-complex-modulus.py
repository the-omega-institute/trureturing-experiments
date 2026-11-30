"""精确复算两钟商度量、整二次型和两只原弧钟的二次域。Python 3.10+ 标准库。"""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path


CLOCKS = (724, 804)
SHELL_SOURCE = Path(__file__).with_name("ch39-true-arc-hodge-period-rank.py")
FORMS = {
    "1": (1496, 637, 1496),
    "d": (2094740859603569596653, 272964037157167390102, 2311123051982021077493),
    "1/d": (18811220830, 17117903231, 17791094540),
}
DISCRIMINANTS = {
    "1": -8546295,
    "d": -19290306188652636911297431689689303618153312,
    "1/d": -1045666221771508833439,
}


def grounded_solution(laplacian, source):
    """最后一个节点接地，消去正定主子阵。"""
    n = len(source) - 1
    rows = [laplacian[i][:n] + [source[i]] for i in range(n)]
    for col in range(n):
        pivot = rows[col][col]
        assert pivot > 0
        rows[col] = [entry / pivot for entry in rows[col]]
        for i, row in enumerate(rows):
            if i != col:
                factor = row[col]
                rows[i] = [a - factor * b for a, b in zip(row, rows[col])]
    solution = [row[-1] for row in rows] + [Q(0)]
    assert [sum(a * b for a, b in zip(row, solution)) for row in laplacian] == source
    return solution


def laplacian(vertex_count, edges):
    matrix = [[Q(0)] * vertex_count for _ in range(vertex_count)]
    for i, j, conductance in edges:
        matrix[i][i] += conductance
        matrix[j][j] += conductance
        matrix[i][j] -= conductance
        matrix[j][i] -= conductance
    return matrix


def orbit_graph(sites, edges):
    orbits = [tuple(sorted(p)) for p in sites]
    orbit_ids = {p: i for i, p in enumerate(dict.fromkeys(orbits))}
    labels = [orbit_ids[p] for p in orbits]
    assert len(orbit_ids) == 5
    indices = {p: i for i, p in enumerate(sites)}
    for clock in CLOCKS:
        clock_edges = {edge for edge, d in edges.items() if d == clock}
        i, j = min(clock_edges)
        assert (labels[i], labels[j]) == (0, 1)
        # 钟边作为带方向的站对恰为一个 S3 轨道。
        rotated = {
            (indices[tuple(sites[i][k] for k in perm)], indices[tuple(sites[j][k] for k in perm)])
            for perm in permutations(range(3))
        }
        assert rotated == clock_edges and len(rotated) == 6

    ordinary = Counter()
    for (i, j), d in edges.items():
        a, b = sorted((labels[i], labels[j]))
        if a != b and d not in CLOCKS:
            ordinary[a, b, d] += 1
    assert ordinary[0, 1, 244] == 6
    pole = orbit_ids[17, 17, 17]
    assert ordinary[0, pole, 544] == 6 and ordinary[1, pole, 68] == 3
    return ordinary


def effective_resistance(ordinary, resistance):
    conductances = [(a, b, count / resistance(d)) for (a, b, d), count in ordinary.items()]
    source = [Q(1), Q(-1), Q(0), Q(0), Q(0)]
    potential = grounded_solution(laplacian(5, conductances), source)
    return potential[0] - potential[1]


def full_clock_metric(sites, edges, resistance):
    """独立从 19 站接地拉普拉斯投影两组钟余链，求 H、CᵀH 的逆。"""
    conductances = [(i, j, 1 / resistance(d)) for (i, j), d in edges.items()]
    matrix = laplacian(len(sites), conductances)
    columns = []
    for clock in CLOCKS:
        source = [Q(0)] * len(sites)
        for (i, j), d in edges.items():
            if d == clock:
                source[i] -= 1 / resistance(d)
                source[j] += 1 / resistance(d)
        potential = grounded_solution(matrix, source)
        divergence = [Q(0)] * len(sites)
        period = {d: Q(0) for d in CLOCKS}
        for (i, j), d in edges.items():
            flow = (int(d == clock) - (potential[j] - potential[i])) / resistance(d)
            divergence[i] -= flow
            divergence[j] += flow
            if d in period:
                period[d] += flow
        assert not any(divergence)
        columns.append([period[d] for d in CLOCKS])
    (aa, ab), (ba, bb) = columns
    assert ab == ba
    det = aa * bb - ab * ba
    assert aa > 0 and det > 0
    return bb / det, -ab / det, aa / det


def primitive_form(g11, g12, g22):
    coefficients = (g11, 2 * g12, g22)
    scale = lcm(*(x.denominator for x in coefficients))
    integers = [int(scale * x) for x in coefficients]
    divisor = gcd(*integers)
    return tuple(x // divisor for x in integers)


def valuation(n, p):
    n = abs(n)
    assert n > 0
    power = 0
    while n % p == 0:
        n //= p
        power += 1
    return power


def arc_rotors():
    for clock, square_factor, field in ((724, 14, 2534), (804, 2, 14874)):
        cosine = 1 - Q(clock, 1734)
        p, q = cosine.numerator, cosine.denominator
        assert q * q - p * p == square_factor ** 2 * field
        assert gcd(p, q) == 1 and (2 * cosine).denominator > 1
        assert all(field % (k * k) != 0 for k in range(2, isqrt(field) + 1))
        print(f"弧钟 {clock}: exp(iθ)=({p}+{square_factor}√(-{field}))/{q}")


def verify():
    shell_graph = run_path(str(SHELL_SOURCE))["shell_graph"]
    sites, edges = shell_graph()
    assert (len(sites), len(edges)) == (19, 135)
    ordinary = orbit_graph(sites, edges)
    for name, resistance in (("1", lambda d: Q(1)), ("d", Q), ("1/d", lambda d: Q(1, d))):
        t = effective_resistance(ordinary, resistance)
        gram = (t + resistance(724) / 6, t, t + resistance(804) / 6)
        assert gram == full_clock_metric(sites, edges, resistance)
        a, b, c = primitive_form(*gram)
        disc = b * b - 4 * a * c
        assert t > 0 and (a, b, c) == FORMS[name] and disc == DISCRIMINANTS[name]
        print(f"边阻 {name}: t={t}, [A,B,C]={[a,b,c]}, D={disc}")
    parities = [(valuation(d, 2) % 2, valuation(d, 3) % 2) for d in DISCRIMINANTS.values()]
    assert parities == [(0, 1), (1, 0), (0, 0)]
    arc_rotors()
    j = Q(1728 * 4 * (-1) ** 3, 4 * (-1) ** 3 + 27)
    assert j == Q(-6912, 23)
    print("各判别式的 (v₂,v₃) 奇偶", parities, "显式椭圆曲线 j =", j)


if __name__ == "__main__":
    verify()
