"""三条带钟辐边的手征谱、荷一读数与全高度规范交点。"""
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

directory = Path(__file__).parent
chiral = run_path(str(directory / "ch39-three-ray-chiral-boundary.py"))
area = run_path(str(directory / "ch39-voronoi-cell-mass.py"))
geo, model = chiral["geo"], chiral["model"]
ctx.prec = 256
sites = geo["sites"]
pole = sites.index((17, 17, 17))
boundary = tuple(chiral["boundary_sites"]())
edges = list(area["voronoi"]["conductances"](17, sites))
mass = [19 * fraction for fraction, _ in area["shares_and_degrees"](17, sites)]
native = {(i, j): z for i, j, _, z in geo["edges"]}
radius = geo["theta"](804) / geo["theta"](12)
stiffness = chiral["arc"]["first_arc"]()
charges = model["charges"]
towers = [(q, boundary) for q in charges] + [(3, (pole,))]


def bare(i, j):
    return native[i, j] if i < j else native[j, i].conjugate()


def path_ratio(path):
    value = acb(1)
    for i, j in zip(path, path[1:]):
        value *= bare(i, j)
    return value / bare(path[0], path[-1])


# 其余两条校正由循环置换生成。反序取共轭。
rotation = [sites.index((y, z, x)) for x, y, z in sites]
correction = path_ratio((0, 9, pole, 8)) / path_ratio((0, 9, 10, 7))
adjust = {}
a, b = 9, 10
for _ in range(3):
    adjust[a, b] = correction
    adjust[b, a] = correction.conjugate()
    a, b = rotation[a], rotation[b]


def laplacian(charge, z):
    """z 是有向辐边已取荷幂后的相位，可以独立置为 +1 或 -1。"""
    matrix = acb_mat(len(sites), len(sites))
    for i, j, weight in edges:
        phase = (bare(i, j) * adjust.get((i, j), 1)) ** charge
        if i == pole and j in boundary:
            phase *= z
        if j == pole and i in boundary:
            phase *= z.conjugate()
        matrix[i, i] += weight / mass[i]
        matrix[j, j] += weight / mass[j]
        matrix[i, j] = -phase * weight / (mass[i] * mass[j]).sqrt()
        matrix[j, i] = matrix[i, j].conjugate()
    return matrix


def squared(charge, z, deleted):
    full = laplacian(charge, z)
    keep = [i for i in range(len(sites)) if i not in deleted]
    rectangle = acb_mat([[full[i, j] for j in range(len(sites))] for i in keep])
    return rectangle * rectangle.conjugate().transpose()


def ordered(matrix):
    balls = matrix.eig(multiple=True)
    assert all(x.imag.contains(0) for x in balls)
    # 上下端分别排序，重根及相交区间都保留各自重数。
    lower = sorted(x.real.lower() for x in balls)
    upper = sorted(x.real.upper() for x in balls)
    return [a.union(b) for a, b in zip(lower, upper, strict=True)]


def moment(matrix):
    return sum(abs(matrix[i, j]) ** 2
               for i in range(matrix.nrows()) for j in range(matrix.ncols()))


def between(x, low, high):
    assert arb(low) < x < arb(high), (x, low, high)


@cache
def grid_spectrum(q, deleted, k, divisions):
    # cos(pi*k/divisions) 的两个原像同谱。
    k %= 2 * divisions
    k = min(k, 2 * divisions - k)
    z = acb(0, arb.pi() * k / divisions).exp()
    levels = ordered(squared(q, z, deleted))
    assert all(x > 0 for x in levels)
    return levels


def all_phases(neutral, divisions):
    mz, beta = model["mz"], model["beta"]
    minlog = (arb("1e9") / mz).log()
    slope = (beta[0] - beta[1]) / (2 * arb.pi())
    result = []
    assert all(divisions % q == 0 for q in charges)
    for k in range(divisions):
        lower, upper = {0: neutral}, {0: neutral}
        for q, deleted in towers:
            left = grid_spectrum(q, deleted, q * k, divisions)
            right = grid_spectrum(q, deleted, q * (k + 1), divisions)
            key = "H" if deleted == (pole,) else q
            lower[key] = [min(a.lower(), b.lower()) for a, b in zip(left, right, strict=True)]
            upper[key] = [max(a.upper(), b.upper()) for a, b in zip(left, right, strict=True)]
        # 各物质塔的有限阈值随质量递减，在三个截距中的系数均非正。矢量塔固定。
        rows = []
        for limit in (lower, upper):
            higgs = limit.pop("H")
            rows.append(model["intercept"](limit, radius, stiffness, minlog, color_inverse=arb(0),
                                           fermion_weight=2, higgs_levels=higgs))
            if limit is lower:
                # 在逐模质量下界上调用已有的导数界。
                chiral["arc"]["readout"](limit, radius, stiffness, fermion_weight=2,
                                         higgs_levels=higgs, min_mu="1e9")
        y, w, c = [lo.union(hi) for lo, hi in zip(*rows, strict=True)]
        logscale = (y - w) / slope
        strength = -218 / (115*y - 333*w + 218*c)
        scale = mz * logscale.exp()
        assert scale > arb("1e9") and y - beta[0] * logscale / (2*arb.pi()) > 0
        result.append((strength, scale))
    return [(min(x.lower() for x in seq), max(x.upper() for x in seq))
            for seq in zip(*result, strict=True)]


def verify():
    neutral = ordered(laplacian(0, acb(1)))
    assert len(edges) == 42 and neutral[0].contains(0) and neutral[1] > 0
    neutral = neutral[1:]
    swap = [sites.index((y, x, z)) for x, y, z in sites]
    assert swap[pole] == pole and set(swap[i] for i in boundary) == set(boundary)
    mirror_phase = acb(3, 4) / 5
    m = laplacian(1, mirror_phase)
    reflected = laplacian(1, mirror_phase.conjugate())
    assert all(m[i,j].conjugate().overlaps(reflected[swap[i],swap[j]])
               for i in range(19) for j in range(19))
    neighbors = [set() for _ in sites]
    for i, j, _ in edges:
        neighbors[i].add(j)
        neighbors[j].add(i)
    assert {i for i, row in enumerate(neighbors) if len(row) == 9} == {pole}
    assert {i for i, row in enumerate(neighbors) if len(row) == 4} == set(boundary)
    triangles = [(b, k) for b in boundary for k in neighbors[b] & neighbors[pole]
                 if len(neighbors[k]) == 5]
    assert len(triangles) == 6

    def triangle_sum(matrix):
        return sum(matrix[pole, b] * matrix[b, k] * matrix[k, pole] for b, k in triangles)

    calibration = triangle_sum(laplacian(1, acb(1)))
    assert calibration.imag.contains(0)
    between(calibration.real, "-.48157926", "-.48157924")
    assert (triangle_sum(m) / calibration).overlaps(mirror_phase)
    print("按度定向的六个三角形在零相位的输运和", calibration.real.str(18))
    hp = moment(squared(1, acb(1), boundary))
    hm = moment(squared(1, acb(-1), boundary))
    mean, amplitude = (hp + hm) / 2, (hp - hm) / 2
    between(mean, "4147.91054443", "4147.91054445")
    between(amplitude, "-4.54091552", "-4.54091549")
    print("荷一谱矩常数与余弦系数", mean.str(18), amplitude.str(18))
    # 逐系数直接核验非端点上的插值，包含偶数荷与独立的 Higgs 边界。
    for q, deleted in towers:
        left = squared(q, acb(1), deleted).charpoly()
        right = squared(q, acb(-1), deleted).charpoly()
        z = mirror_phase ** q
        interior = squared(q, z, deleted).charpoly()
        for a, b, c in zip(left, right, interior, strict=True):
            assert ((a+b + z.real*(a-b))/2).overlaps(c)
    windows = {11430: (".10036044", ".10036046", "3.66284e10", "3.66286e10"),
               11431: (".10034568", ".10034570", "3.66595e10", "3.66598e10"),
               11432: (".10033892", ".10033894", "3.66817e10", "3.66820e10")}
    for n, (a, b, c, d) in windows.items():
        phase = geo["phases"](acb.zeta_zero(n).imag)
        r = phase[804] / phase[724]
        assert (triangle_sum(laplacian(1, r)) / calibration).overlaps(r)
        direct = moment(squared(1, r, boundary))
        assert (mean + amplitude*r.real).overlaps(direct)
        levels = {q: ordered(squared(q, r ** q, boundary)) for q in charges}
        higgs = ordered(squared(3, r ** 3, (pole,)))
        levels[0] = neutral
        inverse, scale, common = chiral["arc"]["readout"](
            levels, radius, stiffness, fermion_weight=2, higgs_levels=higgs, min_mu="1e9")
        assert common > 0
        between(1/inverse, a, b)
        between(scale, c, d)
        print(n, (1/inverse).str(12), scale.str(12))
    strength, scale = all_phases(neutral, 24)
    print("全部相位的强耦合及电弱交点能标界", strength, scale)
    assert strength[0] > arb(".10007") and strength[1] < arb(".10096")
    assert scale[0] > arb("3.558e10") and scale[1] < arb("3.803e10")


if __name__ == "__main__":
    verify()
