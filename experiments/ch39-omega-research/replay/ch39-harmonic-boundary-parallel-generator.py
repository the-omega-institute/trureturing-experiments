"""用三射线轻核的图坐标构造仅支撑在原边上的精确平行输运。"""
from pathlib import Path
from runpy import run_path

from flint import arb, acb_mat, acb, ctx

model = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))
shell = model["shell"]
interior, boundary = model["INTERIOR"], model["BOUNDARY"]
submatrix = model["submatrix"]


def adj(matrix):
    return matrix.conjugate().transpose()


def identity(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def blocks(charge, height):
    lap = shell["laplacian"](charge, height)
    geo, soft = shell["geo"], shell["soft"]
    clocks = geo["phases"].__globals__
    rates = {724: clocks["a"], 804: clocks["b"]}
    rate_lap = acb_mat(19, 19)
    tuned = {tuple(sorted((soft["pole"], k))) for k in soft["star"]["orbit"]}
    offset = soft["point"]["study"]["offset"]
    dw = (arb(46)/25)*arb(2)**-20*height/(height**2+offset)**2
    for i, j, length, _ in geo["edges"]:
        if tuple(sorted((i, j))) in tuned:
            rate_lap[i,i] += dw
            rate_lap[j,j] += dw
            rate_lap[i,j] -= dw
            rate_lap[j,i] -= dw
        elif soft["pole"] not in (i,j) and length in rates:
            entry = acb(0, charge*rates[length])*lap[i,j]
            rate_lap[i,j] = entry
            rate_lap[j,i] = entry.conjugate()
    internal = submatrix(lap, interior, interior)
    field = -internal.solve(submatrix(lap, interior, boundary))
    derivative = -internal.solve(submatrix(rate_lap, interior, interior)*field
                                 + submatrix(rate_lap, interior, boundary))
    metric = identity(3) + adj(field)*field
    s = metric.solve(adj(field)*derivative)
    hoppings = derivative - field*s
    triangle = adj(s) - s
    return field, derivative, s, hoppings, triangle


def verify():
    ctx.prec = 160
    edges = {frozenset((i,j)) for i,j,_,_ in shell["geo"]["edges"]}
    spokes = {frozenset((i,j)) for i in interior for j in boundary}
    triangle_edges = {frozenset((i,j)) for i in boundary for j in boundary if i != j}
    assert len(spokes) == 48 and len(triangle_edges) == 3 and spokes | triangle_edges <= edges
    lo = acb.zeta_zero(2346312).imag - arb(1)/200
    hi = acb.zeta_zero(2346344).imag + arb(1)/200
    coarse_rate = arb("11.2")/3*(1+arb(48)/9).sqrt()
    assert 3*coarse_rate*(hi-lo) < 455
    for n in [2346312, 2346328, 2346344]:
        for q in (-9, 4, 5):
            f, derivative, s, u, b = blocks(q, acb.zeta_zero(n).imag)
            checks = (u-(derivative-f*s), b-adj(u)*f+s, adj(f)*u-s, b+adj(b))
            for matrix in checks:
                assert all(0 in z and z.abs_upper() < arb("1e-38") for z in matrix.entries())
    steps = 2048
    width = (hi-lo)/steps
    integral = arb(0)
    for j in range(steps):
        height = (lo + j*width).union(lo + (j+1)*width)
        color_bounds = []
        for charge in (-9, 4, 5):
            _, _, _, u, b = blocks(charge, height)
            spoke_norm = sum(z.abs_upper()**2 for z in u.entries()).sqrt()
            edge_norm = sum(b[i,k].abs_upper()**2 for i in range(3) for k in range(3) if i != k).sqrt()
            color_bounds.append((spoke_norm+edge_norm).upper())
        integral += width*max(color_bounds)
    assert integral < arb("48.30")
    print("48 条内外边和 3 条边界边足以精确平行输运，整带跨站作用上界", integral.upper().str(12))


if __name__ == "__main__":
    verify()
