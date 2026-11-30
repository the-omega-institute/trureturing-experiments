"""在六外站和三内站两个非负质量的全象限检验同一九次源的归一曲率。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

ROOT = Path(__file__).resolve().parent
mass = run_path(str(ROOT / "ch39-native-clock-ward-mass.py"))
ward = mass["ward"]
STRIDE = 181  # 三个高度的分子、分母乘积的 x 次数至多 180。


def bivariate(samples, degree_x, degree_y):
    """按 z^(i+181*j) 存放 x^i y^j 的系数；外推节点复核第二次高度导数。"""
    along_y = [mass["interpolate"](row[:degree_y+1]) for row in samples[:degree_x+1]]
    columns = [mass["interpolate"]([row[j] for row in along_y]) for j in range(degree_y+1)]
    for x, row in enumerate(samples):
        for y, value in enumerate(row):
            check = sum(column(arb(x))*y**j for j, column in enumerate(columns))
            assert check.overlaps(value)
    packed = []
    for column in columns:
        packed.extend(column[i] for i in range(degree_x+1))
        packed.extend([arb(0)]*(STRIDE-degree_x-1))
    return arb_poly(packed)


def charge_response(height, charge, outer, inner):
    kernel, first, second = ward["clock_kernel_and_derivatives"](height, charge)
    scale = kernel.det().real.mid()
    assert scale > 0
    samples = []
    for x in range(7):
        row = []
        for y in range(4):
            shifted = acb_mat(kernel)
            for i in outer:
                shifted[i, i] += x
            for i in inner:
                shifted[i, i] += y
            det = shifted.det()/scale
            green = shifted.inv()
            current = green*first
            slope = current.trace()
            curvature = (green*second-current*current).trace()
            values = (det, det*slope, det*(curvature+slope*slope))
            assert all(v.imag.contains(0) for v in values)
            row.append([v.real for v in values])
        samples.append(row)
    polynomials = []
    for slot, (dx, dy) in enumerate(((6, 3), (5, 2), (5, 2))):
        grid = [[v[slot] for v in row] for row in samples]
        polynomials.append(bivariate(grid, dx, dy))
    det, dt, dtt = polynomials
    return det*dtt-dt**2, det**2


def height_response(index, outer, inner):
    height = acb.zeta_zero(index).imag
    rows = {q: charge_response(height, q, outer, inner) for q in ward["charges"]}
    return mass["weighted_sum"](rows)


def normalized_witness(base, first, second, weights):
    """计算 c0 + c1 K_first/K_base + c2 K_second/K_base 的分子、分母。"""
    (base_num, base_den), (first_num, first_den), (second_num, second_den) = base, first, second
    a, b, c = weights
    denominator = base_num*first_den*second_den
    numerator = ((a*base_num*first_den+b*first_num*base_den)*second_den
                 + c*second_num*base_den*first_den)
    return numerator, denominator


def positive_lower_bound(numerator, denominator):
    assert numerator.degree() == denominator.degree() and denominator[0] > 0
    bounds = []
    for a, b in zip(numerator.coeffs(), denominator.coeffs()):
        if b.is_zero():
            assert a.is_zero()
            continue
        assert b > 0
        bounds.append((a/b).lower())
    result = min(bounds)
    assert result > 0
    return result, len(bounds)


def verify():
    ctx.prec = 448
    shell = ward["shell"]
    outer = {i for i, p in enumerate(shell["sites"]) if sorted(p) == [1, 5, 29]}
    inner = {i for i, p in enumerate(shell["sites"]) if sorted(p) == [13, 13, 23]}
    clock_edges = [(i, j) for i, j, d, _ in shell["edges"] if d in (724, 804)]
    assert len(outer) == 6 and len(inner) == 3 and len(clock_edges) == 12
    assert all({i, j} & outer and {i, j} & inner for i, j in clock_edges)
    base, anchor, target, holdout = [height_response(n, outer, inner) for n in (36, 3539, 5457, 6447)]
    assert base[0][0] > 0 and all(c.is_zero() or c > 0 for c in base[0].coeffs())
    speeds = ward["returns"]["expected_ratios"]
    rate, check_rate = [arb(speeds[n][1], arb(".000001"))**2 for n in (5457, 6447)]
    fit = normalized_witness(base, anchor, target, (3, -2, -rate))
    check = normalized_witness(base, target, holdout, (arb(1)/3, -4*rate/3, check_rate))
    lower, count = positive_lower_bound(*fit)
    holdout_lower, check_count = positive_lower_bound(*check)
    assert lower > arb(".0568245") and holdout_lower > arb(".14621")
    print("两组质量全象限的分离量下界与有系数的单项式数", lower.str(12), count)
    print("6447 独立分离量下界与有系数的单项式数", holdout_lower.str(12), check_count)


if __name__ == "__main__":
    verify()
