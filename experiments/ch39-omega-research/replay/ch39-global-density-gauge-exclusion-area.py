"""用同一个逆耦合线性组合在整片相位区域排除完整参数窗的规范交点。"""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
tower = run_path(str(ROOT / "ch39-all-phase-light-tower-floor.py"))
square = tower["source"]["square"]
flow = square["equal"]["flow"]
CHARGES = square["charged"]["charges"]
ROW = (115, -333, 218)
COEFF = (-90, 67, 23, 44, -44)
CUTS = (arb(0), arb(1)/2, arb(1), arb(3)/2)
N = 128


def parameters(reference, bands):
    """每一类相位只求一次全窗两圈下界。保留相关的目标谱对数积供最后相加。"""
    pi = flow["pi"]
    assert sum(ROW) == sum(COEFF) == 0 and flow["dot"](ROW, flow["sm"]["BETA"]).contains(0)
    assert all((flow["dot"](ROW, b)-c).contains(0)
               for c, (b, _) in zip(COEFF, flow["species"]))
    base = flow["dot"](ROW, flow["source"]) + sum(c*sum(r) for c, r in zip(COEFF, reference))/(2*pi)
    constants = []
    for cut in CUTS:
        tables = []
        for q, ref in zip(CHARGES, reference):
            row = [((max(a, cut) if i == 0 else a).union(b).log()/2-arb(32).log())
                   for i, (a,b) in enumerate(bands[q])]
            tables.append(ref+12*row)
        lower = []
        for i, j in product(range(4), repeat=2):
            w0 = -arb(9)/20 + arb(i)/80
            w1 = w0 + arb(1)/80
            w = w0.union(w1)
            L = (12+arb(j).union(j+1)/4)*arb(10).log()
            # 67 log|1+5w| + 23 log|1-5w| + 44 log|(1-w)/(1+4w)|
            slope = 335/(1+5*w)-115/(1-5*w)+44*(-1/(1-w)-4/(1+4*w))
            assert slope < 0
            shifts = flow["mass_shifts"](w)
            assert all(max(v.upper() for v in row)+s < 0 for row,s in zip(tables, shifts))
            correction = flow["evolve"]((tables[0], square["charged"]["high"]), w, L, False, 512,
                heavy_span=8, species_light=tables, split_down=True, heavy_projection=ROW,
                reset_light_projection=False)[3]
            lower.append((base+117*flow["log_product"](w1)/(2*pi)+correction).lower())
        constants.append(min(lower))
    return constants


def determinant_grid(fixed, moving, charge, shift):
    # det(A-sI) 的两个 Laurent 次数至多 3。七阶精确插值覆盖所有频率。
    root = [acb(0, 2*arb.pi()*k/7).exp() for k in range(7)]
    base = acb_mat(fixed)
    for i in range(9):
        base[i,i] -= shift
    for i, j, clock, u in moving:
        base[i,i] += 1
        base[j,j] += 1
    values = acb_mat(7,7)
    for i, j in product(range(7), repeat=2):
        matrix = acb_mat(base)
        for a,b,clock,u in moving:
            matrix[a,b] = u*(root[i],root[j])[clock]
            matrix[b,a] = matrix[a,b].conjugate()
        values[i,j] = matrix.det()
    frequencies = tuple(range(-3,4))
    inverse = acb_mat([[root[-a*k%7]/7 for k in range(7)] for a in frequencies])
    coeff = inverse*values*inverse.transpose()
    curvature = sum(abs(coeff[i,j])*(a*a+b*b) for i,a in enumerate(frequencies)
                 for j,b in enumerate(frequencies))
    roots = [acb(0, 2*arb.pi()*k/N).exp() for k in range(N)]
    basis = acb_mat([[roots[a*charge*k%N] for a in frequencies] for k in range(N)])
    grid = basis*coeff*basis.transpose()
    assert all(z.imag.contains(0) for z in grid)
    return grid, (charge**2*curvature/2).upper()


def enclosure(surface, i, j, width):
    grid, curvature = surface
    corners = [grid[a%N,b%N].real for a in (i,i+width) for b in (j,j+width)]
    error = curvature*(arb.pi()*width/N)**2
    return min(x.lower() for x in corners).union(max(x.upper() for x in corners))+arb(0,error.upper())


def verify():
    model, reference = square["geometry"](acb.zeta_zero(35).imag)
    ctx.prec = 160
    bands = tower["rank_bounds"](model)
    constants = parameters(reference, bands)
    surfaces, primaries, losses = {}, {}, {}
    for q in CHARGES:
        fixed, moving = tower["fixed_and_moving"](model, q)
        surfaces[q] = determinant_grid(fixed, moving, q, arb(0))
        for k, cut in enumerate(CUTS[1:], 1):
            shift = arb("1.001")*cut+arb(".00007")
            assert bands[q][1][0] > shift
            if bands[q][0][0] < cut:
                primaries[q,k] = determinant_grid(fixed, moving, q, shift)
        losses[q] = (9*arb("1.001").log()
                     - sum((1-arb(".00007")/a).log() for a,b in bands[q])).upper()
    print("四个首级条件的全窗常数下界", [v.str(12) for v in constants], flush=True)
    def residual(i, j, width):
        k = 0
        for level in range(1, len(CUTS)):
            if all((q,level) not in primaries or enclosure(primaries[q,level],i,j,width)>0
                   for q in CHARGES):
                k = level
        logs = []
        for q in CHARGES:
            det = enclosure(surfaces[q], i, j, width)
            if not det > 0:
                return None
            logs.append(det.log()+(-losses[q]).union(0))
        return constants[k]+3*sum(c*v for c,v in zip(COEFF,logs))/flow["pi"]
    sizes, count, margin = Counter(), 0, arb("1e10")
    stack = [(0,0,N)]
    while stack:
        i, j, width = stack.pop()
        value = residual(i,j,width)
        if value is not None and value > 0:
            sizes[width] += 1
            count += width**2
            margin = min(margin, value.lower())
        elif width > 1:
            half = width//2
            stack.extend((i+u,j+v,half) for u,v in product((0,half), repeat=2))
    fraction = Fraction(count,N**2)
    print("按边长计的互不重叠排除盒数", sorted(sizes.items(), reverse=True))
    print("全窗投影共同严格下界", margin.str(12), "排除面积比例", fraction,
          "规范阳性及联合密度上界", 1-fraction, flush=True)
    assert fraction >= Fraction(5523,8192) and margin > arb(".02992")
    return fraction


if __name__ == "__main__":
    verify()
