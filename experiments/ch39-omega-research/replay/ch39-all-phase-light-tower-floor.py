"""五种荷在整个双相位环面上的九层连续弧谱界，按能量升序。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT / "ch39-finite-phase-label-gauge.py"))
GRID = 64


def fixed_and_moving(model, charge):
    fixed = acb_mat(9, 9)
    moving = []
    for i, j, d, u in model["edges"]:
        if j >= 9:
            continue
        if d in (724, 804):
            assert i < 6 <= j
            moving.append((i, j, int(d == 804), -u**charge))
        else:
            fixed[i, i] += 1
            fixed[j, j] += 1
            fixed[i, j] = -u**charge
            fixed[j, i] = fixed[i, j].conjugate()
    return fixed, moving


def ordered_eigenvalues(matrix):
    levels = matrix.eig(multiple=True)
    assert len(levels) == 9 and all(z.is_finite() and z.imag.contains(0) for z in levels)
    # 端点分别按序，允许重根以及相交的本征值包围。
    lower = sorted(z.real.lower() for z in levels)
    upper = sorted(z.real.upper() for z in levels)
    return [a.union(b) for a, b in zip(lower, upper)]


def charge_bounds(model, charge, roots):
    fixed, moving = fixed_and_moving(model, charge)
    n_outer = max(sum(i == r for i, j, clk, v in moving) for r in range(6))
    n_inner = max(sum(j == r for i, j, clk, v in moving) for r in range(6, 9))
    assert (n_outer, n_inner) == (2, 4)
    schur_loss, speed = arb("0.00007"), arb("1.001")
    fixed_levels = ordered_eigenvalues(fixed)
    fixed_floor = [(f-schur_loss)/speed for f in fixed_levels]
    assert fixed_floor[0] > 0
    base = acb_mat(fixed)
    for i, j, clk, v in moving:
        base[i, i] += 1
        base[j, j] += 1
    low, high = [arb(20)]*9, [arb(0)]*9
    for x, y in product(roots, repeat=2):
        matrix = acb_mat(base)
        for i, j, clk, v in moving:
            matrix[i, j] = v*(x, y)[clk]
            matrix[j, i] = matrix[i, j].conjugate()
        for k, level in enumerate(ordered_eigenvalues(matrix)):
            low[k] = min(low[k], level.lower())
            high[k] = max(high[k], level.upper())
    half_width = arb.pi()/len(roots)
    factor = arb(n_outer*n_inner).sqrt()
    motion = factor*2*(half_width/2).sin()
    curvature = factor*half_width**2/2
    lower = [max(f.lower(), ((v-motion-schur_loss)/speed).lower())
             for f, v in zip(fixed_floor, low)]
    lower[0] = max(lower[0], ((low[0]-curvature-schur_loss)/speed).lower())
    upper = [min(arb(13), (v+motion).upper()) for v in high]
    upper[-1] = min(upper[-1], (high[-1]+curvature).upper())
    assert all(0 < a < b <= 13 for a, b in zip(lower, upper))
    return fixed_floor, list(zip(lower, upper))


def rank_bounds(model):
    """返回 {荷: [(严格能量下界, 严格能量上界), ...]}，顺序从第一层到第九层。"""
    edges = model["edges"]
    assert len(edges) == 135 and all(i < j for i, j, d, u in edges)
    assert len({(i, j) for i, j, d, u in edges}) == len(edges)
    assert len(model["sites"]) == 19
    mixed = sum(i < 9 <= j for i, j, d, u in edges)
    assert mixed == 66
    heavy = min(model["V"][9:])
    assert heavy > 959990 and mixed/(heavy-16) < arb("0.00007")
    degree = [sum(k in (i, j) for i, j, d, u in edges) for k in range(19)]
    light_degree = [sum(k in (i, j) and j < 9 for i, j, d, u in edges) for k in range(9)]
    assert all(model["V"][k]+degree[k] == light_degree[k] for k in range(9))
    shape = [1]*6+[2]*3
    for k in range(9):
        nearby = sum(shape[j if k == i else i] for i, j, d, u in edges if k in (i,j) and j < 9)
        assert light_degree[k]*shape[k]+nearby <= 13*shape[k]
    wmax = max((model["rho"]*model["theta"](d)).upper() for i, j, d, u in edges)
    assert max(degree)*wmax < arb(".001") and 16*wmax < 1
    assert 20000*wmax < arb.pi()**2
    source["heavy_gap"](model)
    roots = [acb(0, 2*arb.pi()*k/GRID).exp() for k in range(GRID)]
    result = {}
    for q in source["charged"]["charges"]:
        fixed, bands = charge_bounds(model, q, roots)
        print("荷", q, "删边能量下界，单位 1e-6",
              [int((v.lower()*10**6).floor().unique_fmpz()) for v in fixed])
        print("整环面上下界，单位 1e-4",
              [(int((a*10000).floor().unique_fmpz()), int((b*10000).ceil().unique_fmpz()))
               for a, b in bands], flush=True)
        result[q] = bands
    return result


def verify():
    native = source["charged"]["equal"]["native"]
    ctx.prec = 256
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    ctx.prec = 160
    return rank_bounds(model)


if __name__ == "__main__":
    verify()
