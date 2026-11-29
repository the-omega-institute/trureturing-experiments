"""十九站极点 Higgs 与三射线轻费米子的单个同站顶角。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


local = run_path(str(Path(__file__).with_name("ch39-unmarked-site-chord-response.py")))
native = local["native"]
shell = native["shell"]
SECTORS = ((1,4,True), (1,-2,False), (-3,-6,False), (-3,0,True))


def higgs_profile(height):
    lap = shell["laplacian"](3, height)
    pole = 14
    other = [j for j in range(19) if j != pole]
    block = native["submatrix"](lap, other, other)
    rhs = native["submatrix"](lap, other, [pole])
    solution = -block.solve(rhs)
    profile = [acb(1) for _ in range(19)]
    for j, site in enumerate(other):
        profile[site] = solution[j, 0]
    length = sum((abs(v)**2 for v in profile), arb(0)).sqrt()
    return [v/length for v in profile]


def bounds(height):
    h = higgs_profile(height)
    light = {q:local["light_basis"](height, q)[1] for q in (1,4,-2,-3,-6,0)}
    ratios, distances = [], []
    observed = (arb("0.00000615")/arb("0.8616"), arb("0.0000135")/arb("0.01401"))
    for k,(left, right, conjugate) in enumerate(SECTORS):
        field = [v.conjugate() for v in h] if conjugate else h
        values = [abs(sum(light[left][s,j].conjugate()*field[s]*light[right][s,j]
                          for s in range(19))) for j in range(3)]
        small = min(v.lower() for v in values)
        large = max(v.upper() for v in values)
        ratios.append((small/large).lower())
        if k < len(observed):
            r = observed[k]
            distances.append(((small-r*large)/(1+r)).lower())
    return ratios + distances


def verify():
    ctx.prec = 192
    for index in native["ZEROS"]:
        center = acb.zeta_zero(index).imag
        parts = 48
        radius = arb(1)/(200*parts)
        windows = [bounds(center+(2*j+1-parts)*radius + arb(0,radius)) for j in range(parts)]
        floor = [min(values) for values in zip(*windows)]
        assert all(v > arb("0.63") for v in floor[:4])
        assert floor[4] > arb("0.119") and floor[5] > arb("0.121")
        print(index, *(v.str(7) for v in floor), flush=True)


if __name__ == "__main__":
    verify()
