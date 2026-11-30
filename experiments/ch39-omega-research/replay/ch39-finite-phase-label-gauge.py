"""只向物质模型交付两个各 24 位的相位格号，验证每格的所有输入给出同一根数。"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).parent
prime = run_path(str(here / "ch39-prime-only-thousand-gauge.py"))
square = run_path(str(here / "ch39-actual-clock-square-roots.py"))
charged, decade = square["charged"], square["decade"]
bits = 24
size = 1 << bits
expected = {12071, 12207, 12409, 12473, 12546, 12675, 12748, 12813}


def encode(model, t):
    codes = []
    phases = model["phases"](t)
    for key in square["keys"]:
        z = phases[key]
        cell = (size*z.arg()/(2*arb.pi())).floor().unique_fmpz()
        assert cell is not None
        codes.append(int(cell) % size)
    return tuple(codes)


def center_root():
    # 从 -1 取上半圆的连续平方根，得到 2^(bits+1) 次本原单位根。
    z = acb(-1)
    for _ in range(bits):
        z = z.sqrt()
    return z


def cell_levels(model, codes, unit, max_degree):
    phases = {key:unit**(2*code+1) for key,code in zip(square["keys"],codes)}
    center_radius = arb.pi()/size
    max_weight = max((model["rho"]*model["theta"](key)).upper() for key in square["keys"])
    angle = (16*max_weight).sqrt()
    assert 0 < angle < arb.pi()
    edge_bound = angle/angle.sin()
    result = []
    for charge in charged["charges"]:
        eigen = charged["arc"]["light_levels"](model, phases, charge=charge, scan=(0,16))
        shift = max_degree*edge_bound*abs(charge)*center_radius
        bands = [v + arb(0,shift.upper()) for v in eigen]
        assert all(0 < v < 16 for v in bands)
        result.append([v.log()/2-arb(32).log() for v in bands])
    return result


def heavy_gap(model):
    # 整个相位环面上，圆盘不交零。与九个轻站对应的盘在负半轴。
    matrix, _ = square["pencil"](model, dict.fromkeys(square["keys"], acb(1)), 1, arb(20000))
    left = 0
    for i in range(matrix.nrows()):
        radius = sum(abs(matrix[i,j]) for j in range(matrix.nrows()) if i != j)
        center = matrix[i,i].real
        assert abs(center) > radius
        left += int(center < 0)
    assert left == 9


def classify_cells(bounds):
    ctx.prec = 384
    native = charged["equal"]["native"]
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    heavy_gap(model)
    degree = [0]*len(model["V"])
    for i,j,d,_ in model["edges"]:
        if d in square["keys"]:
            degree[i] += 1
            degree[j] += 1
    max_degree = max(degree)
    unit = center_root()
    ref_code = encode(model, prime["bracket"](35))
    reference = cell_levels(model, ref_code, unit, max_degree)
    hits = []
    for index in range(*bounds):
        code = encode(model, prime["bracket"](index))
        levels = cell_levels(model, code, unit, max_degree)
        tables = [r + 12*t for r,t in zip(reference, levels)]
        box = square["root_region"](tables) if index in expected else None
        _, inside = decade["classify"](tables, box)
        assert bool(inside) == (index in expected)
        if inside:
            hits.append((index, code))
    return hits


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    chunks = [(n, n+20) for n in range(12001, 13001, 20)]
    with ProcessPoolExecutor(max_workers=parser.parse_args().workers) as pool:
        hits = [pair for group in pool.map(classify_cells, chunks) for pair in group]
    assert set(i for i,_ in hits) == expected
    print("24 位双角格内处处有唯一根的编号和格号", hits)
