"""以每圈的固定零相位为原点，认证两个实际双钟中心所需的最小共同二进角度精度。"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

square = run_path(str(Path(__file__).with_name("ch39-actual-clock-square-roots.py")))
decade = square["decade"]
keys = square["keys"]
bits = 11


def geometry():
    # 两个相位均在原壳上取值。负辐角只是标准半开格的等价周期代表。
    ctx.prec = 384
    model, reference = square["geometry"](acb.zeta_zero(35).imag)
    centers = {h: model["phases"](acb.zeta_zero(h).imag) for h in (10593, 10594)}
    return model, reference, centers


@lru_cache(None)
def inputs():
    return geometry()


def grid_index(center, depth):
    fraction = 2**depth/(2*arb.pi())
    return tuple(int((center[k].arg()*fraction).floor().unique_fmpz()) for k in keys)


def clock_tile(depth, x, y):
    # 子格使用相对于第 10593 枚所在 11 位格左下角的整数下标。
    tile_width = 2*arb.pi()/2**(bits+depth)
    parent = (-50, -48)
    mid = [(2**depth*i+j+arb(1)/2)*tile_width for i, j in zip(parent, (x, y))]
    return mid, tile_width/2


def window_remainder():
    return arb("-.406").union(arb("-.3999999")), arb("28.09").union(arb("28.41"))


def exclude(tables, w, ell):
    """同一组谱区间上，以两个规范偏差的均值雅可比逐步缩小可能根的坐标。"""
    equal = square["equal"]
    mass = (tables[0], square["charged"]["high"])
    for _ in range(4):
        wm, lm = w.mid(), ell.mid()
        end = equal["taylor"]["end"](mass, wm, lm, species_light=tables, split_down=True)
        f, g = end[0]-end[1], end[2]-end[1]
        (a, c), (b, d) = equal["transverse"]["sensitivity"](
            mass, w, ell, 1024, species_light=tables, split_down=True)
        det = a*d-b*c
        if det.contains(0):
            return False
        new_w = wm-(d*f-b*g)/det
        new_ell = lm-(a*g-c*f)/det
        if not new_w.overlaps(w) or not new_ell.overlaps(ell):
            return True
        w, ell = w.intersection(new_w), ell.intersection(new_ell)
    return False


def check_quadrant(task):
    model, reference, centers = inputs()
    origin = [centers[10593][k].arg() for k in keys]
    pending = [task]
    depths = Counter()
    reused = 0
    while pending:
        level, x, y = pending.pop()
        mid, radius = clock_tile(level, x, y)
        if all(abs(u-v)+radius < arb(".001") for u, v in zip(mid, origin)):
            # 43b75bea 已认证以实际角为中心的闭方盒全窗无根。
            reused += 1
            depths[level] += 1
            continue
        phase = {k: acb(0,u).exp() for k,u in zip(keys,mid)}
        tables = square["tables_for"](model, reference, phase, radius)
        if exclude(tables, *window_remainder()):
            depths[level] += 1
            continue
        assert level < 9, (level, x, y)
        pending.extend((level+1, 2*x+i, 2*y+j) for i,j in product(range(2), repeat=2))
    return depths, reused


def verify(workers):
    model, reference, centers = inputs()
    code_negative = grid_index(centers[10593], bits)
    code_positive = grid_index(centers[10594], bits)
    assert code_negative == (-50, -48) and code_positive == (14, 25)
    step = 2*arb.pi()/2**bits
    # 第 10594 枚的整格严格处在旧的一根方盒里。
    for k, code in zip(keys, code_positive):
        assert abs((code+arb(1)/2)*step-centers[10594][k].arg())+step/2 < arb(".008")
    # 第 10593 枚与已认证的一根点落在同一个十位格中。
    witness = square["angles_at"](centers[10593], arb(".002"), arb(".002"))
    assert grid_index(witness, bits-1) == grid_index(centers[10593], bits-1) == (-25, -24)

    mid, radius = clock_tile(0, 0, 0)
    tables = square["tables_for"](model, reference,
                                 {k: acb(0,v).exp() for k,v in zip(keys,mid)}, radius)
    # classify 只在传入的矩形中停止剖分。此处仅断言所有可能的根落入其中，
    # 其内是否有根，接下来用各个相位子格独立检验。
    w, ell = window_remainder()
    enclosing = (arb("-.405").union(arb("-.39999")), arb("28.1").union(arb("28.4")))
    global_w = decade["flow"]["hull"]("-.45", "-.4")
    assert w.contains(enclosing[0].intersection(global_w)) and ell.contains(enclosing[1])
    excluded, remaining = decade["classify"](tables, enclosing)
    assert excluded > 0 and remaining > 0
    # 各子格检验的参数盒包含上述相交部分，端点留出区间舍入余量。
    quadrants = [(1,i,j) for i,j in product(range(2), repeat=2)]
    if workers == 1:
        results = list(map(check_quadrant, quadrants))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(check_quadrant, quadrants))
    depths = sum((hist for hist,_ in results), Counter())
    max_depth = max(depths)
    assert sum(count*4**(max_depth-level) for level,count in depths.items()) == 4**max_depth
    print("各层完成的相位子格", dict(sorted(depths.items())),
          "其中沿用旧方盒", sum(n for _,n in results))
    print("最小共同位数", bits, "两枚在标准零基角格的编号",
          tuple(i % 2**bits for i in code_negative), code_positive)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    verify(parser.parse_args().workers)
