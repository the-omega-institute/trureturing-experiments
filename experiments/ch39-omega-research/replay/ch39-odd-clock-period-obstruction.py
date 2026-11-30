"""排除奇素数阶的角平移周期，从而检验不饱和的双钟整数读数。"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

square = run_path(str(Path(__file__).with_name("ch39-actual-clock-square-roots.py")))
small_primes = (3,5,7,11,13,17,19,23,29,31)


@lru_cache(None)
def inputs():
    ctx.prec = 384
    model, reference = square["geometry"](acb.zeta_zero(35).imag)
    center = model["phases"](acb.zeta_zero(10594).imag)
    return model, reference, center


def stripe(task):
    model, reference, center = inputs()
    axis, tick = task
    radius = arb.pi()/64
    start = [arb.pi()/2, (2*tick+1)*radius]
    if axis:
        start.reverse()
    stack = [(start, radius, 0)]
    cells = []
    while stack:
        offsets, r, depth = stack.pop()
        phases = square["angles_at"](center, *offsets)
        try:
            tables = square["tables_for"](model, reference, phases, r)
            _, inside = square["decade"]["classify"](tables, None)
            assert inside == 0
        except AssertionError:
            if depth == 5:
                raise
            stack.extend(([offsets[0]+i*r/2, offsets[1]+j*r/2], r/2, depth+1)
                         for i,j in product((-1,1),repeat=2))
            continue
        cells.append(depth)
    assert sum(4**(5-n) for n in cells) == 4**5
    return len(cells)


def small_points(p):
    model, reference, center = inputs()
    k = (p+2)//4
    assert abs(4*k-p) == 1
    for i,j in [(k,j) for j in range(p)] + [(0,k)]:
        offsets = [2*arb.pi()*a/p for a in (i,j)]
        phases = square["angles_at"](center, *offsets)
        target = square["charged"]["phase_spectra"](model, phases)
        tables = [a+12*b for a,b in zip(reference,target)]
        _, inside = square["decade"]["classify"](tables, None)
        assert inside == 0
    return p+1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    tasks = list(product((0,1), range(64)))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        cells = list(pool.map(stripe,tasks))
        counts = list(pool.map(small_points,small_primes))
    print("两条无根角带覆盖小格数",sum(cells[:64]),sum(cells[64:]), "小奇素数阶排除点数",sum(counts))
