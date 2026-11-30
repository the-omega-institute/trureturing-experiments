"""用无根的正方形边界和一个内部正例，排除全部单一整数壳钟谐波判据。"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

square = run_path(str(Path(__file__).with_name("ch39-actual-clock-square-roots.py")))


def strip(task):
    ctx.prec = 384
    axis, sign, part = task
    model, reference = square["geometry"](acb.zeta_zero(35).imag)
    pending = [(part, 16)]
    counts = {}
    while pending:
        index, count = pending.pop()
        r = arb(1)/(2*count)
        middle = -arb(1)/2 + (2*index+1)*r
        angles = (arb(sign)/2, middle) if axis == 0 else (middle, arb(sign)/2)
        phases = {k:acb(0,t).exp() for k,t in zip(square["keys"],angles)}
        try:
            tables = square["tables_for"](model, reference, phases, r)
            _, roots = square["decade"]["classify"](tables, None)
            assert roots == 0
        except AssertionError:
            if count >= 256:
                raise
            pending.extend(((2*index,2*count),(2*index+1,2*count)))
            continue
        counts[count] = counts.get(count,0)+1
    assert sum(n*(256//count) for count,n in counts.items()) == 16
    return counts


def verify(workers):
    ctx.prec = 384
    center = acb.zeta_zero(10594).imag
    model, ref = square["geometry"](acb.zeta_zero(35).imag)
    phases = model["phases"](center)
    assert all(abs(z.arg()) < arb(".49") for z in phases.values())
    logs = square["charged"]["phase_spectra"](model, phases)
    tables = [a+12*b for a,b in zip(ref,logs)]
    box = square["decade"]["branches"]["root_box"](tables,"-.4434405338","28.772807513",117)
    assert arb("-.45") < box[0] < arb("-.4") and arb("1e15") < 1000*box[1].exp() < arb("1e16")
    assert square["decade"]["classify"](tables,box)[1] > 0
    tasks = list(product((0,1),(-1,1),range(16)))
    histogram = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for group in pool.map(strip,tasks):
            for count,n in group.items():
                histogram[count] = histogram.get(count,0)+n
    assert sum(n*(256//count) for count,n in histogram.items()) == 4*256
    print("四边的全部无根覆盖（每边均分数、使用的小格数）",sorted(histogram.items()), flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    verify(parser.parse_args().workers)
