"""逐编号认证 10001 至 11000 的整个高能参数窗，用完整分母核对两种预选。"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from runpy import run_path

from flint import ctx


def classify_range(bounds):
    decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))
    ctx.prec = 192
    charged = decade["charged"]
    model = charged["equal"]["shell"]()[0]
    reference = charged["spectra"](model, 35)
    results = []
    for index in range(*bounds):
        target = charged["spectra"](model, index)
        tables = [a + 12*b for a, b in zip(reference, target)]
        roots = []

        def certify_small(levels, w, ell):
            box = decade["branches"]["root_box"](levels, w.mid().str(16, radius=False), ell.mid().str(16, radius=False), 117)
            assert box[0].contains(w) and box[1].contains(ell)
            roots.append(box)
            return box

        _, covered = decade["classify"](tables, None, certify_small=certify_small)
        assert bool(covered) == bool(roots) and len(roots) <= 1
        if roots:
            results.append(index)
    return results


def all_hits(workers):
    chunks = [(start, start + 20) for start in range(10001, 11001, 20)]
    if workers == 1:
        return [h for bounds in chunks for h in classify_range(bounds)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return [h for group in pool.map(classify_range, chunks) for h in group]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    hits = all_hits(parser.parse_args().workers)
    print(len(hits), "个有唯一高能根的编号", hits, flush=True)
