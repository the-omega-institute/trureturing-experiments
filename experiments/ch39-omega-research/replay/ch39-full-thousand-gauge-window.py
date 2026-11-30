"""逐编号认证 10001 至 11000 的整个高能参数窗，用完整分母核对两种预选。"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from runpy import run_path

from flint import acb, ctx


def classify_range(bounds):
    start, stop, mode = bounds
    height = run_path(str(Path(__file__).with_name("ch39-first-prime-height-correction.py")))
    decade = height["decade"]
    ctx.prec = 192
    charged = decade["charged"]
    model = charged["equal"]["shell"]()[0]
    reference = charged["spectra"](model, 35)
    estimates = {
        "actual": lambda n: acb.zeta_zero(n).imag,
        "smooth": height["control"]["smooth"],
        "corrected": lambda n: height["corrected"](n, height["leading"]),
    }
    results = []
    for index in range(start, stop):
        phases = model["phases"](estimates[mode](index))
        target = charged["phase_spectra"](model, phases)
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


def census(workers, comparisons):
    tasks = [(i, i+20, mode) for start, mode in comparisons
             for i in range(start, start+1000, 20)]
    groups = {key: [] for key in comparisons}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, group in enumerate(pool.map(classify_range, tasks)):
            groups[comparisons[i//50]].extend(group)
    return groups


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--comparison", action="store_true", help="按预登记同时比较两种高度估计")
    args = parser.parse_args()
    baseline = [10262, 10396, 10459, 10594, 10657, 10792]
    if args.comparison:
        pairs = [(10001, "smooth"), (10001, "corrected"), (11001, "actual"),
                 (11001, "smooth"), (11001, "corrected")]
        groups = census(args.workers, pairs)
        groups[10001, "actual"] = baseline
        for start in (10001, 11001):
            actual = set(groups[start, "actual"])
            print(start, "实际高度的全部交点编号", sorted(actual))
            for mode in ("smooth", "corrected"):
                predicted = set(groups[start, mode])
                print(start, mode, "命中", sorted(actual & predicted), "漏判",
                      sorted(actual - predicted), "误报", sorted(predicted - actual), flush=True)
    else:
        hits = census(args.workers, [(10001, "actual")])[10001, "actual"]
        assert hits == baseline
        print(len(hits), "个有唯一高能根的编号", hits, flush=True)
