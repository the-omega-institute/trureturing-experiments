"""Certify joint top-input constraints for two ground states of the prime-label trace."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SLICES = 30
Y_DEN = 300000
GAP_DEN = 10**10
ORDINALS = (4677296508, 5172506638)


def bounds(value, denominator):
    scaled = value * denominator
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def certify(arguments):
    index, sources = arguments
    records = json.loads((HERE / "ch39-equal-prime-thermal-crossings.json").read_bytes())[:2]
    if tuple(r["ordinal"] for r in records) != ORDINALS:
        raise ValueError("unexpected source ordinals")
    model = run_path(str(sources / "ch39-fixed-mass-split-wilson-crossings.py"))
    with redirect_stdout(sys.stderr):
        make = model["setup"]()
    ctx.prec, ctx.threads = 160, 1
    ticks = [257190 + 86 * (index - 1), 257190 + 86 * index]
    y = arb(ticks[0]).union(arb(ticks[1])) / Y_DEN
    lo, mid, hi = map(arb, ("26.6240", "26.6246", "26.6252"))
    observations = []
    for record in records:
        a, b = record["angle_ticks"]
        theta = arb(a).union(arb(b)) * 10**9 / record["ticks_per_turn"]
        flow = make(theta, "top")
        flow.initial_top = 2 * y.log()
        # Each step verifies P' < 0, including steps outside the root bracket.
        first, center, last, _ = flow.evolve((lo, mid, hi, arb(27)))
        if not first[3] > 0 > last[3]:
            raise ArithmeticError("P root bracket")
        _, _, speed = flow.tube(lo, hi - lo, first)
        tail = arb(0, flow.tail)
        dp, dr = (speed[j] + tail for j in (3, 4))
        if not dp < 0:
            raise ArithmeticError("P slope")
        slope = dr / dp
        residual = -center[4] + center[3] * slope
        if not abs(slope) < arb(1) / 2:
            raise ArithmeticError("spread minimizer inside root bracket")
        if not first[3] > abs(residual) or not -last[3] > abs(residual):
            raise ArithmeticError("spread minimizer outside root bracket")
        observations.append(dict(ordinal=record["ordinal"], d12_ticks=bounds(residual, GAP_DEN),
                                 slope_abs_upper_millionths=bounds(abs(slope), 10**6)[1]))
    return dict(part=index, top_ticks=ticks, observations=observations)


def report(rows):
    possible = {n: [] for n in ORDINALS}
    lower, upper = [], []
    for row in rows:
        lower_bounds, upper_bounds = [], []
        for obs in row["observations"]:
            a, b = obs["d12_ticks"]
            if a <= 0 <= b:
                possible[obs["ordinal"]].append(row["part"])
            lower_bounds.append(max(a, -b, 0))
            upper_bounds.append(max(-a, b))
        lower.append(max(lower_bounds))
        upper.append(max(upper_bounds))
    return dict(top_denominator=Y_DEN, residual_denominator=GAP_DEN, horizon=[0, 27],
                possible_exact_cells={str(n): cells for n, cells in possible.items()},
                minimax_ticks=[min(lower), min(upper)],
                witness_cell=rows[upper.index(min(upper))]["part"], rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=HERE)
    parser.add_argument("--part", type=int, choices=range(1, SLICES + 1))
    parser.add_argument("--jobs", type=int, default=1)
    opts = parser.parse_args()
    if opts.part:
        output = certify((opts.part, opts.sources))
    else:
        tasks = [(i, opts.sources) for i in range(1, SLICES + 1)]
        with ProcessPoolExecutor(max_workers=opts.jobs) as pool:
            output = report(list(pool.map(certify, tasks)))
    print(json.dumps(output, indent=2))
