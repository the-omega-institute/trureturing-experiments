"""Minimum change between two admissible common scales at distinct positive zero ordinals."""

import argparse
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def allowed_intervals(cases, cap):
    kernel = run_path(str(Path(__file__).with_name("ch39-common-clock-height-two-billion.py")))
    v, q = kernel["clocks"]()
    tau = arb(1)/1024
    for k, n, j, windows in cases:
        gamma = acb.zeta_zero(n).imag
        for ix, cover in windows:
            a, b = [arb(x)/kernel["D"] for x in kernel["WINDOWS"][ix]]
            if cover == "partial":
                a, b = max(a,k-(j+tau)/q), min(b,k-(j-tau)/q)
            lower, upper = (k-b)/gamma - v, (k-a)/gamma - v
            if upper < -cap or lower > cap:
                continue
            require(upper > -cap and lower < cap and lower < upper, "unresolved cap endpoint")
            yield (max(lower,-cap),min(upper,cap),k,n,ix)


def repeatability(cases, cap):
    ctx.prec, ctx.threads = 192, 1
    intervals = sorted(allowed_intervals(cases,cap),key=lambda item:item[0].mid())
    # At each pair explicitly certify ordering. A shared point at two ordinals gives zero gap.
    min_gap = None
    closest = None
    runner_up = cap*4
    for i, left in enumerate(intervals):
        for right in intervals[i+1:]:
            if left[3] == right[3]:
                continue
            gap = right[0]-left[1]
            require(gap > 0, f"overlap or indeterminate gap for {left[3]},{right[3]}")
            if min_gap is None or gap < min_gap:
                if min_gap is not None:
                    runner_up = min_gap
                min_gap, closest = gap, (left,right)
            else:
                require(gap > min_gap, "ambiguous minimum")
                if gap < runner_up:
                    runner_up=gap
    require(min_gap is not None and min_gap < runner_up, "no strictly ordered first gap")
    left,right=closest
    return {"intervals":len(intervals),"distinct_ordinals":len({x[3] for x in intervals}),
            "gap":min_gap.str(27),"lower_interval_upper_endpoint":left[1].str(27),
            "higher_interval_lower_endpoint":right[0].str(27),
            "lower_k_n_window":list(left[2:]),"higher_k_n_window":list(right[2:])}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--directory",type=Path,help="directory containing thirty completed winding segments")
    group.add_argument("--million",action="store_true",help="recompute the smaller published height case")
    args=parser.parse_args()
    if args.million:
        small=run_path(str(Path(__file__).with_name("ch39-wilson-clock-stability.py")))
        result=small["certify"](True)
        kernel=run_path(str(Path(__file__).with_name("ch39-common-clock-height-two-billion.py")))
        q=kernel["clocks"]()[1]
        cases=[]
        for k,n in result["candidate_windings_and_ordinals"]:
            j, windows=kernel["admitted"](k,q,arb(1)/1024)
            require(len(windows)==4, "missing million-height window")
            cases.append([k,n,j,windows])
        cap=arb(2)**-28
    else:
        cases=[c for i in range(1,31) for c in json.loads((args.directory/f"part-{i:02}.json").read_bytes())["cases"]]
        cap=arb(2)**-48
    print(json.dumps(repeatability(cases,cap),indent=2))
