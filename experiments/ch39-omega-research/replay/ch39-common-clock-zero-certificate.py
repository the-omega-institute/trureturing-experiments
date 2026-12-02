"""Validate the thirty certificate rows and rank the admissible clock detunings."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
KERNEL = run_path(str(HERE / "ch39-common-clock-height-two-billion.py"))
require, integer = KERNEL["require"], KERNEL["integer"]
WINDOWS, D = KERNEL["WINDOWS"], KERNEL["D"]


def evaluate(case):
    ctx.prec, ctx.threads = 192, 1
    v, q = KERNEL["clocks"]()
    k, n, j, windows = case
    tau = arb(1) / 1024
    require(KERNEL["admitted"](k, q, tau) == (j, windows), f"mismatched wall data at {k}")
    gamma = acb.zeta_zero(n).imag
    require(0 < gamma < KERNEL["HEIGHT"], f"ordinate above cap at {n}")
    entries = []
    for ix, coverage in windows:
        lo, hi = (arb(bound) / D for bound in WINDOWS[ix])
        if coverage == "partial":
            wall_lo = k - (j + tau) / q
            wall_hi = k - (j - tau) / q
            require(lo < wall_lo or lo > wall_lo, f"ambiguous left endpoint {k}")
            require(hi < wall_hi or hi > wall_hi, f"ambiguous right endpoint {k}")
            lo, hi = max(lo, wall_lo), min(hi, wall_hi)
        require(lo < hi, "empty window")
        down = (k-hi)/gamma - v
        up = (k-lo)/gamma - v
        if up < 0:
            direction, threshold, endpoint = "slower", -up, lo
        else:
            require(down > 0, f"original clock hits window at zero {n}")
            direction, threshold, endpoint = "faster", down, hi
        # The least dyadic denominator for this (k,n,window) may lie beyond the search cap
        # in speed; we only use witnesses for globally selected contacts below the cap.
        for b in range(151):
            num = integer((((k-hi)/gamma) * (1<<b)).ceil())
            maximum = integer((((k-lo)/gamma) * (1<<b)).floor())
            if num <= maximum:
                speed = arb(num)/(1<<b)
                phase = k-speed*gamma
                require(lo < phase < hi and abs(q*speed*gamma-j) < tau, f"dyadic witness {n}")
                break
        else:
            raise ValueError("insufficient dyadic depth")
        entries.append(dict(direction=direction,winding=k,ordinal=n,wall_integer=j,window=ix,
                            detuning=threshold.str(38), ordinate=gamma.str(32),
                            first_clock_distance=abs(q*(k-endpoint)-j).str(32),
                            dyadic_speed=[num,b]))
    return entries


def aggregate(rows,jobs=4):
    ctx.prec, ctx.threads = 192, 1
    v, q = KERNEL["clocks"]()
    height = KERNEL["HEIGHT"]
    cap = arb(2)**-48
    last = integer(((v+cap)*height+arb(6790273)/D).floor())
    require(len(rows)==30 and all(row["part"]==i for i,row in enumerate(rows,1)), "incomplete parts")
    seen = set()
    for i,row in enumerate(rows,1):
        a,b = 1+(i-1)*last//30,i*last//30
        require(row["bounds"]==[a,b] and len(row["trace"])==64, f"bounds or trace at {i}")
        for k,n,j,windows in row["cases"]:
            require(a <= k <= b and (k,n) not in seen, f"out-of-range or duplicate pair {k,n}")
            seen.add((k,n))
    cases = [case for row in rows for case in row["cases"]]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        candidates = [entry for batch in pool.map(evaluate,cases) for entry in batch]
    result = {}
    for direction in ("slower","faster"):
        entries = [x for x in candidates if x["direction"]==direction]
        values = [(arb(x["detuning"]),x) for x in entries]
        best, contact = min(values, key=lambda pair: pair[0].mid())
        require(0 < best < cap and all(best < other for other,x in values if x is not contact),
                f"unresolved minimum for {direction}")
        result[direction] = contact
    return dict(height=height,positive_zeros=integer(arb(height).zeta_nzeros()),last_winding=last,
                retained_windings=sum(r["retained"] for r in rows),
                nonfull_windings=sum(r["nonfull_windings"] for r in rows),
                outer_candidate_pairs=len(cases),first_contacts=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=Path(__file__).with_suffix(".json"))
    parser.add_argument("--replay",type=int, choices=range(1,31),help="also repeat one winding scan")
    parser.add_argument("--jobs",type=int,default=4)
    args=parser.parse_args()
    certificate=json.loads(args.certificate.read_bytes())
    rows=certificate["segments"]
    if args.replay:
        require(KERNEL["scan"](args.replay)==rows[args.replay-1],"winding scan differs")
    result=aggregate(rows,args.jobs)
    require(result==certificate["first_hit_audit"],"first-contact certificate differs")
    repeat_run=run_path(str(HERE/"ch39-common-clock-repeatability.py"))["repeatability"]
    second=repeat_run([item for row in rows for item in row["cases"]],arb(2)**-48)
    require(second==certificate["repeatability"],"cross-ordinal gap differs")
    print(json.dumps({"first_contacts":result["first_contacts"],"repeatability":second},indent=2))
