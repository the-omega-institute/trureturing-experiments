"""Separate three angular vacua using dyadic input cells and integer-only shell forces."""
from functools import lru_cache
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FORCE = run_path(str(HERE / "ch39-equal-label-finite-readout.py"))
INNER, OUTER = 223000,224100
DEN = 10**14


def window(record,bits):
    shift = record["bits"]-bits
    cells = [[x//(2**shift) for x in pair] for pair in record["cells"]]
    @lru_cache(maxsize=None)
    def force(x):
        return FORCE["force"](x,cells,bits)
    if not force(INNER).hi < 0 < force(OUTER).lo:
        return None
    lo,hi = INNER,OUTER
    while hi-lo>1:
        mid=(hi+lo)//2
        if force(mid).hi < 0:
            lo=mid
        else:
            hi=mid
    left=lo
    lo,hi=left,OUTER
    while hi-lo>1:
        mid=(hi+lo)//2
        if force(mid).lo > 0:
            hi=mid
        else:
            lo=mid
    return dict(ordinal=record["ordinal"], cells=cells, angle_ticks=[left,hi],
                left_numerator_upper=force(left).hi,right_numerator_lower=force(hi).lo)


def separate():
    inputs=json.loads((HERE / "ch39-three-ground-dyadic-cells.json").read_bytes())
    for bits in range(1,min(r["bits"] for r in inputs)+1):
        records=[window(r,bits) for r in inputs]
        if any(r is None for r in records):
            continue
        records.sort(key=lambda r:r["angle_ticks"])
        gaps=[b["angle_ticks"][0]-a["angle_ticks"][1] for a,b in zip(records,records[1:])]
        if min(gaps)>0:
            return dict(bits_per_coordinate=bits,force_denominator=FORCE["S"],ticks_per_turn=DEN,
                        minimum_gap_ticks=min(gaps),angular_boxes=records)
    raise ArithmeticError("no verified dyadic separation")


if __name__ == "__main__":
    print(json.dumps(separate(),indent=2))
