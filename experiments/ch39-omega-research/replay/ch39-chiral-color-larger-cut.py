"""用整数向外舍入遍历手征色型，约束占极小比例的高端分布。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

native = run_path(str(Path(__file__).with_name("ch39-chiral-boundary-color-choice.py")))


def verify():
    ctx.prec = 192
    cap = 1024
    scores, _ = native["charge_scores"](cap)
    ticks = 2**40
    cells = {}
    for k in range(1-cap,cap):
        cells[k] = 2*scores[abs(1+k)] + scores[abs(4+k)] + scores[abs(2-k)]
    reference = 2*cells[-1]+cells[2]
    lower = int((ticks*reference.lower()).floor().unique_fmpz())
    upper = {k:int((ticks*c.upper()).ceil().unique_fmpz()) for k,c in cells.items()}
    best, row = 0, None
    count = 0
    for x in range(1-cap,1):
        for y in range(max(x,1-cap-x),-x//2+1):
            z = -x-y
            if (x,y,z) == (-1,-1,2):
                continue
            value = upper[x]+upper[y]+upper[z]
            if value > best:
                best, row = value, (x,y,z)
            count += 1
    print("色权绝对值界、非基准型数目、最小严格落后界、对应谱型",cap-1,count,arb(lower-best)/ticks,row)
    assert count == 524287 and row == (-1,0,1)
    assert lower-best > arb(".42499963")*ticks
    assert 2*(36+24*(3*cap**2//2+6)) == 75497832


if __name__ == "__main__":
    verify()
