"""Bound four-window acceptance when the two shell clock signs are separately hidden."""
from bisect import bisect_right
from itertools import accumulate
from pathlib import Path
from runpy import run_path

from flint import arb, arb_series, ctx


def certify(replay_dir):
    native = run_path(str(replay_dir / "ch39-native-three-face-flavor.py"))
    angular, checks = native["angular"], native["checks"]
    up, cp = angular["up"], angular["cp"]
    up_error = angular["up_error"]
    u_max, j_min = angular["up_ceiling"], angular["cp_floor"]
    ctx.prec, ctx.cap = 160,3
    cells, scale = 32768, 10**8
    radius = arb.pi()/(2*cells)
    a,b = arb("1773974.953"),arb("1286583.325")
    a_gate,b_gate = arb("1773948.223"),arb("1286564.812")
    margin = arb("2e-11")

    upper, lower, mean_upper, scores = [],[],[],[]
    for i in range(cells):
        mid = (2*i+1)*radius
        cell = arb_series([mid+arb(0,radius),1],prec=3)
        u,j = up(mid),cp(mid)
        score = arb(1)/2-a*(u-u_max)+b*(j-j_min)
        series = -a*up(cell)+b*cp(cell)
        variation = radius*series[1].abs_upper() + a*up_error
        hi = ((score+variation).upper()*scale).ceil().unique_fmpz()
        lo = ((score-variation).lower()*scale).floor().unique_fmpz()
        avg = score + series[2].abs_upper()*radius**2/3 + a*up_error
        avg_hi = (avg.upper()*scale).ceil().unique_fmpz()
        upper.append(int(hi)+1)
        lower.append(int(lo)-1)
        mean_upper.append(int(avg_hi)+1)
        selected_score = arb(1)/2-a_gate*(u-u_max+margin)+b_gate*(j-j_min-margin)
        scores.append(int((scale*selected_score).floor().unique_fmpz()))

    # Positive part of each upper-bound pair, summed using sorted 1D cells.
    by_upper = sorted(upper)
    prefix = list(accumulate(by_upper,initial=0))
    total = 0
    for hi in upper:
        start = bisect_right(by_upper,-hi)
        total += (cells-start)*hi + prefix[-1]-prefix[start]
    # On rectangles of known positive sign, integrate the score. By symmetry
    # either coordinate contributes the same improvement over the upper rectangle.
    by_lower = sorted(lower)
    for lo,hi,avg in zip(lower,upper,mean_upper,strict=True):
        certain = cells-bisect_right(by_lower,-lo)
        total -= 2*certain*(hi-avg)
    dual = arb(total)/(scale*cells**2)
    assert dual < arb(".00086084490")

    # A cell of |x| and a cell of |y| pass iff their two integer scores sum
    # to a positive value. This is invariant under swapping and negating angles.
    by_score = sorted(scores)
    counts = [cells-bisect_right(by_score,-v) for v in scores]
    area = sum(counts)
    primal = arb(area)/cells**2
    assert primal > arb(".00086072459")
    for name,fun,error,lo,hi,rms in checks:
        integral = arb(0)
        for i,count in enumerate(counts):
            if not count:
                continue
            mid = (2*i+1)*radius
            cell = arb_series([mid+arb(0,radius),1],prec=3)
            integral += count*(fun(mid)+arb(0,fun(cell)[2].abs_upper()*radius**2/3))
        value = integral/area + arb(0,error)
        if rms:
            value = value.sqrt()
        assert arb(lo)<value<arb(hi)
        print(name,value.str(15))
    print("sign-blind acceptance bounds",primal.str(15),dual.str(15))


if __name__ == "__main__":
    certify(Path(__file__).parent)
