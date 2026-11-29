"""同一参考谱上的前五个质量矩及只改变质量和的正裸模数。"""
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
from runpy import run_path

from flint import arb

root = Path(__file__).resolve().parent
cycle = run_path(str(root / "ch39-clock-cycle-matter.py"))
source = run_path(str(root / "ch39-rational-resolvent-moment.py"))
six = cycle["six"]
seed = range(1,6)
base_coeff = [sum(prod(choice) for choice in combinations(seed, k)) for k in range(6)]


def positive_masses(shift):
    # 五个正根只改变一次幂和。编号按参考值 1 至 5 固定。
    coeff = [sum(base_coeff[k-j]*shift**j/factorial(j) for j in range(k+1)) for k in range(6)]
    def value(z):
        out = arb(1)
        for k in range(1,6):
            out = out*z + (-1)**k*coeff[k]
        return out
    for i in seed:
        sign = (-1)**(5-i)
        assert sign*value(i-arb(1)/4) < 0 < sign*value(i+arb(1)/4)
    powers = []
    for k in range(1,6):
        p = sum((-1)**(j-1)*coeff[j]*powers[k-j-1] for j in range(1,k))
        powers.append(p + (-1)**(k-1)*k*coeff[k])
    for k, power in enumerate(powers, 1):
        target = sum(i**k for i in seed) + (shift if k == 1 else 0)
        assert (power-target).contains(0) and abs(power-target) < arb("1e-180")
    return powers


def verify():
    cycle["native"]["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    grids = small+large
    landings = {}
    for g in grids:
        n, rings = cycle["charged_cycles"](*g)
        landings[g] = n + sum(len(edges) for edges,_ in rings)
    dimension = sum(landings.values()) + len(seed)
    assert dimension == 50633
    clocks = {h:cycle["clock"](h) for h in range(35,52)}
    errors, intervals = {}, []
    for g in grids:
        unit, _ = cycle["moments_at_grid"](g, clocks, tower_dimension=dimension)
        old = [v/unit for v in six["spectrum"](g[0],35,g[1])]
        reference = source["readouts"](old)
        for h in range(36,52):
            new = [v/unit for v in six["spectrum"](g[0],h,g[1])]
            actual, calculated = source["readouts"](new)
            x = calculated - reference[1]
            shift = dimension*x/10**6
            powers = positive_masses(shift)
            intervals.append(abs(shift))
            readout = (powers[0]-sum(seed))*10**6/dimension
            errors[g,h] = (unit,readout - (actual-reference[0]))
            for j in (1,2,3):
                assert (sum(v**j for v in new)-sum(v**j for v in old)).contains(0)
    assert max(intervals) < arb("0.00487")
    print("归一五裸模质量和的最大偏移",max(intervals).str(12))
    for heights, cap in ((range(36,44),"1.257e-12"), (range(44,52),"1.171e-12")):
        spread = max(abs(errors[b,h][0]*(errors[a,h][1]-errors[b,h][1])).upper()
                     for (a,b),h in product(product(small,large),heights))
        assert spread < arb(cap)
        print("共同参考与五矩，目标零点、第一矩最大误差", heights, spread.str(12))


if __name__ == "__main__":
    verify()
