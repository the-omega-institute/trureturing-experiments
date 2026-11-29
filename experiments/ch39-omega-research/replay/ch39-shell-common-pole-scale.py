"""用三枚实际零点检验两壳最低可见极点的共同质量倍率。"""

from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

from flint import arb

volume = run_path(str(Path(__file__).with_name("ch39-shell-volume-uniform-pole.py")))
previous = volume["previous"]
heights = tuple(range(35, 44))


def pair_bounds(small, large):
    limits = {}
    for i, j in permutations(heights, 2):
        s, c = small[i]
        b, d = large[j]
        difference = large[i][0]*small[j][0]-s*b
        if difference < 0:
            limits[i, j] = arb(0)
            continue
        assert difference > 0
        linear = s*d+b*c
        limits[i, j] = 2*difference/(linear+(linear**2+4*c*d*difference).sqrt())
    return limits


def verify():
    roots = {}
    for scale, grids in zip((37257, 78597), previous["options"]):
        for far in grids:
            values = {}
            for z in heights:
                gap = previous["model"]["density_spectrum"](arb(0), scale, z, far)[0]
                values[z] = (gap, volume["mass_shift"](gap))
            roots[scale, far] = values
    pairs = [(roots[37257, s], roots[78597, b]) for s, b in product(*previous["options"])]
    limits = [pair_bounds(s, b) for s, b in pairs]

    def limit(panel):
        return min(max(values[i, j] for i, j in permutations(panel, 2)) for values in limits)

    chosen = (38, 41, 43)
    best_two = limit((42, 43))
    assert arb("1.6794e-6") < best_two < arb("1.6795e-6")
    assert all(limit(panel) < best_two for panel in combinations(heights, 2) if panel != (42, 43))
    best_three = limit(chosen)
    assert arb("3.2369e-6") < best_three < arb("3.2370e-6")
    assert arb("3.2369e-6") < limit(heights) < arb("3.2370e-6")
    errors = []
    coupling = arb("3e-6")
    for small, large in pairs:
        lower, upper = [], []
        for z in chosen:
            s, c = small[z]
            b, d = large[z]
            lower.append((b/(s+coupling*c)).log()/2)
            upper.append(((b+coupling*d)/s).log()/2)
        errors.append((max(lower)-min(upper))/2)
    floor = min(value.lower() for value in errors)
    assert floor > arb("1.17e-8")
    print("两枚中最佳组合42、43以及三枚38、41、43的窗口证书临界值", best_two, best_three)
    print("共同耦合上界3e-6时任意质量倍率的三高度最大对数误差下界", floor)


if __name__ == "__main__":
    verify()
