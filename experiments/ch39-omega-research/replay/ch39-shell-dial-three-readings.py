"""在耦合刻度零点与单位均未知时辨别三十二对有限网格。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb

window = run_path(str(Path(__file__).with_name("ch39-shell-coupling-window.py")))


def local_derivative(controls, tmax, error):
    t = arb(0).union(tmax)
    values = controls
    while len(values) > 1:
        values = [(1-t)*a+t*b for a, b in zip(values, values[1:])]
    return values[0]+arb(0, error.upper())


def verify():
    options = [[g for n in range(len(classes)+1) for g in combinations(classes, n)]
               for classes in ((632, 804), (632, 724, 804))]
    data = {(d, g, z): window["samples"](d, g, z) for d, classes in zip((37257, 78597), options)
            for g in classes for z in (35, 41, 43)}
    transform = window["control_matrix"]()
    error = window["derivative_error"]()
    positions, roots41, roots43 = [], [], []
    for small, large in product(*options):
        readings = {}
        for z in (41, 43):
            values = [a-b-c+d for a, b, c, d in zip(data[78597, large, z], data[37257, small, z],
                                                     data[78597, large, 35], data[37257, small, 35])]
            controls = window["derivative_controls"](values, transform)
            lo = min(v.lower() for v in controls)-error
            hi = max(v.upper() for v in controls)+error
            if z == 41:
                assert hi < 0 and values[0] > 0 > values[-1]
            else:
                assert lo > 0 and values[0] < 0 < values[-1]
            rough = -values[0]/lo.union(hi)
            root = -values[0]/local_derivative(controls, 100*rough.upper(), error)
            readings[z] = values[0], controls, root
        a, left_controls, left = readings[41]
        b, right_controls, right = readings[43]
        assert left < right
        tmax = 100*right.upper()
        first = local_derivative(left_controls, tmax, error)
        second = local_derivative(right_controls, tmax, error)
        crossing = (a-b)/(second-first)
        assert left < crossing < right
        positions.append((crossing-left)/(right-left))
        roots41.append(left)
        roots43.append(right)
    for values, lower in ((roots41, "1.10e-12"), (roots43, "7.08e-11"), (positions, ".000165")):
        ordered = sorted(values, key=lambda x:float(x.mid()))
        gaps = [b-a for a, b in zip(ordered, ordered[1:])]
        assert len(values) == 32 and all(g > arb(lower) for g in gaps)
        print("三十二个值的最小严格分隔下界", min(g.lower() for g in gaps).str(12))
    assert all(arb(".323") < k < arb(".491") for k in positions)
    tolerance = arb(1)/25000
    assert 2*tolerance/(1-2*tolerance) < arb(".000165")/2
    print("共同仿射刻度下的第三点位置", min(v.lower() for v in positions).str(10),
          max(v.upper() for v in positions).str(10))
    return dict(zip(product(*options), positions))


if __name__ == "__main__":
    import sys
    table = verify()
    if "--table" in sys.argv:
        for (small, large), mark in table.items():
            print(small, large, mark.lower().str(12), mark.upper().str(12))
