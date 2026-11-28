"""Separate fitted strong couplings while each spectrum chooses its own scale."""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

difference = run_path(str(Path(__file__).with_name("ch39-gauge-difference-flow.py")))
joint, fixed, ladder = (difference[k] for k in ("joint", "fixed", "ladder"))
sm, two, seed = (difference[k] for k in ("sm", "two", "seed"))
order = (58214, 12886, 13699, 12336, 12207, 28325, 11661,
         19872, 13291, 22027, 95478, 48067, 11934, 12610)


def hull(intervals):
    iterator = iter(intervals)
    result = next(iterator)
    for item in iterator:
        result = result.union(item)
    return result


def scale_and_velocity(table, initial):
    cap = arb("29.140")
    assert all(row[0] < cap or row[0] > cap for row in table)
    segments = fixed["gauge_segments"](cap, [r for r in table if r[0] < cap], 4096)
    schedule = ((b, B) for _, b, B, steps in segments for _ in range(steps))
    sensitivity = [arb(i == 2) for i in range(6)]
    candidates, velocities = [], []
    pi = arb.pi()

    def observe(t, step, g, y):
        nonlocal sensitivity
        b, B = next(schedule)
        jac = seed["jacobian"](B, g, y)
        V, sensitivity = seed["variation_step"](jac, step, sensitivity)
        if t+step < arb("28.940"):
            return
        times = t.union(t+step)
        if all((1/g[i]-1/g[1]).contains(0) for i in (0, 2)):
            candidates.append(times)
        U = [-b[i]/(2*pi) - sum(B[i][j]*g[j] for j in range(3))/(8*pi**2)
             + sum(sm["D"][i][j]*y[j] for j in range(3))/(32*pi**3) for i in range(3)]
        velocities.append((times, U[0]-U[1], U[2]-U[1], V[0]-V[1], V[2]-V[1]))

    two["flow"](initial, segments, sm["D"], sm["C"], record=observe)
    assert next(schedule, None) is None and candidates
    return hull(candidates), velocities


def input_gap(n, m, tables, windows, initial):
    reference_window = windows[n][0]
    span = reference_window.union(windows[m][0])
    velocities = windows[m][1]
    along_time = [(ft, gt) for times, ft, gt, _, _ in velocities if times.overlaps(span)]
    assert all(ft > 0 for ft, _ in along_time)
    slope = hull(gt/ft for ft, gt in along_time)
    response = hull(gv-slope*fv for times, _, _, fv, gv in velocities if times.overlaps(reference_window))
    assert response > 0
    residuals = []
    difference["bound_at_crossing"]((tables[n], tables[m]), initial,
                                    lambda f, g: residuals.append(g-slope*f))
    return hull(residuals)/(response*initial[2]**2)


def verify():
    ctx.prec = 192
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    start = (arb("2.435e18")/724**2/model["mz"]).log()
    indices = (*ladder["FIT"], *ladder["hold"]["HOLD"])
    assert set(indices) == set(order) and len(indices) == len(order) == 14
    tables = {n: ladder["table_of"](model, ladder["levels_of"](model, read, n), start) for n in indices}
    e = arb("127.90").union(arb("127.96"))
    s = arb(".23125").union(arb(".23133"))
    strong = (1/arb(".11804")).union(1/arb(".11876"))
    initial = [*joint["inverse_inputs"](e, s), strong]
    windows = {n: scale_and_velocity(table, initial) for n, table in tables.items()}
    margins = {}
    for n, m in combinations(sorted(indices), 2):
        gap = input_gap(n, m, tables, windows, initial)
        directed = gap if order.index(m) > order.index(n) else -gap
        assert directed > arb("0.00000046"), (n, m, directed)
        margins[n, m] = directed.lower()
    pair = min(margins, key=margins.get)
    print(len(margins), "pairs checked, smallest lower bound", pair, margins[pair].str(12))


if __name__ == "__main__":
    verify()
