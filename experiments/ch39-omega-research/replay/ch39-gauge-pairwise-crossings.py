"""Isolate all electroweak crossings before the first center-even threshold."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

replay = Path(__file__).resolve().parent
previous = run_path(str(replay / "ch39-gauge-seed-uniqueness.py"))
fixed, ladder = previous["fixed"], previous["ladder"]
two, sm = fixed["two"], fixed["sm"]


def verify(index, model, read, initial):
    ctx.prec = 192
    levels = ladder["levels_of"](model, read, index)
    assert all(levels[q][2] < 9 < levels[q][3] for q in model["charges"])
    unit = arb("2.435e18") / 724**2
    start = (unit / model["mz"]).log()
    even = [*levels[0], *(x for q in (2, 4, 6) for x in levels[q][3:])]
    cap = arb("29.39620")
    assert all(32*x*unit > model["mz"]*arb("29.39618").exp() for x in even)
    assert any(32*x*unit < model["mz"]*cap.exp() for x in even)
    table = ladder["table_of"](model, levels, start)
    assert all(0 < row[0] and (row[0] < cap or row[0] > cap) for row in table)
    knots = [row for row in table if row[0] < cap]
    assert len(knots) == 30 and all(a[0] < b[0] for a, b in zip(knots, knots[1:]))
    segments = fixed["gauge_segments"](cap, knots, 2048)
    schedule = ((b, B) for _, b, B, steps in segments for _ in range(steps))
    strong = (1 / arb(".119")).union(1 / arb(".117"))
    initial_state = [*initial[:2], strong]
    assert initial_state[0] > initial_state[1]
    windows = [(arb("25.465"), arb("25.514")), (arb("29.036"), arb("29.043"))]
    slopes = [(arb("-1.15538"), arb("-1.15536")), (arb("4.2394"), arb("4.2398"))]
    faces = [(arb(28), -1), (arb("29.14"), 1)]
    seen = [False, False]
    counts = [0, 0]
    pi = arb.pi()

    def observe(t, dt, gauge, yukawa):
        b, B = next(schedule)
        times = t.union(t + dt)
        gap = 1/gauge[0] - 1/gauge[1]
        for i, (face, sign) in enumerate(faces):
            if times.overlaps(face):
                assert sign*gap > 0, (index, face, gap)
                seen[i] = True
        if not gap.contains(0):
            return
        branch = int(times > 28)
        lo, hi = windows[branch]
        assert lo < times < hi, (index, times)
        assert all(times < row[0] or times > row[0] for row in knots)
        rate = (-(b[0] - b[1]) / (2*pi)
                - sum((B[0][j] - B[1][j])*gauge[j] for j in range(3)) / (8*pi**2)
                + sum((sm["D"][0][j] - sm["D"][1][j])*yukawa[j]
                      for j in range(3)) / (32*pi**3))
        lo, hi = slopes[branch]
        assert lo < rate < hi, (index, times, rate)
        if branch == 0:
            weak_strong = 1/gauge[1] - 1/gauge[2]
            assert arb("4.80") < weak_strong < arb("5.03"), (index, weak_strong)
        counts[branch] += 1

    two["flow"](initial_state, segments, sm["D"], sm["C"], record=observe)
    assert next(schedule, None) is None and all(seen) and all(counts)
    print(index, "possible-zero steps in the first and second windows:", *counts, flush=True)


if __name__ == "__main__":
    ctx.prec = 192
    model, _, _, initial, _ = fixed["chiral"]["source"]["mean"]["inputs"]()
    ctx.prec = 192
    read = fixed["chiral"]["source"]["spectral_supplier"](model)
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        verify(index, model, read, initial)
