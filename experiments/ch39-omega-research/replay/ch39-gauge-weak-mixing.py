"""Propagate a common weak mixing input through each local three-way crossing."""
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

seed = run_path(str(Path(__file__).with_name("ch39-gauge-seed-uniqueness.py")))
fixed, ladder, two, sm = (seed[k] for k in ("fixed", "ladder", "two", "sm"))


def verify(model, read, index):
    ctx.prec = 192
    e = arb("127.930")
    s = arb(".23125").union(arb(".23133"))
    initial = [3*(1-s)*e/5, s*e]
    levels = ladder["levels_of"](model, read, index)
    start = (arb("2.435e18")/724**2/model["mz"]).log()
    table = ladder["table_of"](model, levels, start)
    scale = arb("29.040") + arb(0, ".014")
    strong = 1/arb(".1184") + arb(0, ".04")
    image = ladder["image"](model, initial, table, scale, strong, 8192)
    assert scale.contains_interior(image[0]) and strong.contains_interior(image[2])
    seed["bound"](model, initial, read, index, wide=True)
    for _ in range(2):
        scale, strong = scale.intersection(image[0]), strong.intersection(image[2])
        image = ladder["image"](model, initial, table, scale, strong, 4096)
    scale, strong = scale.intersection(image[0]), strong.intersection(image[2])
    knots = [row for row in table if not row[0] > scale]
    assert all(a[0] < b[0] for a, b in zip(table, table[1:]))
    segments = fixed["gauge_segments"](scale.upper(), knots, 1024)
    schedule = ((b, B) for _, b, B, count in segments for _ in range(count))
    # Initial derivatives in v=1/alpha_s and u=e*(s-0.23129).
    v_column = [arb(i == 2) for i in range(6)]
    u_column = [-arb(3)/5, arb(1), arb(0), arb(0), arb(0), arb(0)]
    candidates = 0
    pi = arb.pi()

    def observe(t, step, g, y):
        nonlocal v_column, u_column, candidates
        b, B = next(schedule)
        J = seed["jacobian"](B, g, y)
        V, v_column = seed["variation_step"](J, step, v_column)
        W, u_column = seed["variation_step"](J, step, u_column)
        times = t.union(t + step)
        if not times.overlaps(scale):
            return
        inverse = [1/x for x in g]
        if not all((inverse[i] - inverse[1]).contains(0) for i in (0, 2)):
            return
        assert all(not times.overlaps(row[0]) for row in table)
        U = [-b[i]/(2*pi) - sum(B[i][j]*g[j] for j in range(3))/(8*pi**2)
             + sum(sm["D"][i][j]*y[j] for j in range(3))/(32*pi**3)
             for i in range(3)]
        matrix = arb_mat([[U[i] - U[1], V[i] - V[1]] for i in (0, 2)])
        rhs = arb_mat([[W[1] - W[i]] for i in (0, 2)])
        assert not matrix.det().contains(0)
        dl, dv = matrix.solve(rhs).entries()
        assert arb("48.27") < e*dl < arb("48.40")
        assert arb("-75.24") < e*dv < arb("-74.07")
        assert arb("1.034") < -e*dv/strong**2 < arb("1.059")
        candidates += 1

    two["flow"]([*initial, strong], segments, sm["D"], sm["C"], record=observe)
    assert candidates and next(schedule, None) is None
    print(index, "possible three-way steps", candidates, flush=True)


if __name__ == "__main__":
    ctx.prec = 192
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        verify(model, read, index)
