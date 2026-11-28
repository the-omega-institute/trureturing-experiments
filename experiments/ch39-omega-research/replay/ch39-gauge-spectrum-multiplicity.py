"""Certify common-input multiplicity using a common affine shift of all predictions."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

joint = run_path(str(Path(__file__).with_name("ch39-gauge-ew-box.py")))
seed, fixed, ladder = (joint[k] for k in ("seed", "fixed", "ladder"))
sm, two = fixed["sm"], fixed["two"]


def derivatives_fit(model, table, segments, e, s, depth, include_scale=False):
    """Enclose d(alpha_s)/ds and d(alpha_s)/de on every possible root step."""
    initial = joint["inverse_inputs"](e, s)
    strong = (1/arb(".11804")).union(1/arb(".11876"))
    if depth >= 3:
        for coupling in joint["crossing_enclosures"](model, table, initial, iterations=3):
            strong = strong.intersection(1/coupling)
    columns = [[arb(i == 2) for i in range(6)],
               [-arb(3)/5, arb(1), *[arb(0)]*4],
               [3*(1-s)/5, s, *[arb(0)]*4]]
    schedule = ((b, B) for _, b, B, count in segments for _ in range(count))
    pi = arb.pi()
    candidates, fits = 0, True

    def observe(t, step, gauge, yukawa):
        nonlocal candidates, fits
        b, B = next(schedule)
        if not fits:
            return
        jac = seed["jacobian"](B, gauge, yukawa)
        enclosures = []
        for i, column in enumerate(columns):
            inside, columns[i] = seed["variation_step"](jac, step, column)
            enclosures.append(inside)
        if t+step < arb("28.940"):
            return
        inverse = [1/x for x in gauge]
        if not all((inverse[i]-inverse[1]).contains(0) for i in (0, 2)):
            return
        candidates += 1
        if any(t.union(t+step).overlaps(row[0]) for row in table):
            fits = False
            return
        velocity = [-b[i]/(2*pi) - sum(B[i][j]*gauge[j] for j in range(3))/(8*pi**2)
                    + sum(sm["D"][i][j]*yukawa[j] for j in range(3))/(32*pi**3)
                    for i in range(3)]
        v, u, em = enclosures
        matrix = arb_mat([[velocity[i]-velocity[1], v[i]-v[1]] for i in (0, 2)])
        rhs = arb_mat([[u[1]-u[i], em[1]-em[i]] for i in (0, 2)])
        if matrix.det().contains(0):
            fits = False
            return
        answer = matrix.solve(rhs)
        ds = -e*answer[1, 0]/strong**2
        de = -answer[1, 1]/strong**2
        fits = abs(ds-arb("1.05")) < arb(".02") and abs(de+arb(".00661")) < arb(".00011")

        if include_scale:
            fits = (fits and abs(e*answer[0, 0]-arb("48.33")) < arb(".14")
                    and abs(answer[0, 1]+arb(".05375")) < arb(".00065"))

    two["flow"]([*initial, strong], segments, sm["D"], sm["C"], record=observe)
    assert candidates and next(schedule, None) is None
    return fits


def certify(index, *, include_scale=False):
    ctx.prec = 192
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    levels = ladder["levels_of"](model, read, index)
    start = (arb("2.435e18")/724**2/model["mz"]).log()
    table = ladder["table_of"](model, levels, start)
    cap = arb("29.140")
    assert all(row[0] < cap or row[0] > cap for row in table)
    segments = fixed["gauge_segments"](cap, [r for r in table if r[0] < cap], 4096)
    todo = [(arb("127.90"), arb("127.96"), arb(".23125"), arb(".23133"), 0)]
    accepted = 0
    while todo:
        el, eh, sl, sh, depth = todo.pop()
        if derivatives_fit(model, table, segments, el.union(eh), sl.union(sh), depth, include_scale):
            accepted += 1
        else:
            assert depth < 5, (index, el, eh, sl, sh)
            ec, sc = (el+eh)/2, (sl+sh)/2
            todo.extend((a, b, c, d, depth+1) for a, b in [(el, ec), (ec, eh)]
                        for c, d in [(sl, sc), (sc, sh)])
    initial = joint["inverse_inputs"](arb("127.930"), arb(".23129"))
    center_bounds = joint["crossing_boxes"](model, table, initial, steps=65536, iterations=8)
    scale, center = list(center_bounds)[-1]
    radius = arb(".03")*arb(".00011") + arb(".00004")*arb(".02")
    print(index, "gradient cells", accepted, flush=True)
    coupling = ladder["enc"](center+arb(0, radius.upper()))
    if include_scale:
        scale_radius = arb(".03")*arb(".00065") + arb(".00004")*arb(".14")
        return coupling, ladder["enc"](scale+arb(0, scale_radius.upper()))
    return coupling


def verify():
    ctx.prec = 192
    indices = (*ladder["FIT"], *ladder["hold"]["HOLD"])
    with ProcessPoolExecutor(max_workers=4) as pool:
        ranges = {i: ladder["dec"](r) for i, r in zip(indices, pool.map(certify, indices))}
    # Maximum overlap of closed intervals is attained at some left endpoint.
    depth = max(sum(not (point < r.lower() or r.upper() < point) for r in ranges.values())
                for point in (r.lower() for r in ranges.values()))
    witness = (58214, 12886, 28325, 19872, 22027, 95478, 11934)
    assert all(ranges[a] < ranges[b] for a, b in zip(witness, witness[1:]))
    assert depth <= 4, depth
    print("Maximum enclosure depth:", depth, "ordered disjoint witness:", *witness)


if __name__ == "__main__":
    verify()
