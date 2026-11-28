"""Bound a rival spectrum's inverse-coupling gap at every fitted crossing."""
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

joint = run_path(str(Path(__file__).with_name("ch39-gauge-ew-box.py")))
seed, fixed, ladder = joint["seed"], joint["fixed"], joint["ladder"]
two, sm = fixed["two"], fixed["sm"]


def joint_schedule(tables, cap):
    knots = sorted(((t, i, b, B) for i, table in enumerate(tables)
                    for t, b, B, *_ in table if t < cap), key=lambda row: float(row[0]))
    assert all(0 < t and (t < cap or t > cap) for table in tables for t, *_ in table)
    assert all(left[0] < right[0] for left, right in zip(knots, knots[1:]))
    beta = [sm["BETA"], sm["BETA"]]
    matrix = [sm["B"], sm["B"]]
    segments, coefficients = [], []
    previous = arb(0)
    for t, side, extra_beta, extra_matrix in [*knots, (cap, None, None, None)]:
        width = t-previous
        assert width > 0
        count = max(12, int(2048*float(width.upper())/30)+1)
        segments.append((width, beta[0], matrix[0], count))
        coefficients.append((beta[0], matrix[0], beta[1], matrix[1], count))
        if side is not None:
            beta[side] = [a+b for a, b in zip(beta[side], extra_beta)]
            matrix[side] = [[a+b for a, b in zip(row, extra)]
                            for row, extra in zip(matrix[side], extra_matrix)]
        previous = t
    return segments, coefficients


def bound_at_crossing(tables, initial, observe_gaps=None):
    segments, coefficients = joint_schedule(tables, arb("29.140"))
    schedule = ((segment, a, A, b, B) for segment, (a, A, b, B, n) in enumerate(coefficients)
                for _ in range(n))
    delta = [arb(0) for _ in range(6)]
    pi = arb.pi()
    margins = []

    def observe(t, dt, gauge, yukawa):
        nonlocal delta
        segment, a, A, b, B = next(schedule)
        if segment == 0:
            return
        # F_rival(Z_reference)-F_reference(Z_reference).
        forcing = [-(b[i]-a[i])/(2*pi)
                   - sum((B[i][j]-A[i][j])*gauge[j] for j in range(3))/(8*pi**2)
                   for i in range(3)] + [arb(0)]*3
        size = max(abs(z).upper() for z in delta) + dt.upper()*max(abs(z).upper() for z in forcing)
        pad = dt.upper()*size
        assert pad > 0
        enclosure = [d+dt.union(0)*q+arb(0, pad) for d, q in zip(delta, forcing)]
        path = [v.union(0) for v in enclosure]
        path_inverse = [1/g+h for g, h in zip(gauge, path[:3])]
        assert all(x > 0 for x in path_inverse)
        path_gauge = [1/x for x in path_inverse]
        path_yukawa = [y*(2*h).exp() for y, h in zip(yukawa, path[3:])]
        jacobian = seed["jacobian"](B, path_gauge, path_yukawa)
        drift = (jacobian*arb_mat([[z] for z in enclosure])).entries()
        assert all(abs(dt*z) < pad for z in drift)
        if not t+dt < arb("28.940") and all((1/gauge[i]-1/gauge[1]).contains(0) for i in (0, 2)):
            gaps = [enclosure[i]-enclosure[1] for i in (0, 2)]
            if observe_gaps is not None:
                observe_gaps(*gaps)
            lower = max(abs(x).lower() for x in gaps)
            assert lower > arb(".00009")
            margins.append(lower)
        delta = [v+dt*(q+r) for v, q, r in zip(delta, forcing, drift)]

    two["flow"](initial, segments, sm["D"], sm["C"], record=observe)
    assert next(schedule, None) is None and margins
    return min(margins)


def verify():
    ctx.prec = 192
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    start = (arb("2.435e18")/724**2/model["mz"]).log()
    indices = (*ladder["FIT"], *ladder["hold"]["HOLD"])
    tables = {n: ladder["table_of"](model, ladder["levels_of"](model, read, n), start)
              for n in indices}
    e = arb("127.90").union(arb("127.96"))
    s = arb(".23125").union(arb(".23133"))
    strong = (1/arb(".11804")).union(1/arb(".11876"))
    initial = [*joint["inverse_inputs"](e, s), strong]
    margins = {(n, m): bound_at_crossing((tables[n], tables[m]), initial)
               for n, m in permutations(indices, 2)}
    assert len(margins) == 182
    pair = min(margins, key=margins.get)
    print(len(margins), "ordered pairs, smallest certified margin", pair, margins[pair].str(12))


if __name__ == "__main__":
    verify()
