"""Replay the light-Yukawa correction on the indexed magnetic targets."""

import json
import os
from pathlib import Path
from runpy import run_path

for variable in (
    "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
YUKAWA = (".00000615", ".00311", ".8616", ".0000135", ".000268",
          ".01401", ".0000028227", ".00059465", ".010101")
SPAN = 8
EXPECTED_CELLS = {
    89706: [23713, 7903],
    897428: [7681, 7166],
    1117804: [23709, 7904],
    1558711: [23711, 7902],
}


def load(name):
    return run_path(str(ROOT / f"ch39-{name}.py"))


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def two_loop(sm_row, heavy_rows, counts, vector):
    return dot(sm_row, vector)+sum(
        n*dot(row, vector) for n, row in zip(counts, heavy_rows, strict=True)
    )


def feedback(gauge, target, reference, w, length, rows, steps=512):
    """Enclose A_with_light - A_pure, including its signed projections."""
    grid, _, exposures = gauge.exposure(target, reference, w, steps)
    pi = arb.pi()
    sm = gauge.flow["sm"]
    yukawa = [[v/(32*pi**3) for v in row] for row in sm["D"]]
    heavy = [[m[i] for m in gauge.m] for i in range(3)]
    projections = [[dot(row, col) for col in zip(*yukawa)] for row in rows]
    projected_sm = [[dot(row, col) for col in zip(*gauge.m0)] for row in rows]
    projected_heavy = [
        [[dot(row, col) for col in zip(*matrix)] for matrix in gauge.m]
        for row in rows
    ]
    correction = [arb(0)]*3
    difference = [arb(0)]*3
    residual = [arb(0)]*len(rows)
    logs = [2*arb(v).log() for v in YUKAWA]
    for in_tail in (False, True):
        dt = (arb(SPAN) if in_tail else length-SPAN)/steps
        assert dt > 0
        for k in range(steps):
            if in_tail:
                time = length+grid[k].union(grid[k+1])
                counts = [arb(late[k][0]).union(early[k+1][0])
                          for late, early in exposures]
                active = [late[k][1].union(early[k+1][1])
                          for late, early in exposures]
            else:
                time = (arb(k).union(k+1))*dt
                counts = active = [arb(0)]*5
            pure = [
                gauge.source[i]-gauge.b0[i]*time
                -sum(b[i]*e for b, e in zip(gauge.b, active, strict=True))
                +correction[i]+arb(0, (10*dt).upper())
                for i in range(3)
            ]
            delta = [d+arb(0, dt.upper()) for d in difference]
            with_light = [a+d for a, d in zip(pure, delta, strict=True)]
            assert all(a > 3 for a in (*pure, *with_light))
            pure_couplings = [1/a for a in pure]
            light_couplings = [1/a for a in with_light]
            response = [d*a*b for d, a, b in
                        zip(delta, pure_couplings, light_couplings, strict=True)]
            squares = [(y+arb(0, (dt/2).upper())).exp() for y in logs]
            traces = [sum(squares[i:i+3]) for i in (0, 3, 6)]

            dk = [-two_loop(gauge.m0[i], heavy[i], counts, pure_couplings)
                  for i in range(3)]
            dd = [two_loop(gauge.m0[i], heavy[i], counts, response)
                  +dot(yukawa[i], traces) for i in range(3)]
            dr = [two_loop(sm_row, heavy_rows, counts, response)+dot(y_row, traces)
                  for sm_row, heavy_rows, y_row in
                  zip(projected_sm, projected_heavy, projections, strict=True)]
            trace = 3*(traces[0]+traces[1])+traces[2]
            dy = []
            for family, row in enumerate(sm["C"]):
                other = arb(0).union(traces[1-family].upper()) if family < 2 else 0
                common = 2*(trace-4*pi*dot(row, light_couplings))
                dy.extend((3*(y-other)+common)/(16*pi**2)
                          for y in squares[3*family:3*family+3])
            assert all(abs(v) < 10 for v in dk)
            assert all(abs(v) < 1 for v in dd)
            assert all(abs(v) < arb(1)/2 for v in dy)
            correction = [v+dt*d for v, d in zip(correction, dk, strict=True)]
            difference = [v+dt*d for v, d in zip(difference, dd, strict=True)]
            residual = [v+dt*d for v, d in zip(residual, dr, strict=True)]
            logs = [v+dt*d for v, d in zip(logs, dy, strict=True)]
    return difference, residual


def bands_as_logs(bands, charges):
    log32 = arb(32).log()
    return [[lo.union(hi).log()/2-log32 for lo, hi in bands[q]] for q in charges]


def parameter_image(gauge, refine, target, reference, support, box, *, light):
    point = [v.mid() for v in box]
    jac = gauge.enclosure(target, reference, *box, 64)
    inverse = refine["preconditioner"](jac)
    assert inverse is not None
    if support is None:
        endpoint = gauge.taylor(target, reference, *point)
        values = [dot(row, endpoint) for row in gauge.rows]
    else:
        values = gauge.reference_taylor(target, reference, *point, support)
    image, _ = refine["newton"](box, point, values, jac, inverse)
    if not light:
        return image, None
    rows = [tuple(dot(row, col) for col in zip(*gauge.rows)) for row in inverse]
    difference, delta = feedback(gauge, target, reference, *box, rows)
    return tuple(v-d for v, d in zip(image, delta, strict=True)), difference


def outward_bounds(values):
    scale = 10**12
    return [[int((v.lower()*scale).floor().unique_fmpz()),
             int((v.upper()*scale).ceil().unique_fmpz())] for v in values]


def exclude(gauge, refine, target, reference, support, *, light):
    box = gauge.window
    history = []
    for _ in range(4):
        image, difference = parameter_image(
            gauge, refine, target, reference, support, box, light=light,
        )
        entry = {"box_e12": outward_bounds(box), "image_e12": outward_bounds(image)}
        if difference is not None:
            entry["feedback_e12"] = outward_bounds(difference)
        history.append(entry)
        for axis, current, mapped in zip(("w", "L"), box, image, strict=True):
            if not current.overlaps(mapped):
                gap = max((current.lower()-mapped.upper()).lower(),
                          (mapped.lower()-current.upper()).lower())
                scaled = int((gap*10**12).floor().unique_fmpz())
                assert scaled > 0
                return {"status": "excluded", "axis": axis, "gap_lower_e12": scaled,
                        "images": history}
        box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
    raise AssertionError(f"No strict separation after four images: {history}")


def positive_control(gauge, refine, model, reference):
    target = gauge.charged["spectra"](model, 36, radius_text="1e-12")
    pure = refine["witness"](gauge, target, reference, "-.43097250", "28.6365238")
    assert pure is not None and arb(pure["contraction_upper"]) < 1
    box = (arb("-.435").union(arb("-.427")), arb("28.51").union(arb("28.76")))
    assert -arb(9)/20 < box[0] < -arb(2)/5
    assert 12*gauge.log10 < box[1] < 13*gauge.log10
    image, _ = parameter_image(gauge, refine, target, reference, None, box, light=True)
    assert all(a.contains_interior(b) for a, b in zip(box, image, strict=True))

    # Compare the new enclosure with the published, independent direct integration.
    published = load("high-branch-light-yukawa")
    point = [v.mid() for v in box]
    tables = [r+12*t for r, t in zip(reference, target, strict=True)]
    endpoint = gauge.taylor(target, reference, *point)
    _, delta = feedback(gauge, target, reference, *point, gauge.rows)
    absolute = [dot(row, endpoint)+v for row, v in zip(gauge.rows, delta, strict=True)]
    direct = [published["projected"](tables, *point, row, 2048) for row in gauge.rows]
    assert all(a.overlaps(b) for a, b in zip(absolute, direct, strict=True))
    scale = 1000*image[1].exp()
    return {"target": 36, "reference": 35, "pure": pure,
            "light": {"status": "exists", "box_e12": outward_bounds(box),
                      "image_e12": outward_bounds(image),
                      "scale_gev": [int(scale.lower().floor().unique_fmpz()),
                                    int(scale.upper().ceil().unique_fmpz())],
                      "independent_midpoint_check": True}}


def main():
    assert __debug__
    ctx.threads = 1
    real34 = load("real34-free-reference-gauge")
    high = load("four-high-magnetic-targets")
    with ctx.workprec(160):
        free = load("free-reference-chiral-gauge")
        refine = load("refined-340-gauge")
        model = free["same"]["load_model"]()
        gauge = refine["GaugeFlow"](free)
        assert SPAN == refine["SPAN"]
        tower, charges = free["tower"], free["CHARGES"]
        assert gauge.charged["charges"] == charges
        bands = tower["rank_bounds"](model)
        all_reference = bands_as_logs(bands, charges)
        fixed_reference = gauge.charged["spectra"](model, 35, radius_text="1e-12")
        height34, numerator = real34["indexed_height"]()
        heights = [(34, height34, {"dyadic_height_word": numerator})]
        for n, cell in EXPECTED_CELLS.items():
            height, record = high["certify_height"](n, model["theta"])
            assert record["fine_cell"] == cell
            heights.append((n, height, record))
        support = gauge.reference_support(model, bands)
        reports = []
        for n, height, height_record in heights:
            target = gauge.charged["phase_spectra"](
                model, model["phases"](height), radius_text="1e-12",
            )
            assert all(len(row) == 9 and all(v.rad() < arb("1e-10") for v in row)
                       for row in target)
            record = {
                "target": n, "height": height_record,
                "reference_35": exclude(
                    gauge, refine, target, fixed_reference, None, light=True,
                ),
                "all_references": exclude(
                    gauge, refine, target, all_reference, support, light=True,
                ),
                "all_references_pure": exclude(
                    gauge, refine, target, all_reference, support, light=False,
                ),
            }
            reports.append(record)
            print("target", n, "gaps e-12", record["reference_35"]["gap_lower_e12"],
                  record["all_references"]["gap_lower_e12"],
                  record["all_references_pure"]["gap_lower_e12"], flush=True)
        control = positive_control(gauge, refine, model, fixed_reference)
        print(json.dumps({"targets": reports, "positive_control": control},
                         sort_keys=True, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
