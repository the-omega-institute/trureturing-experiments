"""Certify the fixed-reference thirteen-tower control with one doubled target."""

from argparse import ArgumentParser
from bisect import bisect_right
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
EXTRA_TARGETS = (78596, 91038, 99596)
CHARGES = (1, -4, 6, 2, -3)
SPAN = 8
TICKS = 10**12
DIFFERENCES = ((1, -1, 0), (0, -1, 1))


def load(name):
    return run_path(str(ROOT / f"ch39-{name}.py"))


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def floor_ticks(value):
    return int((value*TICKS).lower().floor().unique_fmpz())


def bounds(values):
    return [[floor_ticks(value), -floor_ticks(-value)] for value in values]


def fixed_table_flow(refined, free):
    class FixedTableFlow(refined["GaugeFlow"]):
        """Reuse the public adjoint with the actual multiset of 117 events per charge."""

        def exposure(self, tables, unused_reference, w, steps):
            assert unused_reference is None
            grid = [arb(k*SPAN)/steps-SPAN for k in range(steps+1)]
            shifts = self.flow["mass_shifts"](w)
            events, curves = [], []
            for table, shift in zip(tables, shifts, strict=True):
                times = [entry+shift for entry in table]
                assert len(times) == 117 and all(-SPAN < tau < 0 for tau in times)
                assert self.charged["high"]+shift > 0
                events.append([(tau, 1) for tau in times])
                pair = []
                for endpoints, sums in self.flow["Thresholds"](times).bounds:
                    curve = []
                    for z in grid:
                        count = bisect_right(endpoints, z)
                        curve.append((count, count*z-sums[count]))
                    pair.append(curve)
                curves.append(pair)
            return grid, events, curves

        def taylor(self, tables, unused_reference, w, length):
            assert unused_reference is None
            end = self.charged["equal"]["taylor"]["end"]
            return end((tables[0], self.charged["high"]), w, length,
                       resolution=16, species_light=tables, split_down=True)

    return FixedTableFlow(free)


def weighted_rows(matrix, rows):
    return [tuple(dot(row, col) for col in zip(*rows, strict=True)) for row in matrix]


def certify_window(gauge, refined, feedback, point_replay, tables, strength):
    # Every sublevel point satisfies p in K(p) + C P R, where R has
    # coordinates (A1-A2, A3-A2). Retain their entire closed sublevel set.
    radius = arb(1)/100
    box = gauge.window
    history = []
    feedback_integrator = feedback["normalized_feedback"]
    for _ in range(6):
        midpoint = tuple(v.mid() for v in box)
        jacobian = gauge.enclosure(tables, None, *box, 64)
        preconditioner = refined["preconditioner"](jacobian)
        assert preconditioner is not None
        endpoint = gauge.taylor(tables, None, *midpoint)
        pure, _ = refined["newton"](
            box, midpoint, [dot(row, endpoint) for row in gauge.rows], jacobian, preconditioner)
        rows = weighted_rows(preconditioner, gauge.rows)
        _, projected, inverse_floor = feedback_integrator(
            gauge, point_replay, tables, None, box, rows, strength)
        image = [k-strength*d for k, d in zip(pure, projected, strict=True)]
        row_norm = [sum(abs(row[i]) for i in (0, 2)) for row in rows]
        expanded = [k+arb(0, (radius*n).upper()) for k, n in
                    zip(image, row_norm, strict=True)]
        history.append({
            "box_e12": bounds(box), "image_e12": bounds(image),
            "sublevel_image_e12": bounds(expanded), "row_norm_e12": bounds(row_norm),
            "minimum_inverse_alpha_lower_e12": inverse_floor,
        })
        for axis, current, mapped, raw, norm in zip(
                ("w", "L"), box, expanded, image, row_norm, strict=True):
            gap = max((current.lower()-mapped.upper()).lower(),
                      (mapped.lower()-current.upper()).lower())
            if gap > 0:
                assert norm > 0
                raw_gap = max((current.lower()-raw.upper()).lower(),
                              (raw.lower()-current.upper()).lower())
                # If the first image separates, its row gives a uniform bound
                # directly. After contraction only the tested radius is global.
                lower = max(floor_ticks(radius), floor_ticks(raw_gap/norm)) if len(history) == 1 else floor_ticks(radius)
                return {"root_count": 0, "residual_lower_e12": lower, "axis": axis,
                        "sublevel_gap_lower_e12": floor_ticks(gap), "images": history}
        box = tuple(a.intersection(b) for a, b in zip(box, expanded, strict=True))
    raise ArithmeticError(f"Unresolved closed sublevel set: {bounds(box)}")


def threshold_change(gauge, original, doubled):
    shifts = [[second-first for first, second in zip(a, b, strict=True)]
              for a, b in zip(original, doubled, strict=True)]
    # At L all light thresholds in both controls are active, so each fixed
    # mass-log displacement contributes b_q times that displacement.
    delta = [sum(coeff[i]*sum(row) for coeff, row in zip(gauge.b, shifts, strict=True))
             for i in range(3)]
    return {"rank_one_mass_ratio_q1_e12": bounds([shifts[0][0].exp()])[0],
            "log_mass_shift_e12": [bounds(row) for row in shifts],
            "one_loop_difference_shift_e12": bounds(dot(row, delta) for row in DIFFERENCES)}


def replay(cover_path):
    high = load("four-high-magnetic-targets")
    raw = high["checked_bytes"](cover_path, high["COVER_SHA"])
    cover = json.loads(raw.splitlines()[-1])["cover"]
    assert cover["fine_size"] == high["GRID"]
    magnetic = high["checked_module"]("ch39-free-torus-magnetic-cover.py", high["MAGNETIC_SHA"])
    free = high["checked_module"]("ch39-free-reference-chiral-gauge.py", high["FREE_SHA"])
    refined = high["checked_module"]("ch39-refined-340-gauge.py", high["GAUGE_SHA"])
    feedback = load("light-yukawa-full-magnetic-rectangles")
    point = high["checked_module"]("ch39-light-yukawa-magnetic-targets.py", feedback["LIGHT_SOURCE_SHA"])
    published_catalogue = load("full-feedback-100000-zeros")
    scanner = high["checked_module"]("ch39-free-reference-candidate-magnetic-index.py",
                                     published_catalogue["MAGNET_SHA"])

    ctx.threads = 1
    model = free["same"]["load_model"]()
    gauge = fixed_table_flow(refined, free)
    assert refined["SPAN"] == point["SPAN"] == SPAN
    feedback["check_inputs"](gauge, point, load("flavour-symmetry-gap")["ckm"])
    spectrum = gauge.charged["phase_spectra"]
    reference_height = acb.zeta_zero(35)
    assert reference_height.real == arb(1)/2
    reference = spectrum(model, model["phases"](reference_height.imag), radius_text="1e-12")
    assert gauge.charged["charges"] == CHARGES

    targets = []
    for index in (*high["INDICES"], *EXTRA_TARGETS):
        height, record = high["certify_height"](index, model["theta"])
        if index in high["INDICES"]:
            box = high["cover_box"](magnetic, cover, record)
        else:
            box = None
        phases = model["phases"](height)
        original = spectrum(model, phases, radius_text="1e-12")
        doubled = spectrum(model, {d: z**2 for d, z in phases.items()}, radius_text="1e-12")
        assert all(len(table) == 5 for table in (reference, original, doubled))
        assert all(len(row) == 9 for row in (*reference, *original, *doubled))
        max_radius = max(v.rad() for row in (*reference, *original, *doubled) for v in row)
        assert max_radius < arb("1e-10"), (index, max_radius)
        tables = [r+11*a+b for r, a, b in zip(reference, original, doubled, strict=True)]
        endpoint = certify_window(gauge, refined, feedback, point, tables, arb(1))
        continuous = certify_window(gauge, refined, feedback, point, tables, arb(0).union(1))
        target = {"target": record, "t1": endpoint, "all_t": continuous,
                  "max_log_mass_radius_upper_e12": -floor_ticks(-max_radius),
                  "threshold_change": threshold_change(gauge, original, doubled)}
        if index == high["INDICES"][0]:
            # Cross-check strength one against the independently written public
            # direct integrator at the original window midpoint.
            midpoint = tuple(v.mid() for v in gauge.window)
            base = gauge.taylor(tables, None, *midpoint)
            _, correction, _ = feedback["normalized_feedback"](
                gauge, point, tables, None, midpoint, DIFFERENCES, arb(1))
            direct = load("high-branch-light-yukawa")["projected"]
            comparison = [direct(tables, *midpoint, row, 2048) for row in DIFFERENCES]
            assert all((dot(row, base)+change).overlaps(check)
                       for row, change, check in zip(DIFFERENCES, correction, comparison, strict=True))
            target["independent_t1_midpoint_e12"] = bounds(comparison)
        targets.append((target, height, box))
        print(json.dumps({"target": index, "t1_root_count": endpoint["root_count"],
                          "all_t_root_count": continuous["root_count"]}, sort_keys=True), flush=True)

    # Reuse the two public closed magnetic boxes and recompute the three
    # published catalogue targets from the same original unit-charge phases.
    with ctx.workprec(128):
        data = magnetic["prepare"](magnetic["load_magnetic"]())
        certificates = {box: magnetic["certify_box"](data, box)
                        for box in sorted({box for _, _, box in targets if box is not None})}
        del data
        data = scanner["prepare"]()
        for target, height, box in targets:
            if box is None:
                angles = tuple((model["theta"](d)-model["theta"](244))*height for d in (724, 804))
                certificate = scanner["certify"](data, angles)
                assert certificate["status"] == "invertible"
            else:
                certificate = certificates[box]
            assert certificate["I"] == 3
            target["magnetic"] = certificate

    return {"reference_index": 35, "charge_order": CHARGES, "copy_counts": [11, 1, 1],
            "cover_sha256": sha256(raw).hexdigest(), "light_thresholds_per_charge": 117,
            "closed_window": ["[-9/20,-2/5]", "[12 log(10), 13 log(10)]"],
            "targets": [record for record, _, _ in targets]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_cover", type=Path, help="Original public 272-cell magnetic cover")
    args = parser.parse_args()
    print(json.dumps(replay(args.magnetic_cover), sort_keys=True, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
