"""Certify all six closed magnetic rectangles along the light-feedback homotopy."""

from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in (
    "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import acb_mat, arb, ctx


ROOT = Path(__file__).resolve().parent
BASELINE = "e2ad4d40"
LIGHT_SOURCE_SHA = "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc"
MAGNETIC_REPLAY_SHA = "6a8c25ad6a790e933c1a079779393ceeeb7ba50261534cc98bfd5681211dc1ec"
CKM = (".22704", ".04275", ".00377", "1.139")
TICKS = 10**12
STEPS = 512
AXES = ("w", "L")


def load(name):
    return runpy.run_path(str(ROOT / f"ch39-{name}.py"))


def floor_ticks(value):
    return int((value*TICKS).lower().floor().unique_fmpz())


def bounds(values):
    return [[floor_ticks(value), -floor_ticks(-value)] for value in values]


def check_inputs(gauge, point_replay, ckm):
    assert gauge.charged["charges"] == (1, -4, 6, 2, -3)
    source = ("0.467453", "0.63811", "1.0583")
    assert all(a.overlaps(4*arb.pi()/arb(g)**2)
               for a, g in zip(gauge.source, source, strict=True))
    entries = (("17/10", "1/2", "3/2"), ("3/2", "3/2", "1/2"), ("2", "2", "0"))
    sm = gauge.flow["sm"]
    assert all(value.overlaps(sm["q"](expected))
               for row, check in zip(sm["D"], entries, strict=True)
               for value, expected in zip(row, check, strict=True))
    assert all(v >= 0 for row in gauge.b for v in row)
    assert all(v >= 0 for matrix in gauge.m for row in matrix for v in row)
    assert all(gauge.m0[i][j] >= 0 for i in range(3) for j in range(3) if i != j)

    angles = tuple(map(arb, CKM))
    mixing = acb_mat(ckm(*(a.sin() for a in angles[:3]), angles[3]))
    adjoint = mixing.conjugate().transpose()
    unit = acb_mat([[int(i == j) for j in range(3)] for i in range(3)])
    assert (mixing*adjoint).contains(unit)
    squares = [arb(y)**2 for y in point_replay["YUKAWA"]]
    up = acb_mat([[squares[i] if i == j else 0 for j in range(3)] for i in range(3)])
    down = mixing*acb_mat([[squares[3+i] if i == j else 0 for j in range(3)]
                          for i in range(3)])*adjoint
    assert not (up*down-down*up).contains(acb_mat(3, 3))


def normalized_feedback(gauge, point_replay, target, reference, box, rows, strength):
    """Enclose Z and signed row(Z) for A_t = A_0 + t Z, also at t = 0."""
    w, length = box
    span = point_replay["SPAN"]
    dot, two_loop = point_replay["dot"], point_replay["two_loop"]
    grid, _, exposures = gauge.exposure(target, reference, w, STEPS)
    pi = arb.pi()
    sm = gauge.flow["sm"]
    yukawa = [[v/(32*pi**3) for v in row] for row in sm["D"]]
    heavy = [[matrix[i] for matrix in gauge.m] for i in range(3)]

    def project(matrix):
        return [[dot(row, column) for column in zip(*matrix)] for row in rows]

    projected_yukawa = project(yukawa)
    projected_sm = project(gauge.m0)
    projected_heavy = list(zip(*(project(matrix) for matrix in gauge.m), strict=True))
    pure_correction = [arb(0)]*3
    normalized = [arb(0)]*3
    projected = [arb(0)]*len(rows)
    logs = [2*arb(y).log() for y in point_replay["YUKAWA"]]
    minimum_inverse = min(gauge.source).lower()
    for tail in (False, True):
        dt = (arb(span) if tail else length-span)/STEPS
        assert dt > 0
        for k in range(STEPS):
            if tail:
                time = length+grid[k].union(grid[k+1])
                counts = [arb(late[k][0]).union(early[k+1][0])
                          for late, early in exposures]
                active = [late[k][1].union(early[k+1][1])
                          for late, early in exposures]
            else:
                time = arb(k).union(k+1)*dt
                counts = active = [arb(0)]*5
            pure = [
                gauge.source[i]-gauge.b0[i]*time
                -sum(b[i]*e for b, e in zip(gauge.b, active, strict=True))
                +pure_correction[i]+arb(0, (10*dt).upper())
                for i in range(3)
            ]
            tube = [z+arb(0, dt.upper()) for z in normalized]
            light = [a+strength*z for a, z in zip(pure, tube, strict=True)]
            minimum_inverse = min(minimum_inverse, *(a.lower() for a in (*pure, *light)))
            assert minimum_inverse > 3
            pure_couplings = [1/a for a in pure]
            light_couplings = [1/a for a in light]
            response = [z*a*b for z, a, b in
                        zip(tube, pure_couplings, light_couplings, strict=True)]
            squares = [(y+arb(0, (dt/2).upper())).exp() for y in logs]
            traces = [sum(squares[i:i+3]) for i in (0, 3, 6)]
            pure_rate = [-two_loop(gauge.m0[i], heavy[i], counts, pure_couplings)
                         for i in range(3)]
            normalized_rate = [two_loop(gauge.m0[i], heavy[i], counts, response)
                               +dot(yukawa[i], traces) for i in range(3)]
            projected_rate = [
                two_loop(sm_row, heavy_rows, counts, response)+dot(y_row, traces)
                for sm_row, heavy_rows, y_row in
                zip(projected_sm, projected_heavy, projected_yukawa, strict=True)
            ]
            trace = 3*(traces[0]+traces[1])+traces[2]
            log_rate = []
            for family, row in enumerate(sm["C"]):
                other = arb(0).union(traces[1-family].upper()) if family < 2 else 0
                common = 2*(trace-4*pi*dot(row, light_couplings))
                log_rate.extend((3*(y-other)+common)/(16*pi**2)
                                for y in squares[3*family:3*family+3])

            assert all(abs(v) < 10 for v in pure_rate)
            assert all(abs(v) < 1 for v in normalized_rate)
            assert all(abs(v) < arb(1)/2 for v in log_rate)
            pure_correction = [v+dt*d for v, d in zip(pure_correction, pure_rate, strict=True)]
            normalized = [v+dt*d for v, d in zip(normalized, normalized_rate, strict=True)]
            projected = [v+dt*d for v, d in zip(projected, projected_rate, strict=True)]
            logs = [v+dt*d for v, d in zip(logs, log_rate, strict=True)]
    return normalized, projected, floor_ticks(minimum_inverse)


def parameter_image(gauge, refined, point_replay, target, reference, support, box, strength):
    dot = point_replay["dot"]
    midpoint = tuple(v.mid() for v in box)
    jacobian = gauge.enclosure(target, reference, *box, 64)
    inverse = refined["preconditioner"](jacobian)
    assert inverse is not None
    if support is None:
        endpoints = gauge.taylor(target, reference, *midpoint)
        values = [dot(row, endpoints) for row in gauge.rows]
    else:
        values = gauge.reference_taylor(target, reference, *midpoint, support)
    pure_map, _ = refined["newton"](box, midpoint, values, jacobian, inverse)
    rows = [tuple(dot(row, column) for column in zip(*gauge.rows)) for row in inverse]
    normalized, projection, min_inverse = normalized_feedback(
        gauge, point_replay, target, reference, box, rows, strength,
    )
    full_map = tuple(p-d for p, d in zip(pure_map, projection, strict=True))
    image = tuple(p-strength*d for p, d in zip(pure_map, projection, strict=True))
    return image, {
        "parameter_box_e12": bounds(box),
        "pure_image_e12": bounds(pure_map),
        "t1_image_e12": bounds(full_map),
        "all_strengths_image_e12": bounds(image),
        "normalized_feedback_e12": bounds(normalized),
        "normalized_projected_feedback_e12": bounds(projection),
        "minimum_inverse_alpha_lower_e12": min_inverse,
    }


def exclude(gauge, refined, point_replay, target, reference, support, strength):
    box = gauge.window
    steps = []
    for _ in range(4):
        image, record = parameter_image(
            gauge, refined, point_replay, target, reference, support, box, strength,
        )
        steps.append(record)
        for axis, current, mapped in zip(AXES, box, image, strict=True):
            gap = max((current.lower()-mapped.upper()).lower(),
                      (mapped.lower()-current.upper()).lower())
            if gap > 0:
                gap_ticks = floor_ticks(gap)
                assert gap_ticks > 0
                return {"root_count": 0, "axis": axis, "gap_lower_e12": gap_ticks,
                        "steps": steps}
        box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
    raise AssertionError(f"No separation after four images: {steps}")


def positive_control(gauge, refined, point_replay, model, strength):
    reference, target = [gauge.charged["spectra"](model, n, radius_text="1e-12")
                         for n in (35, 36)]
    assert all(len(row) == 9 and all(v.rad() < arb("1e-10") for v in row)
               for row in (*target, *reference))
    limits = [(arb("-.435"), arb("-.427")), (arb("28.51"), arb("28.76"))]
    assert -arb(9)/20 < limits[0][0] < limits[0][1] < -arb(2)/5
    assert 12*gauge.log10 < limits[1][0] < limits[1][1] < 13*gauge.log10
    box = tuple(lo.union(hi) for lo, hi in limits)
    image, record = parameter_image(
        gauge, refined, point_replay, target, reference, None, box, strength,
    )
    margins = [[floor_ticks(value.lower()-lo.upper()), floor_ticks(hi.lower()-value.upper())]
               for (lo, hi), value in zip(limits, image, strict=True)]
    assert all(value > 0 for pair in margins for value in pair)

    # Independently integrate the full coupled flow at the published control midpoint.
    point = tuple(v.mid() for v in box)
    tables = [r+12*t for r, t in zip(reference, target, strict=True)]
    endpoint = gauge.taylor(target, reference, *point)
    direct = load("high-branch-light-yukawa")["projected"]
    _, projected, _ = normalized_feedback(
        gauge, point_replay, target, reference, point, gauge.rows, strength,
    )
    dot = point_replay["dot"]
    assert all((dot(row, endpoint)+d).overlaps(direct(tables, *point, row, 2048))
               for row, d in zip(gauge.rows, projected, strict=True))
    scale = 1000*image[1].exp()
    return {"target": 36, "reference": 35, "root_count_lower": 1,
            "strict_inward_margins_e12": margins, "certificate": record,
            "root_scale_gev": [int(scale.lower().floor().unique_fmpz()),
                               int(scale.upper().ceil().unique_fmpz())],
            "direct_t1_midpoint_overlap": True}


def replay(magnetic_path):
    ctx.prec, ctx.threads = 160, 1
    magnetic_name = "ch39-magnetic-box-free-gauge.py"
    light_name = "ch39-light-yukawa-magnetic-targets.py"
    assert sha256((ROOT/magnetic_name).read_bytes()).hexdigest() == MAGNETIC_REPLAY_SHA
    assert sha256((ROOT/light_name).read_bytes()).hexdigest() == LIGHT_SOURCE_SHA
    magnetic = load("magnetic-box-free-gauge")
    representatives, magnetic_gaps = magnetic["read_magnetic"](magnetic_path)
    for name, fingerprint in magnetic["SOURCES"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == fingerprint

    local = load("continuous-target-gauge-refinement")
    loaded = {name: sha256((ROOT/name).read_bytes()).hexdigest()
              for name in (magnetic_name, "ch39-continuous-target-gauge-refinement.py")}
    with local["fixed_sources"](loaded):
        point_replay = load("light-yukawa-magnetic-targets")
        free = load("free-reference-chiral-gauge")
        refined = load("refined-340-gauge")
        ckm = load("flavour-symmetry-gap")["ckm"]
        assert refined["SPAN"] == point_replay["SPAN"] == 8
        model = free["same"]["load_model"]()
        gauge = refined["GaugeFlow"](free)
        check_inputs(gauge, point_replay, ckm)
        tower = free["tower"]
        bands = tower["rank_bounds"](model)
        assert tuple(bands) == gauge.charged["charges"]
        reference = point_replay["bands_as_logs"](bands, gauge.charged["charges"])
        support = gauge.reference_support(model, bands)

        denominator = magnetic["DENOMINATOR"]
        tiles = [(tile, magnetic_gaps[tile]) for tile in representatives]
        tiles += [(((-i-width) % denominator, (-j-width) % denominator, width),
                   magnetic_gaps[i, j, width]) for i, j, width in representatives]
        tiles.sort()
        covered = set()
        strength = arb(0).union(1)
        results = []
        with patch.dict(local["tile_tables"].__globals__, {"SIZE": denominator}):
            for tile, magnetic_gap in tiles:
                cells = magnetic["square_cells"](tile)
                assert not covered.intersection(cells)
                covered.update(cells)
                target = [row[:9] for row in local["tile_tables"](
                    tower, model, bands, [[] for _ in bands], *tile,
                )]
                assert all(len(row) == 9 for row in target)
                rectangle = magnetic["rectangle"](tile)
                proof = exclude(gauge, refined, point_replay, target, reference, support, strength)
                results.append({"rectangle": rectangle, "cells": len(cells), "magnetic_index": 3,
                                "wilson_gap_lower": magnetic_gap,
                                "target_log_mass_e12": [bounds(row) for row in target],
                                **proof})
                print("target", rectangle, "gap e-12", proof["gap_lower_e12"], flush=True)
        assert len(results) == 6 and len(covered) == 272
        control = positive_control(gauge, refined, point_replay, model, strength)

    return {
        "baseline": BASELINE, "magnetic_stdout_sha256": magnetic["MAGNETIC_SHA"],
        "loaded_source_count": len(loaded),
        "loaded_source_sha256": magnetic["digest"](sorted(loaded.items())),
        "angle_denominator": denominator, "reference_turns": "all",
        "parameter_window": ["[-9/20,-2/5]", "[12*log(10),13*log(10)]"],
        "feedback_strength": [0, 1], "interpolation": "t times SM D times current Yukawa traces",
        "yukawa_1tev": point_replay["YUKAWA"], "ckm_angles_and_phase_rad": CKM,
        "ticks_per_unit": TICKS, "steps_per_segment": STEPS,
        "covered_closed_unit_cells": len(covered), "undecided_cells": 0,
        "reference_log_mass_e12": [bounds(row) for row in reference],
        "reference_weighted_support_e12": bounds(support),
        "rectangles": results, "positive_control": control,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_stdout", type=Path, help="fixed magnetic cover stdout")
    args = parser.parse_args()
    print(json.dumps(replay(args.magnetic_stdout), sort_keys=True, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
