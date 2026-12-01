"""Certify all-reference gauge exclusion and both Wilson signs at the crossing."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-free-torus-newton-cover.py":
        "7d1a30149430c13b64bba66fe4fcdf523547c082178bd5b2f96467b22e4b53c4",
    "ch39-quarter-turn-wilson-gap.py":
        "8bf3abecf3cebbeb35d5729da1129c7d79b21fb0de6d0aefe2a873ecbfbec700",
    "ch39-free-torus-magnetic-cover.py":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
}
CELL = (256, 765, 1)
SIZE = 1024
TARGET_TICKS = 16384
TARGET = (4202480, 12538441, 32)
X = Fraction(513, 2)
Y = Fraction(12538457, TARGET_TICKS)
H = Fraction(1, 1024)
MAGNETIC_RADIUS = Fraction(1, 2**20)
REF_SIZE = 512
PROJECTION_SIZE = 128
BOUND_SCALE = 10**12


def source(name):
    path = ROOT/name
    if sha256(path.read_bytes()).hexdigest() != SOURCES[name]:
        raise ValueError(f"{path}: unexpected SHA-256")
    return runpy.run_path(str(path))


def box_coordinates(x0, x1, y0, y1):
    return [[str(x0), str(x1)], [str(y0), str(y1)]]


def gauge_certificate(newton, fixed_report):
    from flint import ctx

    ctx.prec, ctx.threads = 160, 1
    loaded = {}
    with patch.object(runpy, "run_path", newton["source_loader"](loaded)):
        free = runpy.run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
        refined = runpy.run_path(str(ROOT/"ch39-refined-340-gauge.py"))
        assert len(loaded) == 37 and newton["digest"](sorted(loaded.items())) == newton["SOURCE_SHA"]
        report = exclude_gauge(newton, free, refined)
    assert len(loaded) == 37 and newton["digest"](sorted(loaded.items())) == newton["SOURCE_SHA"]
    records = [entry for entry in fixed_report["remaining"] if tuple(entry[0]) == CELL]
    assert len(records) == 1
    report["frozen_cell_record"] = records[0]
    report["public_dependency_list_sha256"] = newton["SOURCE_SHA"]
    return report


def exclude_gauge(newton, free, refined):
    from flint import arb

    model = free["same"]["load_model"]()
    bands = free["tower"]["rank_bounds"](model)
    assert tuple(bands) == tuple(free["CHARGES"])
    flow = newton["flow_with_sensitivities"](refined, free)
    assert all(v >= 0 for row in flow.b for v in row)
    assert all(v >= 0 for matrix in flow.m for row in matrix for v in row)
    assert all(flow.m0[i][j] >= 0 for i, j in product(range(3), repeat=2) if i != j)

    mass_bands = newton["mass_bands"]
    spectral_tools = newton["spectral_tools"]
    size_scope = spectral_tools.__globals__
    with patch.dict(size_scope, {"SIZE": SIZE*TARGET_TICKS}):
        target_bands, target = spectral_tools(free, model, bands, flow.weights)
        target_table = mass_bands(target_bands(TARGET))
    reference_table = mass_bands(bands)
    support = flow.reference_support(model, bands)
    search = newton["Search"](refined, flow, target_bands, target, reference_table, support)
    box = flow.window
    record_box = newton["box_record"]
    result = {"parameter_ticks_per_unit": newton["SCALE"],
              "full_parameter_window_outer": record_box(box),
              "target_ticks": TARGET_TICKS, "target": TARGET,
              "initial_contractions": search.trace}
    for _ in range(8):
        members, box = search.test(TARGET, target_table, [TARGET], box, False)
        if not members:
            return {**result, "reference_trace": [], "unresolved": []}
    result["contracted_window_outer"] = record_box(box)

    jacobian, _ = flow.enclosure(target_table, reference_table, *box, 64)
    preconditioner = refined["preconditioner"](jacobian)
    assert preconditioner is not None
    dot = refined["dot"]
    flow.rows = tuple(tuple(dot(row, col) for col in zip(*flow.rows, strict=True))
                      for row in preconditioner)
    flow.weights = tuple(tuple(dot(row, col) for col in zip(*flow.weights, strict=True))
                         for row in preconditioner)

    # Apply the preconditioner to the projection rows before taking spectral ranges.
    with patch.dict(size_scope, {"SIZE": SIZE*TARGET_TICKS}):
        _, target = spectral_tools(free, model, bands, flow.weights)
        target_score = target.cell(*TARGET)
    with patch.dict(size_scope, {"SIZE": REF_SIZE}):
        reference_bands, fine_projection = spectral_tools(free, model, bands, flow.weights)
    projection = free["SpectralProjection"](model, bands, PROJECTION_SIZE, flow.weights)
    stride = REF_SIZE//PROJECTION_SIZE
    normalizations = tuple(9*arb(32).log()*sum(row) for row in flow.weights)
    hull = refined["hull"]

    @cache
    def reference_score(tile):
        i, j, width = tile
        if width < stride:
            return tuple(a+b for a, b in zip(fine_projection.cell(*tile), normalizations,
                                             strict=True))
        if width == stride:
            return projection.cell(i//stride, j//stride, 1)
        children = (reference_score(child) for child in newton["split"](tile))
        return tuple(hull(column) for column in zip(*children, strict=True))

    trace, pending = [], []
    # Simultaneous reversal preserves each charged spectrum. Closed representatives
    # in this half torus and their reflections cover the reference torus.
    roots = ((0, 0, REF_SIZE//2), (0, REF_SIZE//2, REF_SIZE//2))
    stack = [(tile, box) for tile in reversed(roots)]
    identity = ((1, 0), (0, 1))
    while stack:
        tile, parameter = stack.pop()
        with patch.dict(size_scope, {"SIZE": REF_SIZE}):
            reference = mass_bands(reference_bands(tile))
        score = tuple(a-b for a, b in zip(reference_score(tile), normalizations, strict=True))
        for _ in range(3):
            point = tuple(v.mid() for v in parameter)
            jac, slopes = flow.enclosure(target_table, reference, *parameter, 64)
            offset = newton["taylor_offset"](flow, target_table, reference, point, slopes, dot)
            values = tuple(a+b+12*c for a, b, c in
                           zip(offset, score, target_score, strict=True))
            image, _ = refined["newton"](parameter, point, values, jac, identity)
            parameter_ticks, image_ticks = record_box(parameter), record_box(image)
            trace.append([tile, parameter_ticks, image_ticks])
            gap_ticks = max(max(a[0]-b[1], b[0]-a[1])
                            for a, b in zip(parameter_ticks, image_ticks, strict=True))
            if gap_ticks > 0:
                trace[-1].extend(("excluded", gap_ticks))
                break
            assert all(a.overlaps(b) for a, b in zip(parameter, image, strict=True)), trace[-1]
            narrowed = tuple(a.intersection(b) for a, b in zip(parameter, image, strict=True))
            stalled = all(v.rad() > u.rad()*arb(".85")
                          for v, u in zip(narrowed, parameter, strict=True))
            parameter = narrowed
            trace[-1].append("contracted")
            if stalled:
                break
        if trace[-1][3] == "excluded":
            continue
        if tile[2] > 1:
            stack.extend((child, parameter) for child in reversed(newton["split"](tile)))
        else:
            pending.append([tile, record_box(parameter)])
    return {**result, "reference_grid": REF_SIZE, "reference_half_torus_roots": roots,
            "reference_trace": trace, "unresolved": pending}


def magnetic_certificate(crossing, archive):
    import numpy as np
    from flint import acb_mat, arb, ctx

    ctx.prec, ctx.threads = 128, 1
    data = archive["prepare"](archive["load_magnetic"]())
    matrix = crossing["matrix_at"](data, X, Y)
    _, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
    pivot = 520
    v = acb_mat(vectors[:, pivot:pivot+1].tolist())
    norm, adjoint = crossing["norm"], crossing["adjoint"]
    v = v*(1/norm(v))
    ball = crossing["ball"]
    center_gap = ball(Fraction(1, 100))
    crossing["check_compressed_gap"](matrix, v, vectors, pivot, center_gap)

    horizontal, mixed = Counter(), Counter()
    for i, j, _, p, q in data[2]:
        for station in (i, j):
            horizontal[station] += abs(p)
            mixed[station] += abs(p*q)
    unit_upper = Fraction(710, 113*SIZE)
    alpha_x = ball(max(horizontal.values())*unit_upper)
    beta_xy = ball(max(mixed.values())*unit_upper**2)
    alpha_y = ball(crossing["vertical_norm_bound"](data[2], 1))
    beta_y = ball(crossing["vertical_norm_bound"](data[2], 2))

    h, k = ball(H), ball(MAGNETIC_RADIUS)
    error = ball(crossing["INVERSE_ERROR"])
    movement = alpha_x*k+alpha_y*h
    gap = center_gap-error-movement
    assert gap > 0
    center_image = matrix*v
    a0 = (adjoint(v)*center_image)[0, 0].real
    ay = (adjoint(v)*(crossing["matrix_at"](data, X, Y, derivative=True)*v))[0, 0].real
    coupling = norm(center_image-v*a0)+error+movement
    tilt = coupling/gap
    remainder = error+alpha_x*k+beta_y*h*h/2+coupling*tilt
    derivative = ay-beta_y*h-beta_xy*k-alpha_y*(2*tilt+tilt*tilt)

    # Strict signs at the inner horizontal cuts then hold to the outer edges.
    negative = -(a0-ay*h/2+remainder)
    positive = a0+ay*h/2-remainder
    margins = {"complement_gap": gap, "vertical_scalar_derivative": derivative,
               "negative_scalar": negative, "positive_scalar": positive}
    for label, margin in (("index_3", negative), ("index_2", positive)):
        schur_gap = min(gap.lower(), margin.lower())/(1+tilt)**2
        assert schur_gap > 0
        margins[label+"_schur_gap"] = schur_gap
        margins[label+"_wilson_gap"] = 1/(10+100*(20+400/schur_gap))
    bounds = {key: crossing["lower_ticks"](value) for key, value in margins.items()}
    assert all(value > 0 for key, value in bounds.items() if not key.endswith("_wilson_gap"))
    # Absolute Wilson bounds are smaller than the display scale used for Schur margins.
    wilson = {}
    for key in ("index_3_wilson_gap", "index_2_wilson_gap"):
        ticks = int((margins[key].lower()*10**16).lower().floor().unique_fmpz())
        assert ticks > 0
        wilson[key] = str(Fraction(ticks, 10**16))
        del bounds[key]
    return {
        "horizontal_strip": box_coordinates(X-MAGNETIC_RADIUS, X+MAGNETIC_RADIUS, Y-H, Y+H),
        "index_3_box": box_coordinates(X-MAGNETIC_RADIUS, X+MAGNETIC_RADIUS, Y-H, Y-H/2),
        "index_2_box": box_coordinates(X-MAGNETIC_RADIUS, X+MAGNETIC_RADIUS, Y+H/2, Y+H),
        "crossing_y_open": [str(Y-H/2), str(Y+H/2)],
        "simple_crossing_per_x": True,
        "index_3_area_turns_squared": str(MAGNETIC_RADIUS*H/SIZE**2),
        "complement_inertia": [pivot, matrix.nrows()-1-pivot],
        "bound_scale": BOUND_SCALE, "strict_lower_ticks": bounds,
        "wilson_gap_lower": wilson,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("newton", type=Path, help="Frozen Newton cover JSONL")
    args = parser.parse_args()
    newton = source("ch39-free-torus-newton-cover.py")
    crossing = source("ch39-quarter-turn-wilson-gap.py")
    archive = source("ch39-free-torus-magnetic-cover.py")
    frozen = crossing["fixed_report"](args.newton, crossing["NEWTON_SHA"])
    reps, _, _, _, _ = crossing["candidate_geometry"](frozen, archive["digest"])
    assert CELL[:2] in reps
    i, j, width = TARGET
    assert Fraction(i, TARGET_TICKS) == X-H and Fraction(i+width, TARGET_TICKS) == X+H
    assert Fraction(j, TARGET_TICKS) == Y-H and Fraction(j+width, TARGET_TICKS) == Y+H
    assert CELL[0] < X-H < X+H < CELL[0]+1
    assert CELL[1] < Y-H < Y+H < CELL[1]+1
    assert 0 < MAGNETIC_RADIUS < H

    gauge = gauge_certificate(newton, frozen)
    print(json.dumps({"gauge_certificate": gauge}, separators=(",", ":"), sort_keys=True),
          flush=True)
    assert not gauge["unresolved"], "Incomplete all-reference gauge exclusion"
    magnetic = magnetic_certificate(crossing, archive)
    print(json.dumps({
        "source_sha256": SOURCES, "newton_input_sha256": crossing["NEWTON_SHA"],
        "cell": CELL, "target_units_per_turn": SIZE,
        "gauge_excluded_box": box_coordinates(X-H, X+H, Y-H, Y+H),
        "requested_line": box_coordinates(X, X, Y-H, Y+H),
        "reference_domain_turns": [[0, 1], [0, 1]],
        "closed_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
        "all_reference_gauge_roots": 0, "magnetic_certificate": magnetic,
        "unresolved_scope": {"inside_target_box": [],
                             "within_cell": "closed cell minus gauge_excluded_box"},
    }, separators=(",", ":"), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
