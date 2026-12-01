"""Certify projected gauge-root derivatives at the public continuous triple."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
import json
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, arb_mat, ctx

PIN = "6389f53789bf6c134d7a56dc4dbccfd5ea3fc121"
TRIPLE = "ch39-two-target-full-gauge-triple-reference-domain.py"
PAIRED = "ch39-actual-reference-common-scale-and-threshold.py"
DIGESTS = {
    TRIPLE: "4a7fbccb36c7f8bace54ac0e916edc65408f81eeb3a3fe51fa0921909d7fcea1",
    PAIRED: "b6ca59c22d1a58ae48e1093a58443cd04148951a685e4b324c99cd8c966a02f7",
}
NAMES = ("w", "L", "inverse_alpha")
PAIRS = ((0, 1), (0, 2), (1, 2))
SCALE = 10**12


def dot(row, values):
    return sum(a*b for a, b in zip(row, values, strict=True))


def outward_interval(endpoints):
    lo, hi = endpoints
    return (arb(lo)/SCALE).union(arb(hi)/SCALE)


def encode(values, scale=SCALE):
    return [[int((v*scale).lower().floor().unique_fmpz()),
             int((v*scale).upper().ceil().unique_fmpz())] for v in values]


def checked_run(sources, name):
    path = sources/name
    assert sha256(path.read_bytes()).hexdigest() == DIGESTS[name], name
    return run_path(str(path))


def checked_triple(public, sources):
    with redirect_stdout(StringIO()) as captured:
        public["replay"](sources)
    record = json.loads(captured.getvalue())
    assert record["certified"]
    assert record["fixed_actual_reference"] == 132 and record["targets"] == [99596, 4194321]
    assert record["fixed_strength"] == "0.77845"
    return record


def actual_logs(public, paired, seed, forecast, model):
    logs, certificates = {}, {}
    for number in (132, 99596, 4194321):
        height, certificates[number] = public["actual_zero"](seed, forecast, number)
        bands = paired["refined_spectra"](model, height, seed["spectra"])
        logs[number] = public["logarithms"](bands)
    return logs, certificates


def refine_levels(arcs, certify, links, candidates):
    levels = certify(links, candidates)
    bounds = []
    for rank, level in enumerate(levels):
        lo, hi = level.lower(), level.upper()
        assert (arcs.count(lo, links), arcs.count(hi, links)) == (rank, rank+1)
        while hi-lo > arb("1e-27"):
            middle = ((lo+hi)/2).mid()
            count = arcs.count(middle, links)
            assert count in (rank, rank+1)
            if count == rank:
                lo = middle
            else:
                hi = middle
        bounds.append(lo.union(hi))
    return bounds


def reference_spectrum(public, model, phase):
    arcs = model.arcs
    certify = arcs.certify_levels

    def refined(links, candidates):
        return refine_levels(arcs, certify, links, candidates)

    with patch.object(arcs, "certify_levels", side_effect=refined):
        logs, _ = public["reference_spectrum"](model, phase)
    return logs


def make_table(model, ref, target):
    return model.raw["threshold_table"](model.gauge, ref, target)[0]


def tighten_triple(public, paired, record, model, integrator, table_a, target_b):
    root = tuple(map(outward_interval, record["root_e12"]))
    trial = tuple(arb(center).mid()+public["symmetric"](arb(radius))
                  for center, radius in zip(public["CENTER"], public["RADII"], strict=True))
    assert all(outer.contains_interior(inner) for outer, inner in zip(trial, root, strict=True))
    # The pinned defect bounds the derivative of its fixed point map on trial.
    # Recenter the same map at each new midpoint and intersect, retaining its root.
    defect = arb_mat([[outward_interval(bounds) for bounds in row]
                      for row in record["defect_e12"]])
    preconditioner = arb_mat([[arb(x).mid() for x in row] for row in public["PRECONDITIONER"]])
    strength_a = arb(public["FIRST_STRENGTH"])
    for _ in range(8):
        w, length, strength_b, u, v = center = tuple(x.mid() for x in root)
        table_b = make_table(model, reference_spectrum(public, model, (u, v)), target_b)
        a = paired["endpoints"](integrator, table_a, (w, length), strength_a, degree=32)
        b = paired["endpoints"](integrator, table_b, (w, length), strength_b, degree=32)
        residual = [*(dot(row, a) for row in model.gauge.rows),
                    *(dot(row, b) for row in model.gauge.rows), a[1]-b[1]]
        offset = arb_mat([[x-mid] for x, mid in zip(root, center, strict=True)])
        correction = (defect*offset-preconditioner*arb_mat([[r] for r in residual])).entries()
        root = tuple(x.intersection(mid+d)
                     for x, mid, d in zip(root, center, correction, strict=True))
    return root


def root_tangent(flow, integrator, table, box, strength):
    endpoint = flow(integrator, table, (*box, strength)).endpoint()
    rows = integrator.gauge.rows
    # Differentiate the two gauge residuals and a single inverse coupling.
    diff = [[dot(row, [v.partials[k] for v in endpoint]) for k in range(3)]
            for row in (*rows, (0, 1, 0))]
    jacobian = arb_mat([row[:2] for row in diff[:2]])
    assert jacobian.det() < 0
    wp, lp = (-jacobian.solve(arb_mat([[row[2]] for row in diff[:2]]))).entries()
    return (wp, lp, dot(diff[2], (wp, lp, 1))), diff, jacobian.det()


def projected_jacobians(tangent_a, tangent_b):
    records = {}
    for (i, j), sign in zip(PAIRS, (1, -1, 1), strict=True):
        matrix = arb_mat([[tangent_a[k], -tangent_b[k]] for k in (i, j)])
        determinant = matrix.det()
        assert sign*determinant > 0
        records[f"{NAMES[i]},{NAMES[j]}"] = {
            "entries_e12": [encode(row) for row in matrix.tolist()],
            "determinant_e15": encode([determinant], 10**15)[0],
        }
    return records


def exclude_trial_phase(public, triple, arcs, refined):
    # For a lift in the trial phase box, the pinned winding search covers k.
    # Its integer separation at the root extends over the whole box by
    # bounding the variation of the second winding at fixed k.
    u, v = [arb(center).mid()+public["symmetric"](arb(radius))
            for center, radius in zip(public["CENTER"][3:], public["RADII"][3:], strict=True)]
    theta = arcs.model["theta"]
    ratio = (theta(804)-theta(244))/(theta(724)-theta(244))
    u0, v0 = refined[3:]
    motion = 2*(abs(ratio)*abs(u-u0)+abs(v-v0))
    winding = triple["actual_reference_height_exclusion"]
    margin = arb(winding["min_distance_to_second_integer_winding_lower_e12"])/SCALE
    assert motion < margin
    return {
        "height_cap": winding["height_cap"],
        "native_turn_trial_box_outer_e12": encode((u, v)),
        "first_windings_checked": winding["first_windings_checked"],
        "second_winding_motion_upper_e12": encode((motion,))[0][1],
        "integer_gap_lower_e12": encode((margin-motion,))[0][0],
    }


def replay(sources):
    ctx.prec, ctx.threads = 160, 1
    public = checked_run(sources, TRIPLE)
    paired = checked_run(sources, PAIRED)
    triple = checked_triple(public, sources)
    forecast, model, seed, _, integrator, _ = public["load_public"](sources)
    logs, certificates = actual_logs(public, paired, seed, forecast, model)
    table_a = make_table(model, logs[132], logs[99596])
    w, length, t, u, v = refined = tighten_triple(
        public, paired, triple, model, integrator, table_a, logs[4194321])
    box = (w, length)
    strengths = (arb(public["FIRST_STRENGTH"]), t)
    phase_logs = reference_spectrum(public, model, (u, v))
    tables = [table_a, make_table(model, phase_logs, logs[4194321])]
    inside_window = all(window.contains_interior(x)
                        for window, x in zip(model.gauge.window, box, strict=True))
    assert inside_window and all(0 < strength < 1 for strength in strengths)
    event_gaps = [public["event_order"](model.gauge, table, *box) for table in tables]
    tangents, jacobians, gauge_determinants = zip(*(
        root_tangent(paired["ValidatedFlow"], integrator, table, box, strength)
        for table, strength in zip(tables, strengths, strict=True)), strict=True)
    full = triple["third_residual_when_w_L_match"]
    triple_phase_det = outward_interval(
        full["det_d_second_gauge_and_third_residuals_d_t_u_v_e12"])
    assert triple_phase_det < 0
    phase_exclusion = exclude_trial_phase(public, triple, model.arcs, refined)
    assert triple["common_inverse_alpha_e12"][0] > 0
    print(json.dumps({
        "base_commit": PIN, "certified": True, "direct_sources_sha256": DIGESTS,
        "triple_certificate_sources": triple["sources"],
        "triple_root_e12": triple["root_e12"],
        "refined_triple_root_e18": encode(refined, 10**18),
        "common_inverse_alpha_e12": triple["common_inverse_alpha_e12"],
        "targets": public["TARGETS"], "fixed_reference": public["REFERENCE"],
        "first_strength": public["FIRST_STRENGTH"],
        "zero_certificates": certificates,
        "gauge_root_determinants_e12": encode(gauge_determinants),
        "ordered_event_gap_lower_e12": [encode((gap,))[0][0] for gap in event_gaps],
        "det_d_second_gauge_and_third_residuals_d_t_u_v_e12": encode((triple_phase_det,))[0],
        "trial_phase_height_exclusion": phase_exclusion,
        "tangents_e12": [encode(tangent) for tangent in tangents],
        "endpoint_derivative_e12": [[encode(row) for row in rows] for rows in jacobians],
        "projections": projected_jacobians(*tangents),
    }, sort_keys=True, separators=(",", ":"), allow_nan=False))


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    replay(parser.parse_args().sources.resolve())


if __name__ == "__main__":
    main()
