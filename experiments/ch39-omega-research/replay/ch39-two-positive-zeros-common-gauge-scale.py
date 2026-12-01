"""Replay the independent-strength separation of two actual raw-mirror gauge roots."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, ctx


HERE = Path(__file__).resolve().parent
STEM = "ch39-two-positive-zeros-common-gauge-scale"
PUBLIC_COMMIT = "f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b"
MODEL_COMMIT = "b50192c213f2c32407f346ef058373eb3522fc81"
MODEL_DIGEST = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"
EXTRA_SOURCES = {
    "raw-mirror-enriched-4194305-forecast": "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb",
    "all-strength-gauge-root-continuation": "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
    "all-strength-gauge-root-neighborhood": "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
    "raw-mirror-zero-height-entry": "59eb2131242c3a4cb538f6a9f02787c299fa53147398b618935cf04dfd0209ee",
}
REFERENCE = 35
TARGETS = (99596, 4194321)
CUTS = {
    35: (24, (1876945321, 1876945322), (-1, 1)),
    99596: (24, (1252427438599, 1252427438600), (1, -1)),
    4194321: (41, (4918464076523573853, 4918464076523573855), (-1, 1)),
}
STEPS, ROUNDS, SCALE = 4096, 9, 10**12
WEIGHTS = (1, 16)
# The proposed anchors and radii are checked by interval inclusion.
ANCHORS = {
    99596: (("-.4064114", "28.3454115"), ("-.4061201", "28.3398713"), ("-.4058285", "28.3343221")),
    4194321: (("-.4034698", "28.3073548"), ("-.4031771", "28.3017319"), ("-.4028843", "28.2960992")),
}
RADII = {99596: (".0032", ".055"), 4194321: (".0023", ".04")}


def checked_source(sources, stem):
    path = sources / f"ch39-{stem}.py"
    if sha256(path.read_bytes()).hexdigest() != EXTRA_SOURCES[stem]:
        raise ValueError(f"Published SHA-256 mismatch for {path.name}")
    return path


def load_model(sources):
    forecast = run_path(str(checked_source(sources, "raw-mirror-enriched-4194305-forecast")))
    digest = sha256()
    for stem in forecast["PINNED_READOUT_SOURCES"]:
        path = sources / f"ch39-{stem}.py"
        digest.update(path.name.encode("ascii") + b"\0" + sha256(path.read_bytes()).digest())
    if digest.hexdigest() != MODEL_DIGEST:
        raise ValueError("The 44 readout sources do not match the public raw-mirror model.")
    continuation_path = checked_source(sources, "all-strength-gauge-root-continuation")
    checked_source(sources, "all-strength-gauge-root-neighborhood")
    continuation = run_path(str(continuation_path))
    height_entry = run_path(str(checked_source(sources, "raw-mirror-zero-height-entry")))
    return forecast, forecast["Readouts"](sources), continuation, height_entry["Experiment"]


def bounds(value, scale=SCALE):
    scaled = value*scale
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def dot(row, values):
    return sum(a*b for a, b in zip(row, values, strict=True))


def point(texts):
    return tuple(arb(v).mid() for v in texts)


def certify_zero(n, theta):
    power, ticks, signs = CUTS[n]
    with ctx.workprec(192):
        ends = [arb(k)/2**power for k in ticks]
        count = [int(t.zeta_nzeros().unique_fmpz()) for t in ends]
        hardy = [acb(arb(1)/2, t).zeta()*acb(0, theta(t, arb.pi().log())).exp() for t in ends]
        assert count == [n-1, n]
        assert all(z.imag.contains(0) and sign*z.real > 0 for z, sign in zip(hardy, signs, strict=True))
        zero = acb.zeta_zero(n)
        assert zero.real == arb(1)/2 and ends[0] < zero.imag < ends[1]
        return zero.imag, {
            "cut_denominator_power_of_two": power, "cut_ticks": ticks,
            "strip_counts": count, "hardy_Z_signs": signs,
            "hardy_Z_e24": [bounds(z.real, 10**24) for z in hardy],
            "height_ticks_2^-100": bounds(zero.imag, 2**100),
        }


def spectra(model, height):
    result = []
    for charge in model.raw["CHARGES"]:
        links = model.arcs.links(height, charge, raw=True)
        candidates = model.arcs.float_levels(model.arcs.links(height.mid(), charge, raw=True))
        result.append(model.arcs.certify_levels(links, candidates))
    return result


def validated_endpoint(integrator, table, parameters, strength):
    # Reuse the public CKM matrix Taylor integrator with only the gauge trace
    # term rescaled. The Yukawa equations use the resulting gauge trajectory.
    sm = integrator.gauge.flow["sm"]
    with patch.dict(sm, D=[[strength*v for v in row] for row in sm["D"]]):
        return integrator.full_endpoint(table, *parameters)


def fixed_point_image(center, residual, defect, box):
    offsets = [value-base for value, base in zip(box, center, strict=True)]
    return tuple(base-r+dot(row, offsets)
                 for base, r, row in zip(center, residual, defect, strict=True))


def intersect(box, image):
    return tuple(v.intersection(u) for v, u in zip(box, image, strict=True))


def axis_record(w, length, inverse_alpha):
    return {
        "w_e12": bounds(w), "L_e12": bounds(length),
        "Q_GeV": bounds(1000*length.exp(), 1),
        "inverse_alpha_e12": bounds(inverse_alpha),
        "g_e12": bounds((4*arb.pi()/inverse_alpha).sqrt()),
    }


def certify_target(n, model, continuation, integrator, table, thresholds):
    gauge, feedback, refined = model.gauge, model.feedback, model.refined
    strength = arb(0).union(1)

    def coarse_image(box, t):
        return feedback["parameter_image"](gauge, refined, model.point, table, None, None, box, t)

    with patch.dict(feedback["normalized_feedback"].__globals__, STEPS=STEPS):
        outer, necessary = model.raw["constrain_roots"](gauge.window, coarse_image, strength, rounds=ROUNDS)
    assert outer is not None

    center = point(ANCHORS[n][1])
    radii = tuple(arb(v) for v in RADII[n])
    trial = tuple(v+arb(0, r) for v, r in zip(center, radii, strict=True))
    assert model.inside_window(trial)
    assert all(b.contains_interior(v) for b, v in zip(trial, outer, strict=True))

    jacobian = gauge.enclosure(table, None, *trial, 64)
    preconditioner = refined["preconditioner"](jacobian)
    assert preconditioner is not None  # The public routine checks invertibility.
    rows = [tuple(dot(row, col) for col in zip(*gauge.rows, strict=True)) for row in preconditioner]
    profile = continuation["make_profile"](gauge, model.point, table, None, *trial)
    adjoint_row = continuation["adjoint_row"]
    variation = [adjoint_row(gauge, row, trial[0], profile) for row in rows]
    defect = [[int(i == j)-v for j, v in enumerate(derivatives)]
              for i, (derivatives, _) in enumerate(variation)]
    norm = max((sum(abs(v)*weight for v, weight in zip(row, WEIGHTS, strict=True))/weight_i).upper()
               for row, weight_i in zip(defect, WEIGHTS, strict=True))
    assert norm < 1

    at_center = validated_endpoint(integrator, table, center, arb(1)/2)
    residual = [dot(row, at_center)+(strength-arb(1)/2)*derivative
                for row, (_, derivative) in zip(rows, variation, strict=True)]
    image = fixed_point_image(center, residual, defect, trial)
    inward = [[bounds(v.lower()-b.lower())[0], bounds(b.upper()-v.upper())[0]]
              for b, v in zip(trial, image, strict=True)]
    assert all(margin > 0 for pair in inward for margin in pair)
    assert all(b.contains_interior(v) for b, v in zip(trial, image, strict=True))
    # The strict inclusion yields existence for each t. Contraction gives
    # uniqueness here, and the independent coarse cover rules out other roots.
    tube = trial
    for _ in range(ROUNDS):
        tube = intersect(tube, fixed_point_image(center, residual, defect, tube))

    # Apply Cramer's rule to interval mean derivatives along root secants.
    # The same bounds hold for point derivatives where they exist.
    coupling_row = (0, 1, 0)
    root_profile = continuation["make_profile"](gauge, model.point, table, None, *tube)
    ((f1w, f1L), f1t), ((f2w, f2L), f2t), ((aw, aL), at) = [
        adjoint_row(gauge, row, tube[0], root_profile) for row in (*gauge.rows, coupling_row)
    ]
    determinant = f1w*f2L-f1L*f2w
    assert determinant < 0
    dw = (f1L*f2t-f2L*f1t)/determinant
    dL = (f2w*f1t-f1w*f2t)/determinant
    d_inverse_alpha = at+aw*dw+aL*dL
    assert dw > 0 and dL < 0 and d_inverse_alpha > 0

    gradient, _ = adjoint_row(gauge, coupling_row, trial[0], profile)
    endpoints = {}
    for t, proposal in zip((0, 1), (ANCHORS[n][0], ANCHORS[n][2]), strict=True):
        p0 = point(proposal)
        assert all(axis.contains_interior(v) for axis, v in zip(trial, p0, strict=True))
        a0 = validated_endpoint(integrator, table, p0, arb(t))
        # Recenter once using the point preconditioner, then certify the
        # endpoint with the same full-parameter Jacobian enclosure.
        p0 = tuple((base-dot(row, a0)).mid() for base, row in zip(p0, rows, strict=True))
        assert all(axis.contains_interior(v) for axis, v in zip(trial, p0, strict=True))
        a0 = validated_endpoint(integrator, table, p0, arb(t))
        values = [dot(row, a0) for row in rows]
        box = tube
        for _ in range(ROUNDS):
            box = intersect(box, fixed_point_image(p0, values, defect, box))
        offset = (box[0]-p0[0], box[1]-p0[1])
        common = a0[1]+dot(gradient, offset)
        assert common > 0
        endpoints[t] = (box[0], box[1], common)

    record = {
        "target": n, "thresholds": thresholds, "necessary_all_roots": necessary,
        "brouwer_trial_box_e12": [bounds(v) for v in trial],
        "brouwer_image_e12": [bounds(v) for v in image],
        "brouwer_inward_margins_lower_e12": inward,
        "contraction_upper_e12": bounds(norm)[1], "parameter_norm_weights": WEIGHTS,
        "count_per_strength": 1, "all_strengths_tube_e12": [bounds(v) for v in tube],
        "secant_bounds_e12": {"det_mean_dF_dp": bounds(determinant), "dw_dt": bounds(dw),
                             "dL_dt": bounds(dL), "d_inverse_alpha_dt": bounds(d_inverse_alpha)},
        "endpoints": {t: axis_record(*state) for t, state in endpoints.items()},
        "all_strengths_range": axis_record(endpoints[0][0].union(endpoints[1][0]),
                                           endpoints[1][1].union(endpoints[0][1]),
                                           endpoints[0][2].union(endpoints[1][2])),
    }
    return endpoints, record


def compare(first, second):
    # t=1 and u=0 minimize the energy gap, energy ratio and reverse w gap.
    high_w, low_L, _ = first[1]
    low_w, high_L, _ = second[0]
    min_inverse_first, max_inverse_second = first[0][2], second[1][2]
    ratio = (low_L-high_L).exp()
    energy_gap = 1000*(low_L.exp()-high_L.exp())
    inverse_gap = min_inverse_first-max_inverse_second
    g_gap = (4*arb.pi()/max_inverse_second).sqrt()-(4*arb.pi()/min_inverse_first).sqrt()
    assert ratio > 1 and energy_gap > 0 and low_w-high_w > 0 and inverse_gap > 0 and g_gap > 0
    return {
        "independent_strength_square": [[0, 1], [0, 1]],
        "inf_Q_99596_minus_Q_4194321_GeV": bounds(energy_gap, 1),
        "inf_Q_99596_over_Q_4194321_e12": bounds(ratio),
        "inf_L_99596_minus_L_4194321_e12": bounds(low_L-high_L),
        "inf_w_4194321_minus_w_99596_e12": bounds(low_w-high_w),
        "minimizers_Q_ratio_L_and_w_t_u": [1, 0],
        "inf_inverse_alpha_99596_minus_inverse_alpha_4194321_e12": bounds(inverse_gap),
        "inf_g_4194321_minus_g_99596_e12": bounds(g_gap),
        "minimizer_inverse_alpha_and_g_t_u": [0, 1],
    }


def replay(sources):
    ctx.prec, ctx.threads = 160, 1
    forecast, model, continuation, endpoint_class = load_model(sources)
    # Supply the initial data used by its endpoint method. The source class's
    # constructor sets up the separate smooth-to-actual height experiment.
    integrator = object.__new__(endpoint_class)
    integrator.gauge, integrator.point = model.gauge, model.point
    a, b, c, delta = [arb(v) for v in model.feedback["CKM"]]
    ckm = model.load("flavour-symmetry-gap")["ckm"]
    integrator.mixing_ball = acb_mat(ckm(a.sin(), b.sin(), c.sin(), delta))

    assert model.arcs.first_pole > model.raw["HEAVY_TEST"]
    zeros, levels, logs = {}, {}, {}
    for n in (REFERENCE, *TARGETS):
        height, zeros[n] = certify_zero(n, forecast["theta"])
        levels[n] = spectra(model, height)
        logs[n] = [[v.log()/2-arb(32).log() for v in row] for row in levels[n]]
        zeros[n]["per_charge_light_eigenvalues_e12"] = [
            [bounds(v) for v in row] for row in levels[n]
        ]
    results, records = [], []
    for n in TARGETS:
        table, thresholds = model.raw["threshold_table"](model.gauge, logs[REFERENCE], logs[n])
        result, record = certify_target(n, model, continuation, integrator, table, thresholds)
        results.append(result)
        records.append(record)
    return {
        "format": STEM+"/v1", "public_sources_commit": PUBLIC_COMMIT,
        "readout_model_commit": MODEL_COMMIT, "readout_bundle_sha256": MODEL_DIGEST,
        "precision_bits": 160, "zero_cut_precision_bits": 192,
        "coarse_steps_per_segment": STEPS, "coarse_image_rounds": ROUNDS,
        "adjoint_steps_per_segment": continuation["STEPS"], "reference_index": REFERENCE,
        "target_copies": 12, "charges": model.raw["CHARGES"], "zero_cuts_and_arc_spectra": zeros,
        "closed_window_e12": [bounds(v) for v in model.gauge.window], "targets": records,
        "comparison": compare(*results),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=HERE,
                        help="directory of the pinned public replay sources")
    args = parser.parse_args()
    report = replay(args.sources.resolve())
    print(json.dumps(report, ensure_ascii=True, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
