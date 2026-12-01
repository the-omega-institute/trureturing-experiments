"""Post-reveal replay of the absolute height, native F1, and reference gauge domain."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import acb, acb_mat, arb, ctx

STEM = "ch39-heldout-16802803-reference-domain"
PREFIX = "experiments/ch39-omega-research/replay"
HERE = Path(__file__).resolve()
PUBLIC = "4b1b1a102fc71ac81676f2de4bc19a0cbce30aa9"
FLOW = "6edf5566588be9ca9dcd5e777754fe4c7469c9df"
FORECAST = "5dbf91f0ee138d12579682dc3aa74ed8686e006c"
DOMAIN_FILE = "ch39-two-target-reference-existence-domain.py"
FLOW_FILE = "ch39-two-zero-paired-flow-reference-residual.py"
ARC_FILE = "ch39-two-zero-one-loop-reference-cancellation.py"
FORECAST_FILE = "ch39-ranked-saddle-16777217-enriched-forecast.json"
SOURCES = {
    DOMAIN_FILE: (PUBLIC, "1bc900f4a34b7b74c148929d9e9d84351917b04f60f19e0130da80a41090ac79"),
    FLOW_FILE: (FLOW, "5b4df9513e8734b9acb7a7c6d12344b8c16bbedd1d7a44b4b80023361bdf36ef"),
    ARC_FILE: (FLOW, "bd85ac083c03f00698e568d971bd8665962236f97444c8690dd902dc942bf252"),
    FORECAST_FILE: (FORECAST, "115f584eff385af681a993bcc49f6f56c5fbf323b12dc251b035f4587c8205ff"),
}
TARGET, REFERENCE = 16802803, 35
TARGET_CUT = (40, (8883550043018147478, 8883550043018147479), (-1, 1))
RECTANGLE = (("-.425", "-.40001"), ("28.12", "28.62"))


def read_sources(repository, scratch):
    for name, (commit, digest) in SOURCES.items():
        content = check_output(["git", "-C", str(repository), "show", f"{commit}:{PREFIX}/{name}"])
        if sha256(content).hexdigest() != digest:
            raise ValueError(f"Published SHA-256 mismatch for {name}")
        (scratch / name).write_bytes(content)


def forecast_labels(scratch):
    report = json.loads((scratch / FORECAST_FILE).read_bytes())
    assert len(report["rows"]) == 24
    wanted = {TARGET: (1, 3, 1), 16801540: (1, 2, 0)}
    labels = {row["n"]: tuple(row["native"][k] for k in ("gauge", "F1", "joint"))
              for row in report["rows"] if row["n"] in wanted}
    assert labels == wanted
    return labels


def magnetic_certificate(seed, forecast, model, height):
    # The height ball itself enters the phase exponent. No prediction word is used.
    with ctx.workprec(128):
        mag = SimpleNamespace(**model.load("fifth-root-index-torus"))
        scanner = forecast["selected_functions"](
            model.sources / "ch39-free-reference-candidate-magnetic-index.py",
            ("prepare", "certify"), {**model.magnetic_bindings, "mag": mag},
        )
        turns = tuple(height*slope/(2*arb.pi()) for slope in model.slopes)
        reduced = tuple(turn-turn.floor().unique_fmpz() for turn in turns)
        result = scanner["certify"](scanner["prepare"](), tuple(2*arb.pi()*t for t in reduced))
        assert result["status"] == "invertible"
        assert (result["negative"], result["positive"], result["I"]) == (521, 515, 3)
        assert result["wilson_ticks"] > 0
        # Each free momentum fiber has two modes of each sign. The inertia
        # shift equals the signed change in the 1036-dimensional compression.
        assert mag.N == 13
        free_per_sign = 2*mag.N**4
        schur_free_per_sign = (result["negative"]+result["positive"])//2
        wilson_negative = free_per_sign+result["negative"]-schur_free_per_sign
        wilson_positive = free_per_sign+result["positive"]-schur_free_per_sign
        assert wilson_negative-free_per_sign == result["I"]
        return {
            "clock_turns_mod_1_e12": [seed["bounds"](v) for v in reduced],
            "schur_inertia_negative_positive": [result["negative"], result["positive"]],
            "full_inertia_zero_negative_positive": [0, wilson_negative, wilson_positive],
            "schur_gap_lower_e12": result["schur_ticks"],
            "wilson_gap_lower_e12": result["wilson_ticks"],
            "F1": result["I"],
        }


def spectral_domain(seed, model, domain, native):
    arcs = model.arcs
    charges = tuple(model.raw["CHARGES"])
    assert charges == domain["CHARGES"]
    assert native.weights.keys() == arcs.weights.keys()
    assert all(a.overlaps(b) for a, b in zip(native.potential, arcs.potential, strict=True))
    assert all(value.overlaps(arcs.weights[d]) for d, value in native.weights.items())
    for (i, j, d, link), (a, b, c, other) in zip(native.edges, arcs.edges, strict=True):
        assert (i, j, d) == (a, b, c) and link.overlaps(other)
    for d, coefficients in arcs.coefficients.items():
        assert all((native.mirrors[d]**q).real.overlaps(coefficients[q]) for q in charges)
    _, _, comparison = native.check_all_phases()
    pencils = [domain["LightPencil"](arcs, q) for q in charges]
    bands, corrections, certificates = [], [], []
    for pencil, floor in zip(pencils, domain["DETERMINANT_FLOORS"], strict=True):
        cover, margins = domain["closed_cover"](
            lambda i, j, n: [pencil.determinant_cell(i, j, n, 1)-floor], 12)
        rank_bands, correction = pencil.rank_bands(floor)
        bands.append(rank_bands)
        corrections.append(correction)
        certificates.append({
            **cover, "determinant_floor": floor, "margin_lower_e12": seed["bounds"](margins[0])[0],
            "arc_energy_bands_e12": [seed["bounds"](v) for v in rank_bands],
            "log_product_correction_e12": seed["bounds"](correction),
        })
    return pencils, domain["to_logs"](bands), corrections, {
        "all_phase_arc_comparison": comparison, "per_charge": dict(zip(charges, certificates)),
    }


def make_integrator(model, scratch):
    endpoint = run_path(str(scratch / "ch39-raw-mirror-zero-height-entry.py"))["Experiment"]
    integrator = object.__new__(endpoint)
    integrator.gauge, integrator.point = model.gauge, model.point
    a, b, c, delta = map(arb, model.feedback["CKM"])
    integrator.mixing_ball = acb_mat(model.load("flavour-symmetry-gap")["ckm"](
        a.sin(), b.sin(), c.sin(), delta))
    return integrator


def shift_gradient(w):
    return (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)


def secant_certificate(seed, model, peer, target):
    flow = model.gauge
    dot, hull = peer["dot"], peer["hull"]
    reference = peer["global_reference"](model.arcs, model.raw["CHARGES"], model.raw["HEAVY_TEST"])
    table, thresholds = model.raw["threshold_table"](flow, reference, target)
    p1, p2 = flow.rows
    rows = (p1, tuple(b-a/8 for a, b in zip(p1, p2, strict=True)))
    columns, floors = [], []
    w_face, length_face = model.true_faces
    for w in peer["parameter_intervals"](*w_face, peer["W_PARTS"]):
        for length in peer["parameter_intervals"](*length_face, peer["L_PARTS"]):
            data = peer["profile"](model, table, w, length, peer["STEPS"])
            floors.append(data[4])
            derivatives = []
            for row in rows:
                _, weighted, _, dL = peer["adjoint"](flow, row, reference, target, data)
                beta = [dot(row, b) for b in flow.b]
                dw = dot(shift_gradient(w), [117*b+c for b, c in zip(beta, weighted, strict=True)])
                derivatives.extend((dw, dL))
            columns.append(derivatives)
    a, b, c, d = [hull(column) for column in zip(*columns, strict=True)]
    determinant = a*d-b*c
    assert determinant < 0
    bounds = seed["bounds"]
    return {
        "rows": ["P1", "P2-P1/8"],
        "partition": [peer["W_PARTS"], peer["L_PARTS"]],
        "steps_per_segment": peer["STEPS"],
        "minimum_inverse_coupling_lower_e12": bounds(min(floors))[0],
        "thresholds": thresholds, "jacobian_row_major_e12": [bounds(v) for v in (a, b, c, d)],
        "mean_jacobian_determinant_e12": bounds(determinant),
        "max_roots_in_closed_window_per_reference_per_strength": 1,
    }


def face_data(seed, model, peer, domain, integrator, reference, bands, target):
    flow = model.gauge
    dot, hull, interval = peer["dot"], peer["hull"], domain["interval"]
    p1, p2 = flow.rows
    rows = (tuple(a-b/40 for a, b in zip(p1, p2, strict=True)), p2)
    baseline, _ = model.raw["threshold_table"](flow, reference, target)
    wide, _ = model.raw["threshold_table"](flow, bands, target)
    differences = [[a-b for a, b in zip(span, start, strict=True)]
                   for span, start in zip(bands, reference, strict=True)]
    rectangle = tuple(tuple(map(arb, pair)) for pair in RECTANGLE)
    records = []
    for axis, side, sign in domain["SIGNED_FACES"]:
        row = rows[axis]
        beta = [dot(row, b) for b in flow.b]
        varying = 1-axis
        parts = 16 if (axis, side) == (0, 1) else 1
        lo, hi = rectangle[varying]
        for k in range(parts):
            inputs = [None, None]
            inputs[axis] = rectangle[axis][side]
            inputs[varying] = interval(lo+(hi-lo)*k/parts, lo+(hi-lo)*(k+1)/parts)
            center = [v.mid() for v in inputs]
            center[axis] = inputs[axis]
            anchor = seed["validated_endpoint"](integrator, baseline, center, arb(1))
            data = peer["profile"](model, wide, *inputs, domain["STEPS"])
            # Request both sets of responses, keeping the one-loop part separate.
            responses, _, ds, dl = peer["adjoint"](
                flow, row, [[] for _ in beta],
                [a+b for a, b in zip(bands, target, strict=True)], data)
            dw = dot(shift_gradient(inputs[0]), [
                117*b+sum(v[:9])+12*sum(v[9:]) for b, v in zip(beta, responses, strict=True)])
            ref_responses = [v[:9] for v in responses]
            centers = [hull(v).mid() for v in ref_responses]
            coefficients = [b+c for b, c in zip(beta, centers, strict=True)]
            remainder = sum(dot([r-c for r in v], d)
                            for v, c, d in zip(ref_responses, centers, differences, strict=True))
            assert ds > 0
            strength_shift = interval(-ds.upper(), 0)
            fixed = dot(row, anchor)+(dw, dl)[varying]*(inputs[varying]-center[varying])+strength_shift
            records.append({
                "axis": axis, "side": side, "part": [k, parts], "sign": sign,
                "fixed": fixed, "base": fixed+remainder, "coefficients": coefficients,
                "inverse_coupling_floor": data[4], "strength_derivative": ds,
            })
    return records


def existence_certificate(seed, model, peer, domain, pencils, corrections, reference, faces):
    bounds, dot, interval = seed["bounds"], peer["dot"], domain["interval"]
    charges = model.raw["CHARGES"]
    offsets = [9*arb(32).log()+sum(row) for row in reference]
    assert model.inside_window(tuple(interval(*pair) for pair in RECTANGLE))
    fixed = [face["sign"]*face["fixed"] for face in faces]
    assert all(v > 0 for v in fixed)

    def cell_faces(i, j, n):
        changes = []
        for pencil, q, floor, offset, correction in zip(
                pencils, charges, domain["DETERMINANT_FLOORS"], offsets, corrections, strict=True):
            bound = pencil.determinant_cell(i, j, n, q)
            positive = interval(max(arb(floor), bound.lower()), bound.upper())
            assert positive > 0
            changes.append(positive.log()/2-offset+correction)
        return [face["sign"]*(face["base"]+dot(face["coefficients"], changes)) for face in faces]

    cover, margins = domain["closed_cover"](cell_faces, 12)
    distances = [[bounds(arb(a)-lo)[0], bounds(hi-arb(b))[0]]
                 for (a, b), (lo, hi) in zip(RECTANGLE, model.true_faces, strict=True)]
    assert min(v for pair in distances for v in pair) > 0
    return {
        "inner_rectangle": RECTANGLE, "closed_window_face_root_distances_lower_e12": distances,
        "reference_cover": {**cover, "coordinate": "squared clock turns modulo 1", "lifts_per_cell": 4},
        "faces": [
            {key: face[key] for key in ("axis", "side", "part", "sign")}
            | {"fixed_reference_35_margin_lower_e12": bounds(fixed_margin)[0],
               "all_references_margin_lower_e12": bounds(margin)[0],
               "inverse_coupling_floor_lower_e12": bounds(face["inverse_coupling_floor"])[0],
               "strength_derivative_e12": bounds(face["strength_derivative"])}
            for face, fixed_margin, margin in zip(faces, fixed, margins, strict=True)
        ],
        "minimum_fixed_reference_35_margin_lower_e12": min(bounds(v)[0] for v in fixed),
        "minimum_all_references_margin_lower_e12": min(bounds(v)[0] for v in margins),
        "roots_in_original_open_window_per_reference_per_strength": 1,
        "roots_on_original_boundary_per_reference_per_strength": 0,
    }


def replay(repository, scratch):
    read_sources(repository, scratch)
    domain = run_path(str(scratch / DOMAIN_FILE))
    peer = run_path(str(scratch / FLOW_FILE))
    spectral = run_path(str(scratch / ARC_FILE))
    labels = forecast_labels(scratch)
    seed, forecast, model = peer["public_model"](repository, scratch)
    cuts = seed["certify_zero"].__globals__["CUTS"]
    with patch.dict(cuts, {TARGET: TARGET_CUT}):
        height, target_guard = seed["certify_zero"](TARGET, forecast["theta"])
        ref_height, ref_guard = seed["certify_zero"](REFERENCE, forecast["theta"])
    target_spectrum = seed["spectra"](model, height)
    ref_spectrum = seed["spectra"](model, ref_height)
    target = domain["to_logs"](target_spectrum)
    reference = domain["to_logs"](ref_spectrum)
    pencils, bands, corrections, arc_proof = spectral_domain(seed, model, domain, spectral["NativeArcs"]())
    integrator = make_integrator(model, scratch)
    faces = face_data(seed, model, peer, domain, integrator, reference, bands, target)
    existence = existence_certificate(seed, model, peer, domain, pencils, corrections, reference, faces)
    uniqueness = secant_certificate(seed, model, peer, target)
    magnetic = magnetic_certificate(seed, forecast, model, height)
    return {
        "format": STEM+"/v1", "stage": "post-reveal robustness test", "target_index": TARGET,
        "forecast_labels_gauge_F1_joint": labels, "reference_index": REFERENCE,
        "feedback_strength": [0, 1], "tower_copies_target_reference": [12, 1],
        "window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
        "native_wilson": {"winding": 1, "mass": "139/40", **magnetic},
        "absolute_height_witnesses": {TARGET: target_guard, REFERENCE: ref_guard},
        "charge_order": model.raw["CHARGES"],
        "point_energies_e12": {
            n: [[seed["bounds"](v) for v in row] for row in spectrum]
            for n, spectrum in ((REFERENCE, ref_spectrum), (TARGET, target_spectrum))
        },
        "all_phase_spectrum": arc_proof,
        "gauge_existence": existence, "gauge_uniqueness": uniqueness,
        "source_sha256": {
            path.name: {"commit": SOURCES.get(path.name, (peer["PIN"],))[0],
                        "sha256": sha256(path.read_bytes()).hexdigest()}
            for path in sorted(scratch.iterdir()) if path.is_file()
        },
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=HERE.parents[3])
    parser.add_argument("--scratch", type=Path)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    with TemporaryDirectory(prefix=STEM+"-", dir=args.scratch) as directory:
        result = replay(args.repository, Path(directory).resolve())
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
