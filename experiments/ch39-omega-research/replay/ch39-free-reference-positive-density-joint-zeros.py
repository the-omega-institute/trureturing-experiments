"""Certify an open target rectangle with native F1=3 and a free-reference gauge root."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import prod
import json
import os
from pathlib import Path
import re
from runpy import run_path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import arb, ctx

STEM = "ch39-free-reference-positive-density-joint-zeros"
PUBLIC = "4b1b1a102fc71ac81676f2de4bc19a0cbce30aa9"
TUBE = "090fa1fd2e3da66e5de5baa1e65de30a593a7d44"
BOX = "c174b03b1c2f1867a9133181c8a1d6aec83cf72c"
FLOW = "6edf5566588be9ca9dcd5e777754fe4c7469c9df"
PREFIX = "experiments/ch39-omega-research/replay"
SOURCES = {
    "ch39-two-target-reference-existence-domain.md": (
        PUBLIC, "4b4da809d9fb8428e966967044abe6d10ca26e6ae67992f316adca17804877cc"),
    "ch39-two-target-reference-existence-domain.py": (
        PUBLIC, "1bc900f4a34b7b74c148929d9e9d84351917b04f60f19e0130da80a41090ac79"),
    "ch39-99596-joint-phase-tube-density.md": (
        TUBE, "df7fb72f47288769a109027a7a378f0f911b1dccf615609a7cbdc7aec2516d38"),
    "ch39-raw-mirror-gauge-density-at-99596.md": (
        BOX, "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171"),
    "ch39-raw-mirror-gauge-density-at-99596.py": (
        BOX, "131c493679be65f80b275ce64375897588751684494d41b3860665d4e9c96382"),
    "ch39-six-magnetic-box-frequency.md": (
        BOX, "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84"),
    "ch39-two-zero-paired-flow-reference-residual.py": (
        FLOW, "5b4df9513e8734b9acb7a7c6d12344b8c16bbedd1d7a44b4b80023361bdf36ef"),
}
TARGET = 99596
COPIES = 12
SCALE = 10**12


def read_sources(repository, scratch):
    for name, (commit, digest) in SOURCES.items():
        content = check_output(["git", "-C", str(repository), "show", f"{commit}:{PREFIX}/{name}"])
        if sha256(content).hexdigest() != digest:
            raise ValueError(f"Published source mismatch: {name}")
        (scratch / name).write_bytes(content)


def target_box(seed, model, box_proof, height):
    bounds = seed["bounds"]
    edges = box_proof["BOXES"][TARGET]
    denominator = box_proof["DIVISOR"]
    endpoints = [[arb(x)/denominator for x in pair] for pair in edges]
    turns = [height*slope/(2*arb.pi()) for slope in model.slopes]
    lifts = [int(turn.floor().unique_fmpz()) for turn in turns]
    position = [turn-lift for turn, lift in zip(turns, lifts, strict=True)]
    assert all(0 < lo < x < hi < 1 for (lo, hi), x in zip(endpoints, position, strict=True))
    max_offsets = [max((x-lo).upper(), (hi-x).upper())
                   for (lo, hi), x in zip(endpoints, position, strict=True)]
    angles = tuple(2*arb.pi()*x for x in position)
    distances = dict(zip(box_proof["CHORDS"], (2*arb.pi()*v for v in max_offsets), strict=True))
    angle_box = tuple(2*arb.pi()*lo.union(hi) for lo, hi in endpoints)
    widths = [Fraction(hi-lo, denominator) for lo, hi in edges]
    area = prod(widths)
    assert area > 0
    geometry = {
        "coordinate_chords": box_proof["CHORDS"],
        "open_rectangle_endpoints_numerators": edges,
        "denominator": denominator,
        "dyadic_center_turns": [str(Fraction(lo+hi, 2*denominator)) for lo, hi in edges],
        "radii_turns": [str(width/2) for width in widths],
        "zero_phase_lifts": lifts,
        "zero_phase_turns_e12": [bounds(x) for x in position],
        "zero_to_box_radians_upper_e12": [bounds(x)[1] for x in distances.values()],
        "haar_area": str(area),
        "boundary_haar_area": "0",
        "witness_boundary_index_density": "0",
    }
    return geometry, angles, angle_box, distances


def mass_changes(model, box_proof, height, angle_box, distances):
    logs, spectra = box_proof["raw_spectrum"](model.raw, model.arcs, height, distances, angle_box)
    # Both energies are in the widened band and separated by at most eta_q.
    changes = []
    for record in spectra:
        eta = arb(record["energy_motion_upper_e12"])/SCALE
        bands = record["angle_box_energies_e12"]
        assert all(lo > 0 for lo, _ in bands)
        changes.append([eta/(2*(arb(lo)/SCALE)) for lo, _ in bands])
    return logs, spectra, changes


def magnetic_certificate(seed, forecast, model, angles, distances):
    bounds = seed["bounds"]
    with ctx.workprec(128):
        mag = SimpleNamespace(**model.load("fifth-root-index-torus"))
        scanner = forecast["selected_functions"](
            model.sources / "ch39-free-reference-candidate-magnetic-index.py",
            ("prepare", "certify"), {**model.magnetic_bindings, "mag": mag},
        )
        data = scanner["prepare"]()
        degree = Counter()
        for a, b, _, p, q in data[3]:
            degree[a] += abs(p)+abs(q)
            degree[b] += abs(p)+abs(q)
        assert max(degree.values()) == 18
        point = scanner["certify"](data, angles)
        assert point["status"] == "invertible" and (point["negative"], point["positive"]) == (521, 515)
        assert point["I"] == 3
        motion = max(degree.values())*max(v.upper() for v in distances.values())
        gap = arb(point["schur_ticks"])/SCALE-motion
        assert gap > 0
        full_gap = 1/(10+100*(20+400/gap))
        assert bounds(full_gap)[0] > 0
        return {
            "center_schur_gap_lower_e12": point["schur_ticks"],
            "max_incident_clock_degree": max(degree.values()),
            "rectangle_schur_motion_upper_e12": bounds(motion)[1],
            "rectangle_schur_gap_lower_e12": bounds(gap)[0],
            "rectangle_wilson_gap_lower_e12": bounds(full_gap)[0],
            "schur_inertia_negative_positive": [521, 515],
            "wilson_inertia_zero_negative_positive": [0, 57125, 57119],
            "F1": point["I"],
        }


def gauge_certificate(seed, model, peer, published, margins, target, mass_motion):
    flow = model.gauge
    bounds = seed["bounds"]
    dot, hull = peer["dot"], peer["hull"]
    reference = peer["global_reference"](model.arcs, model.raw["CHARGES"], model.raw["HEAVY_TEST"])
    table, thresholds = model.raw["threshold_table"](flow, reference, target)
    assert thresholds["per_charge"] == [117]*5
    w_face, length_face = model.true_faces
    partition = peer["parameter_intervals"]
    rows = (flow.rows[0], tuple(b-a/8 for a, b in zip(*flow.rows, strict=True)))
    beta = [[dot(row, b) for b in flow.b] for row in rows]
    derivatives, motion_bounds, inverse_floors = [], [], []
    for w in partition(*w_face, peer["W_PARTS"]):
        shift_gradient = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
        for length in partition(*length_face, peer["L_PARTS"]):
            data = peer["profile"](model, table, w, length, peer["STEPS"])
            inverse_floors.append(data[4])
            dw, dlength, responses = [], [], []
            # exposure() preserves reference entries followed by the first target copy.
            # The profile uses all 117 entries and the adjoint weights copy shifts by 12.
            for row, one_loop in zip(rows, beta, strict=True):
                correction, weighted, _, length_derivative = peer["adjoint"](
                    flow, row, reference, target, data)
                dw.append(dot(shift_gradient,
                              [117*b+c for b, c in zip(one_loop, weighted, strict=True)]))
                dlength.append(length_derivative)
                responses.append([[b+c for c in rank_row]
                                  for b, rank_row in zip(one_loop, correction, strict=True)])
            derivatives.append((dw[0], dlength[0], dw[1], dlength[1]))
            cell_motion = [arb(0), arb(0)]
            for first, sep, motion in zip(*responses, mass_motion, strict=True):
                for p1, separated, delta in zip(first, sep, motion, strict=True):
                    p2 = separated+p1/8
                    cell_motion[0] += abs(p1-p2/40)*delta
                    cell_motion[1] += abs(p2)*delta
            motion_bounds.append([COPIES*v for v in cell_motion])

    error = [max(v.upper() for v in column) for column in zip(*motion_bounds, strict=True)]
    motion_upper = [bounds(v)[1] for v in error]
    inner = published["RECTANGLE"]
    assert model.inside_window(tuple(arb(lo).union(arb(hi)) for lo, hi in inner))
    faces = []
    for (axis, side, sign), margin in zip(published["SIGNED_FACES"], margins, strict=True):
        remainder = margin-motion_upper[axis]
        assert remainder > 0
        faces.append({"axis": ("w", "L")[axis], "parameter": inner[axis][side], "sign": sign,
                      "published_margin_e12": margin, "target_motion_upper_e12": motion_upper[axis],
                      "remaining_margin_lower_e12": remainder})

    a, b, c, d = [hull(column) for column in zip(*derivatives, strict=True)]
    # Use a global hull before multiplying so the same bound holds for averages
    # along secants crossing any number of parameter cells.
    determinant = a*d-b*c
    assert determinant < 0
    return {
        "model_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
        "inner_window": inner,
        "reference_domain": "entire original two-clock torus",
        "feedback_strength": [0, 1],
        "target_towers_shifted": COPIES,
        "reference_towers": 1,
        "thresholds": thresholds,
        "parameter_partition": [peer["W_PARTS"], peer["L_PARTS"]],
        "flow_steps_per_segment": peer["STEPS"],
        "minimum_inverse_coupling_lower_e12": bounds(min(inverse_floors))[0],
        "max_log_mass_motion_e12_by_charge": [max(bounds(x)[1] for x in row) for row in mass_motion],
        "signed_faces": faces,
        "secant_jacobian_rows": ["P1", "P2-P1/8"],
        "secant_jacobian_row_major_e12": [bounds(v) for v in (a, b, c, d)],
        "secant_determinant_e12": bounds(determinant),
        "root_count_in_original_open_window": 1,
        "root_count_on_original_boundary": 0,
        "root_count_on_inner_boundary": 0,
    }


def replay(repository, scratch):
    read_sources(repository, scratch)
    published = run_path(str(scratch / "ch39-two-target-reference-existence-domain.py"))
    peer = run_path(str(scratch / published["PEER"]))
    box_proof = run_path(str(scratch / "ch39-raw-mirror-gauge-density-at-99596.py"))
    note = (scratch / "ch39-two-target-reference-existence-domain.md").read_text(encoding="utf-8")
    row = re.search(r"^\| 99596 \|((?: 0\.\d{12} \|){4})$", note, flags=re.MULTILINE)
    assert row is not None
    margins = [int(Fraction(value.strip())*SCALE) for value in row[1].split("|") if value.strip()]
    assert len(margins) == 4 and min(margins) > SCALE//20
    assert published["SIGNED_FACES"] == ((0, 0, 1), (0, 1, -1), (1, 0, -1), (1, 1, 1))
    seed, forecast, model = peer["public_model"](repository, scratch)
    height, guard = seed["certify_zero"](TARGET, forecast["theta"])
    assert guard["cut_denominator_power_of_two"] == 24
    assert all(tuple(guard[key]) == tuple(expected) for key, expected in zip(
        ("cut_ticks", "strip_counts", "hardy_Z_signs"), box_proof["ZERO_GUARDS"][TARGET],
        strict=True))
    frequency = box_proof["frequency_inputs"](model.arcs.model, arb)
    geometry, angles, angle_box, distances = target_box(seed, model, box_proof, height)
    target, spectra, motion = mass_changes(model, box_proof, height, angle_box, distances)
    magnetic = magnetic_certificate(seed, forecast, model, angles, distances)
    gauge = gauge_certificate(seed, model, peer, published, margins, target, motion)
    return {
        "format": STEM+"/v1",
        "target_zero_index": TARGET,
        "target_height_guard": guard,
        "rectangle": geometry,
        "frequency_inputs": frequency,
        "arc_spectra": spectra,
        "magnetic": magnetic,
        "gauge": gauge,
        "zero_index_density": {
            "all_positive_nontrivial_zero_ordinates_with_multiplicity": "unconditional",
            "critical_line_only_interpretation": "under RH",
            "witness_exact_natural_density": geometry["haar_area"],
            "joint_event_lower_natural_density": geometry["haar_area"],
        },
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
    parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--scratch", type=Path, default=Path(".cache"))
    args = parser.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=True)
    ctx.prec, ctx.threads = 160, 1
    with TemporaryDirectory(prefix=STEM+"-", dir=args.scratch) as directory:
        result = replay(args.repository, Path(directory))
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
