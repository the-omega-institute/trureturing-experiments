"""Certify two disjoint target phase boxes with native F1=3 and uniform gauge roots."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import re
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

from flint import arb, ctx

STEM = "ch39-heldout-two-target-all-reference-density"
HELDOUT = "ch39-heldout-16802803-reference-domain"
BASELINE = "ch39-free-reference-positive-density-joint-zeros"
PREFIX = "experiments/ch39-omega-research/replay"
PINS = {
    HELDOUT: ("df633ce9885ca06e54464202be8b9c055ee5027f",
              "d7bdac7e141f52fe635e1c0fc2afb8c649c751089408891f5945c6c3939816b7",
              "8866c3f7373d6b857bcf2edc3f3d3467e340166acbb6a09e4fc17b89675abba9"),
    BASELINE: ("03577b464d8784872c1de76c0a361abf9fd40c5b",
               "93f86fd9f92776ce4201475ff82ccf15364187492af66cc79c811500af64dacd",
               "dbed346cb8edb0805bd5d718795cbc0b17b5760279b33ea1b4458d1eb5fd7c16"),
}
INDEXES = (99596, 16802803)
CLOCKS = (724, 804)
TICKS = 10**12
DENOMINATOR = 2**40


def load_pins(repository, scratch):
    manifests = {}
    for stem, (commit, code_hash, note_hash) in PINS.items():
        for suffix, digest in (("py", code_hash), ("md", note_hash)):
            name = f"{stem}.{suffix}"
            data = check_output(["git", "-C", str(repository), "show", f"{commit}:{PREFIX}/{name}"])
            assert sha256(data).hexdigest() == digest, name
            (scratch / name).write_bytes(data)
            manifests[name] = commit
    held = run_path(str(scratch / f"{HELDOUT}.py"))
    old = run_path(str(scratch / f"{BASELINE}.py"))
    held["read_sources"](repository, scratch)
    old["read_sources"](repository, scratch)
    for scoped in (held, old):
        for name, (commit, _) in scoped["SOURCES"].items():
            assert name not in manifests or manifests[name] == commit
            manifests[name] = commit
    return held, manifests


def face_margins_in_note(note, pattern):
    match = re.search(pattern, note, re.MULTILINE)
    assert match is not None
    return [int(Fraction(value.strip())*TICKS) for value in match[1].split("|") if value.strip()]


def reference_covers(seed, model, peer, domain, pencils, corrections, reference, faces):
    charges = model.raw["CHARGES"]
    offsets = [9*arb(32).log()+sum(row) for row in reference]

    @lru_cache(maxsize=None)
    def cell(i, j, depth):
        changes = []
        n = 2**depth
        for pencil, q, floor, offset, correction in zip(
                pencils, charges, domain["DETERMINANT_FLOORS"], offsets, corrections, strict=True):
            bound = pencil.determinant_cell(i, j, n, q)
            low = max(arb(floor), bound.lower())
            assert 0 < low <= bound.upper()
            changes.append(domain["interval"](low, bound.upper()).log()/2-offset+correction)
        return tuple((face["sign"]*(face["base"]+peer["dot"](face["coefficients"], changes))).lower()
                     for face in faces)

    categories = [0 if (f["axis"], f["side"]) == (0, 0)
                  else 1 if f["axis"] == 0 else 2+f["side"] for f in faces]

    def cover(initial, floor_ticks, cap):
        floor = arb(floor_ticks)/TICKS
        stack, leaves = list(initial), []
        margins = [None]*4
        while stack:
            i, j, depth = stack.pop()
            proof = cell(i, j, depth)
            if min(proof) <= 0 or (min(proof) < floor and depth < cap):
                assert depth < 12, (i, j, depth)
                stack.extend((2*i+a, 2*j+b, depth+1) for a, b in product(range(2), repeat=2))
                continue
            leaves.append((i, j, depth))
            for k, v in zip(categories, proof, strict=True):
                margins[k] = v if margins[k] is None else min(margins[k], v)
        counts = Counter(depth for _, _, depth in leaves)
        area = sum(Fraction(count, 4**depth) for depth, count in counts.items())
        assert area == 1
        return leaves, margins, {
            "leaves": len(leaves), "by_depth": dict(counts), "haar_area": str(area),
            "face_margins_lower_e12": [seed["bounds"](v)[0] for v in margins],
            "requested_margin_e12": floor_ticks,
            "refinement_depth_cap": cap,
        }

    leaves, original, original_record = cover([(0, 0, 0)], 0, 0)
    _, refined, refined_record = cover(leaves, 4_000_000_000, 10)
    # Both covers apply to the full square. Keep the stronger bound on each face.
    return [max(a, b) for a, b in zip(original, refined, strict=True)], {
        "positive_only": original_record, "refined": refined_record,
        "reference_coordinates": "squared clock turns modulo 1; all four original lifts",
    }


def magnetic_data(forecast, model, turns):
    with ctx.workprec(128):
        mag = SimpleNamespace(**model.load("fifth-root-index-torus"))
        scanner = forecast["selected_functions"](
            model.sources / "ch39-free-reference-candidate-magnetic-index.py",
            ("prepare", "certify"), {**model.magnetic_bindings, "mag": mag},
        )
        data = scanner["prepare"]()
        degrees = {}
        for i, j, _, p, q in data[3]:
            for site in (i, j):
                a, b = degrees.get(site, (0, 0))
                degrees[site] = a+abs(p), b+abs(q)
        assert max(a+b for a, b in degrees.values()) == 18
        profiles = sorted(set(degrees.values()))
        result = {}
        for index, phase in turns.items():
            point = scanner["certify"](data, tuple(2*arb.pi()*v for v in phase))
            assert point["status"] == "invertible" and (point["negative"], point["positive"]) == (521, 515)
            assert point["I"] == 3
            result[index] = point
        return profiles, result


def phase_geometry(phase, radii):
    ticks = [int((v*DENOMINATOR).floor().unique_fmpz()) for v in phase]
    endpoints = [[tick-r, tick+r+1] for tick, r in zip(ticks, radii, strict=True)]
    turns = [[arb(v)/DENOMINATOR for v in pair] for pair in endpoints]
    assert all(0 < lo < x < hi < 1 for (lo, hi), x in zip(turns, phase, strict=True))
    distance = [2*arb.pi()*max((x-lo).upper(), (hi-x).upper())
                for (lo, hi), x in zip(turns, phase, strict=True)]
    area = Fraction((2*radii[0]+1)*(2*radii[1]+1), DENOMINATOR**2)
    return endpoints, distance, area


def optimize_magnetic_box(phase, profiles, gap):
    candidates = []
    # A finite anisotropic search. Round both radii inward and allow one tick
    # for the offset of the actual center from the dyadic grid.
    for numerator in range(4, 65):
        ratio = Fraction(numerator, 16)
        weights = max(a+b*ratio for a, b in profiles)
        reach = gap*arb(".995")*DENOMINATOR/(2*arb.pi()*arb(str(weights)))
        rx = int(reach.lower().floor().unique_fmpz())-2
        ry = (rx*ratio.numerator)//ratio.denominator
        assert min(rx, ry) > 0
        radii = (rx, ry)
        _, distances, area = phase_geometry(phase, radii)
        assert max((a*distances[0]+b*distances[1]).upper() for a, b in profiles) < gap
        candidates.append((area, radii))
    return max(candidates)[1]


def target_spectrum(seed, model, center_energies, distances):
    arcs = model.arcs
    spectral_bands, motions, reports = [], [], []
    thickness = {d: (13*arcs.weights[d]).sqrt() for d in CLOCKS}
    assert all(0 < u < arb.pi() for u in thickness.values())
    for q, center in zip(model.raw["CHARGES"], center_energies, strict=True):
        row_sums = [arb(0) for _ in range(arcs.n)]
        for i, j, chord, link in arcs.edges:
            if chord in thickness:
                u = thickness[chord]
                derivative = (u/u.sin())*abs(link**q)*arcs.coefficients[chord][q]*2*abs(q)
                assert derivative > 0
                motion = derivative*distances[CLOCKS.index(chord)]
                row_sums[i] += motion
                row_sums[j] += motion
        radius = max(v.upper() for v in row_sums)
        energies = [v+arb(0, radius) for v in center]
        assert all(0 < v < 13 for v in energies)
        spectral_bands.append([v.log()/2-arb(32).log() for v in energies])
        motions.append([radius/(2*v.lower()) for v in energies])
        reports.append({"q": q, "energy_shift_upper_e12": seed["bounds"](radius)[1],
                        "energy_intervals_e12": [seed["bounds"](v) for v in energies]})
    return spectral_bands, motions, reports


def gauge_bounds(seed, model, peer, shift_gradient, target):
    flow = model.gauge
    reference = peer["global_reference"](model.arcs, model.raw["CHARGES"], model.raw["HEAVY_TEST"])
    table, thresholds = model.raw["threshold_table"](flow, reference, target)
    partition = peer["parameter_intervals"]
    hull, dot = peer["hull"], peer["dot"]
    p1, p2 = flow.rows
    separated = tuple(b-a/8 for a, b in zip(p1, p2, strict=True))
    residual = tuple(a-b/40 for a, b in zip(p1, p2, strict=True))
    rows = (p1, separated, residual, p2)
    betas = [[dot(row, b) for b in flow.b] for row in rows]
    derivatives, responses, inverse_floors = [], [], []
    w_faces, length_faces = model.true_faces
    for w in partition(*w_faces, peer["W_PARTS"]):
        for length in partition(*length_faces, peer["L_PARTS"]):
            data = peer["profile"](model, table, w, length, peer["STEPS"])
            inverse_floors.append(data[4])
            cell_derivative, cell_response = [], []
            for k, (row, beta) in enumerate(zip(rows, betas, strict=True)):
                correction, weighted, _, dl = peer["adjoint"](flow, row, reference, target, data)
                dw = dot(shift_gradient(w), [117*b+c for b, c in zip(beta, weighted, strict=True)])
                cell_derivative.extend((dw, dl))
                if k >= 2:
                    cell_response.append([[abs(b+c).upper() for c in rank] for b, rank in
                                          zip(beta, correction, strict=True)])
            derivatives.append(cell_derivative)
            responses.append(cell_response)

    a, b, c, d, rw, _, p2w, _ = [hull(v) for v in zip(*derivatives, strict=True)]
    determinant = a*d-b*c
    assert determinant < 0
    return (rw, p2w), responses, {
        "thresholds": thresholds, "partition": [peer["W_PARTS"], peer["L_PARTS"]],
        "time_steps_per_segment": peer["STEPS"],
        "minimum_inverse_coupling_lower_e12": seed["bounds"](min(inverse_floors))[0],
        "global_secant_determinant_e12": seed["bounds"](determinant),
        "R_and_P2_w_derivatives_e12": [seed["bounds"](v) for v in (rw, p2w)],
        "interior_roots_per_reference_and_strength": 1,
        "boundary_roots_per_reference_and_strength": 0,
    }


def target_cost(responses, motions):
    return [max((12*sum(a*b for row, delta in zip(cell[k], motions, strict=True)
                        for a, b in zip(row, delta, strict=True))).upper() for cell in responses)
            for k in range(2)]


def certify_neighborhood(seed, model, peer, held, index, phase, center, profiles, point,
                         rectangle, center_margins):
    gap = arb(point["schur_ticks"])/TICKS
    max_radii = optimize_magnetic_box(phase, profiles, gap)
    _, distances, _ = phase_geometry(phase, max_radii)
    bands, _, _ = target_spectrum(seed, model, center, distances)
    derivative, responses, gauge = gauge_bounds(seed, model, peer, held["shift_gradient"], bands)
    original = center_margins
    if index == INDEXES[1]:
        rw, p2w = derivative
        width = arb(".000009")
        assert rw < 0
        rectangle = ((rectangle[0][0], "-.400001"), rectangle[1])
        center_margins = [original[0], original[1]-rw.upper()*width,
                          original[2]-abs(p2w).upper()*width, original[3]-abs(p2w).upper()*width]
    for (a, b), (lo, hi) in zip(rectangle, model.true_faces, strict=True):
        assert lo < arb(a) < arb(b) < hi

    def check(scale):
        radii = tuple(r*scale//1024 for r in max_radii)
        ends, distances, area = phase_geometry(phase, radii)
        _, motions, spectra = target_spectrum(seed, model, center, distances)
        cost = target_cost(responses, motions)
        margins = [a-cost[k//2] for k, a in enumerate(center_margins)]
        return min(margins) > 0, (ends, distances, area, spectra, cost, margins)

    ok, result = check(1024)
    scale = 1024
    if not ok:
        lo, hi = 0, 1024
        assert check(lo)[0]
        while hi-lo > 1:
            mid = (lo+hi)//2
            if check(mid)[0]:
                lo = mid
            else:
                hi = mid
        scale = lo
        ok, result = check(scale)
    assert ok
    ends, distances, area, spectra, cost, margins = result
    schur_motion = max((a*distances[0]+b*distances[1]).upper() for a, b in profiles)
    schur_gap = gap-schur_motion
    assert schur_gap > 0
    wilson_gap = 1/(10+100*(20+400/schur_gap))
    bounds = seed["bounds"]
    assert bounds(wilson_gap, 10**15)[0] > 0
    return ends, area, {
        "closed_phase_box_numerators": ends, "phase_box_denominator": DENOMINATOR,
        "raw_clock_turns_e12": [bounds(v) for v in phase],
        "centre_distance_upper_radians_e12": [bounds(v)[1] for v in distances],
        "target_scale_over_1024": scale, "haar_area": str(area),
        "magnetic_point": point, "F1": 3,
        "box_schur_motion_upper_e12": bounds(schur_motion)[1],
        "box_schur_gap_lower_e12": bounds(schur_gap)[0],
        "box_wilson_gap_lower_e15": bounds(wilson_gap, 10**15)[0],
        "target_spectrum": spectra,
        "gauge": {
            **gauge, "inner_rectangle": rectangle,
            "center_face_margins_before_rectangle_change_lower_e12": [bounds(v)[0] for v in original],
            "center_face_margins_lower_e12": [bounds(v)[0] for v in center_margins],
            "target_R_and_P2_motion_upper_e12": [bounds(v)[1] for v in cost],
            "box_face_margins_lower_e12": [bounds(v)[0] for v in margins],
        },
    }


def replay(repository, scratch):
    held, manifests = load_pins(repository, scratch)
    predicted = held["forecast_labels"](scratch)[INDEXES[1]]
    domain = run_path(str(scratch / held["DOMAIN_FILE"]))
    peer = run_path(str(scratch / held["FLOW_FILE"]))
    native = run_path(str(scratch / held["ARC_FILE"]))["NativeArcs"]()
    seed, forecast, model = peer["public_model"](repository, scratch)
    with patch.dict(seed["certify_zero"].__globals__["CUTS"], {INDEXES[1]: held["TARGET_CUT"]}):
        witnesses = {n: seed["certify_zero"](n, forecast["theta"]) for n in (35, *INDEXES)}
    turns = {}
    for n in INDEXES:
        lifts = [witnesses[n][0]*slope/(2*arb.pi()) for slope in model.slopes]
        turns[n] = [v-v.floor().unique_fmpz() for v in lifts]
    energies = {n: seed["spectra"](model, height) for n, (height, _) in witnesses.items()}
    ref = domain["to_logs"](energies[35])
    pencils, bands, corrections, comparison = held["spectral_domain"](seed, model, domain, native)
    integrator = held["make_integrator"](model, scratch)
    faces = held["face_data"](seed, model, peer, domain, integrator, ref, bands,
                              domain["to_logs"](energies[INDEXES[1]]))
    held_margins, covers = reference_covers(seed, model, peer, domain, pencils, corrections, ref, faces)

    source_note = (scratch / "ch39-two-target-reference-existence-domain.md").read_text()
    old_margins = face_margins_in_note(source_note, r"^\| 99596 \|((?: 0\.\d{12} \|){4})$")
    assert len(old_margins) == 4 and min(old_margins) > TICKS//20
    old_note = (scratch / f"{BASELINE}.md").read_text()
    baseline = Fraction(9, 2**48)
    assert r"\frac{9}{281474976710656}" in old_note
    profiles, points = magnetic_data(forecast, model, turns)
    bounds_99596 = [arb(v)/TICKS for v in old_margins]
    results = {
        n: certify_neighborhood(seed, model, peer, held, n, turns[n], energies[n], profiles, points[n],
                                rectangle, margins)
        for n, rectangle, margins in ((INDEXES[0], domain["RECTANGLE"], bounds_99596),
                                       (INDEXES[1], held["RECTANGLE"], held_margins))
    }
    (a, first_area, first), (b, second_area, second) = (results[n] for n in INDEXES)
    separation = Fraction(b[0][0]-a[0][1], DENOMINATOR)
    assert separation > 0
    assert first_area > baseline and second_area > 0
    box_proof = run_path(str(scratch / "ch39-raw-mirror-gauge-density-at-99596.py"))
    assert all(Fraction(lo, DENOMINATOR) <= Fraction(old_lo, box_proof["DIVISOR"])
               < Fraction(old_hi, box_proof["DIVISOR"]) <= Fraction(hi, DENOMINATOR)
               for (lo, hi), (old_lo, old_hi) in zip(a, box_proof["BOXES"][INDEXES[0]], strict=True))
    area = first_area+second_area
    return {
        "format": STEM+"/v1", "target_indices": INDEXES, "reference_domain": "whole raw two-clock torus",
        "heldout_prereveal_forecast_gauge_F1_joint": predicted,
        "feedback_strength_closed_interval": [0, 1], "target_reference_copy_counts": [12, 1],
        "parameter_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
        "absolute_height_guards": {n: guard for n, (_, guard) in witnesses.items()},
        "all_reference_spectrum": comparison, "heldout_reference_cover_comparison": covers,
        "magnetic_incident_degree_pairs": profiles,
        "target_neighborhoods": {INDEXES[0]: first, INDEXES[1]: second},
        "phase_724_separation_turns": str(separation),
        "frequency_inputs": box_proof["frequency_inputs"](model.arcs.model, arb),
        "density": {
            "joint_event_lower_natural_density": str(area),
            "witness_exact_natural_density": str(area),
            "published_single_target_lower_bound": str(baseline),
            "absolute_improvement_over_published": str(area-baseline),
            "factor_over_published": str(area/baseline),
            "increment_due_to_second_target": str(second_area),
            "optimized_99596_factor_over_published": str(first_area/baseline),
            "factor_over_optimized_99596_only": str(area/first_area),
            "ordinate_equidistribution": "Hlawka and Weyl, all positive ordinates with multiplicity",
            "critical_line_interpretation": "all positive ordinates lie on the critical line by D5/S3/Zeros/GRH.riemannHypothesis",
        },
        "source_sha256": {
            path.name: {"commit": manifests.get(path.name, peer["PIN"]),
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
        result = replay(args.repository, Path(directory).resolve())
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
