"""Certify a common scale for two fixed actual raw-mirror reference towers."""
from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, ctx
import numpy as np


PIN = "5240f2851e412d145dff68f21e427484bfe703b9"
REFERENCE_CAP = 256
TARGETS = (99596, 4194321)
REFERENCES = (161, 92)
TICKS = 10**12
STRENGTHS = (0, 1)
CHECKPOINTS = (0, 1, 3, 4)
CHECKPOINT_DENOMINATOR = 4
FORECAST = "ch39-raw-mirror-enriched-4194305-forecast.py"
ENDPOINT_REPLAY = "ch39-two-zero-energy-varying-reference.py"
SEED_REPLAY = "ch39-two-positive-zeros-common-gauge-scale.py"
MODEL_DIGEST = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"
SOURCES = {
    FORECAST: "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb",
    ENDPOINT_REPLAY: "1e79551c534354b373520733aef1e108ea0e1236502bf693944f5dd44cdb3abd",
    SEED_REPLAY: "04da5f17adc185efd73e98c99850da00234bafb3100d2a1fdcbe3ada471af3f5",
    "ch39-all-strength-gauge-root-continuation.py":
        "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
    "ch39-all-strength-gauge-root-neighborhood.py":
        "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
    "ch39-raw-mirror-zero-height-entry.py":
        "59eb2131242c3a4cb538f6a9f02787c299fa53147398b618935cf04dfd0209ee",
    "ch39-squared-tower-five-representations.py":
        "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397",
    "ch39-two-target-reference-existence-domain.md":
        "4b4da809d9fb8428e966967044abe6d10ca26e6ae67992f316adca17804877cc",
    "ch39-two-target-reference-existence-domain.py":
        "1bc900f4a34b7b74c148929d9e9d84351917b04f60f19e0130da80a41090ac79",
    "ch39-two-zero-paired-flow-reference-residual.md":
        "06177e24c025b45b675b72c478f3df0f4ff7af11d84975a099464067a305a4cd",
    "ch39-two-zero-paired-flow-reference-residual.py":
        "5b4df9513e8734b9acb7a7c6d12344b8c16bbedd1d7a44b4b80023361bdf36ef",
    "ch39-two-independent-reference-energy-overlap.py":
        "444b3021c0ac047a8a8dbd94d10eb4ea0fdef0f7107caf5a74bc6d613341e254",
    "ch39-raw-mirror-gauge-density-at-99596.md":
        "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "ch39-4194321-actual-joint-continuation.md":
        "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
}


def scan(proof, mixing, emit):
    numbers = (*range(1, REFERENCE_CAP+1), *TARGETS)
    zeros = [*acb.zeta_zeros(1, REFERENCE_CAP), *(acb.zeta_zero(n) for n in TARGETS)]
    assert all(zero.real == arb(1)/2 and zero.imag.is_finite() for zero in zeros)
    spectra = {
        n: [proof.arcs.float_levels(proof.arcs.links(zero.imag.mid(), charge, raw=True))
            for charge in proof.raw["CHARGES"]]
        for n, zero in zip(numbers, zeros, strict=True)
    }
    # Batch dimensions are (target, reference index, strength), then flatten.
    mass = np.log(np.array([spectra[n] for n in numbers]))/2-np.log(32)
    target = np.broadcast_to(mass[-2:, None, None], (2, REFERENCE_CAP, 2, 5, 9))
    reference = np.broadcast_to(mass[None, :REFERENCE_CAP, None], target.shape)
    events = np.concatenate([reference, target], axis=-1).reshape(-1, 90)
    strengths = np.broadcast_to(STRENGTHS, (2, REFERENCE_CAP, 2)).ravel()
    gauge = proof.gauge
    b0, m0, b, m = (np.array(v, dtype=float) for v in (gauge.b0, gauge.m0, gauge.b, gauge.m))
    c, d = (np.array(gauge.flow["sm"][key], dtype=float) for key in ("C", "D"))
    d = d/(32*np.pi**3)
    rows = np.array(gauge.rows, dtype=float)
    initial_a = np.array(gauge.source, dtype=float)
    initial_h = np.array([np.diag(q*q) for q in
                          np.array(proof.point["YUKAWA"], dtype=float).reshape(3, 3)],
                         dtype=complex)
    mixing = np.array(mixing.tolist(), dtype=complex)
    initial_h[1] = mixing @ initial_h[1] @ mixing.conj().T
    unit = np.eye(3)
    copies = np.array([1]*9+[12]*9)
    event_b = (b[:, None, :]*copies[None, :, None]).reshape(90, 3)
    event_m = (m[:, None, :, :]*copies[None, :, None, None]).reshape(90, 3, 3)
    mesh_steps = 123
    event_b = np.concatenate([event_b, np.zeros((mesh_steps, 3))])
    event_m = np.concatenate([event_m, np.zeros((mesh_steps, 3, 3))])

    def residual(p):
        w, length = p.T
        shifts = np.log(np.abs(np.array([np.ones_like(w), 1+5*w, 1-5*w,
                                         (1-w)/(1+4*w), np.ones_like(w)]).T))
        times = length[:, None]+events+np.repeat(shifts, 18, axis=1)
        # Add a uniform mesh to cap every time step while retaining every jump.
        stops = np.concatenate([times, length[:, None]*np.arange(1, mesh_steps+1)/mesh_steps], axis=1)
        order = np.argsort(stops, axis=1, kind="stable")
        intervals = np.diff(np.take_along_axis(stops, order, axis=1), prepend=0, axis=1)
        a = np.broadcast_to(initial_a, (len(p), 3)).copy()
        h = np.broadcast_to(initial_h, (len(p), 3, 3, 3)).copy()
        beta = np.broadcast_to(b0, a.shape).copy()
        matrix = np.broadcast_to(m0, (len(p), 3, 3)).copy()

        def rate(a, h):
            inv = 1/a
            traces = h.trace(axis1=-2, axis2=-1).real
            delta = h.copy()
            delta[:, 0] -= h[:, 1]
            delta[:, 1] -= h[:, 0]
            common = 3*(traces[:, 0]+traces[:, 1])+traces[:, 2]
            velocity = common[:, None]-4*np.pi*(inv@c.T)
            left = (1.5*delta+velocity[:, :, None, None]*unit) @ h
            da = -beta-(matrix@inv[:, :, None])[:, :, 0]+strengths[:, None]*(traces@d.T)
            return da, (left+left.conj().swapaxes(-1, -2))/(16*np.pi**2)

        for duration, event in zip(intervals.T, order.T, strict=True):
            dt = duration[:, None]
            dh = duration[:, None, None, None]
            a1, h1 = rate(a, h)
            a2, h2 = rate(a+dt*a1/2, h+dh*h1/2)
            a3, h3 = rate(a+dt*a2/2, h+dh*h2/2)
            a4, h4 = rate(a+dt*a3, h+dh*h3)
            a += dt*(a1+2*a2+2*a3+a4)/6
            h += dh*(h1+2*h2+2*h3+h4)/6
            beta += event_b[event]
            matrix += event_m[event]
        return a@rows.T

    p = np.tile([-.414, 28.4], (len(events), 1))
    for _ in range(5):
        at = residual(p)
        dw = (residual(p+[1e-5, 0])-at)/1e-5
        dl = (residual(p+[0, 1e-4])-at)/1e-4
        jacobian = np.stack([dw, dl], axis=-1)
        p -= np.linalg.solve(jacobian, at[:, :, None])[:, :, 0]
    assert np.max(np.abs(residual(p))) < 1e-10
    points = p.reshape(2, REFERENCE_CAP, 2, 2)
    a, b = (point[:, :, 1] for point in points)
    gap0 = a[:, None, 0]-b[None, :, 0]
    gap1 = a[:, None, 1]-b[None, :, 1]
    shared_score = np.maximum(np.minimum(gap0, -gap1), np.minimum(-gap0, gap1))
    width = np.minimum(a[:, None, 0], b[None, :, 0])-np.maximum(a[:, None, 1], b[None, :, 1])
    np.fill_diagonal(shared_score, -np.inf)
    np.fill_diagonal(width, -np.inf)
    i, j = np.unravel_index(np.argmax(shared_score), shared_score.shape)
    pair = (int(i)+1, int(j)+1)
    assert shared_score[i, j] > 0 and pair == REFERENCES
    emit({"stage": "floating_scan", "reference_indices": [1, REFERENCE_CAP],
          "distinct_ordered_pairs": REFERENCE_CAP*(REFERENCE_CAP-1),
          "root_proposals": 4*REFERENCE_CAP,
          "proposed_shared_crossings": int(np.count_nonzero(shared_score > 0)),
          "proposed_positive_overlaps": int(np.count_nonzero(width > 0)),
          "selected_references": pair})
    return tuple(tuple(tuple(f"{v:.7f}" for v in row) for row in point)
                 for point in (points[0, i], points[1, j]))


def source_manifest(directory, list_only):
    def digest(name):
        return sha256((directory / name).read_bytes()).hexdigest()

    assert digest(FORECAST) == SOURCES[FORECAST]
    forecast = run_path(str(directory / FORECAST))
    files = [f"ch39-{name}.py" for name in forecast["PINNED_READOUT_SOURCES"]]
    assert len(files) == len(set(files)) == 44
    names = sorted(set(files) | SOURCES.keys())
    if list_only:
        print("\n".join(names))
        return None
    hashes = {name: digest(name) for name in names}
    for name, expected in SOURCES.items():
        if hashes[name] != expected:
            raise ValueError(f"Published SHA-256 mismatch for {name}")
    combined = sha256()
    for name in files:
        combined.update(name.encode("ascii") + b"\0" + bytes.fromhex(hashes[name]))
    assert combined.hexdigest() == MODEL_DIGEST
    return forecast, hashes


def certify_spectra(sources, proof, seed, forecast, emit):
    height_certificate = run_path(str(
        sources / "ch39-squared-tower-five-representations.py"))["height_certificate"]

    def hardy_z(height):
        value = acb(arb(1)/2, height).zeta() * acb(
            0, forecast["theta"](height, arb.pi().log())).exp()
        assert value.imag.contains(0)
        return value.real

    logs = {}
    for number in (*REFERENCES, *TARGETS):
        if number in REFERENCES:
            height, evidence = height_certificate(number, hardy_z)
            ordinal = {"cut_denominator_power_of_two": 24,
                       "cut_ticks": evidence["cut_ticks"],
                       "strip_counts": evidence["counts"],
                       "hardy_Z_signs": evidence["hardy_z_signs"],
                       "height_ticks_2^-100": seed["bounds"](height, 2**100)}
        else:
            height, ordinal = seed["certify_zero"](number, forecast["theta"])
        energies = seed["spectra"](proof, height)
        logs[number] = [[energy.log()/2-arb(32).log() for energy in row] for row in energies]
        assert len(energies) == 5 and all(len(row) == 9 for row in energies)
        emit({"stage": "ordinal_and_spectrum", "index": number, **ordinal,
              "charges": proof.raw["CHARGES"], "ordered_light_energy_e12":
              [proof.bounds(row) for row in energies],
              "negative_inertia_at_0_and_20000_per_charge": [[0, 9]]*5})
    return logs


def root_curve(proof, seed, continuation, integrator, target, reference, logs, proposals, emit):
    gauge = proof.gauge
    table, thresholds = proof.raw["threshold_table"](gauge, logs[reference], logs[target])
    endpoints = [seed["point"](strings) for strings in proposals]
    center = tuple(((a+b)/2).mid() for a, b in zip(*endpoints, strict=True))
    trial = tuple(value+arb(0, radius) for value, radius in zip(
        center, map(arb, (".002", ".04")), strict=True))
    assert all(axis.contains_interior(value) for axis, value in zip(gauge.window, trial, strict=True))
    assert all(b.contains_interior(p) for endpoint in endpoints
               for b, p in zip(trial, endpoint, strict=True))

    dot = seed["dot"]
    jacobian = gauge.enclosure(table, None, *trial, 64)
    inverse = proof.refined["preconditioner"](jacobian)
    assert inverse is not None
    rows = [tuple(dot(row, col) for col in zip(*gauge.rows, strict=True)) for row in inverse]
    profile = continuation["make_profile"](gauge, proof.point, table, None, *trial)
    adjoint = continuation["adjoint_row"]
    variation = [adjoint(gauge, row, trial[0], profile) for row in rows]
    defect = [[int(i == j)-value for j, value in enumerate(gradient)]
              for i, (gradient, _) in enumerate(variation)]
    weights = (1, 16)
    norm = max((sum(abs(v)*w for v, w in zip(row, weights, strict=True))/weight).upper()
               for row, weight in zip(defect, weights, strict=True))
    assert norm < 1

    endpoint = seed["validated_endpoint"]
    image = seed["fixed_point_image"]
    values = endpoint(integrator, table, center, arb(1)/2)
    strength_offset = arb(-1).union(1)/2
    residual = [dot(row, values)+strength_offset*derivative
                for row, (_, derivative) in zip(rows, variation, strict=True)]
    mapped = image(center, residual, defect, trial)
    assert all(box.contains_interior(axis) for box, axis in zip(trial, mapped, strict=True))
    tube = trial
    for _ in range(9):
        tube = seed["intersect"](tube, image(center, residual, defect, tube))

    # The unpreconditioned full-flow adjoint gives signed mean derivatives
    # along parameter and strength secants, including coincident thresholds.
    root_profile = continuation["make_profile"](gauge, proof.point, table, None, *tube)
    ((f1w, f1L), f1s), ((f2w, f2L), f2s) = [
        adjoint(gauge, row, tube[0], root_profile) for row in gauge.rows]
    determinant = f1w*f2L-f1L*f2w
    assert determinant < 0
    slope = (f2w*f1s-f1w*f2s)/determinant
    assert slope < 0
    inverse_floor = min((1/v).lower() for sample in profile[2] for v in sample[3])
    assert inverse_floor > 3

    enclosures = {}
    for tick in CHECKPOINTS:
        strength = arb(tick)/CHECKPOINT_DENOMINATOR
        p0 = tuple((a+strength*(b-a)).mid() for a, b in zip(*endpoints, strict=True))
        assert all(axis.contains_interior(value) for axis, value in zip(trial, p0, strict=True))
        at = endpoint(integrator, table, p0, strength)
        residual = [dot(row, at) for row in rows]
        box = tube
        for _ in range(12):
            box = seed["intersect"](box, image(p0, residual, defect, box))
        enclosures[tick] = box
    emit({"stage": "root_curve", "target": target, "reference": reference,
          "thresholds": thresholds, "trial_e12": proof.bounds(trial),
          "all_strengths_image_e12": proof.bounds(mapped), "root_tube_e12": proof.bounds(tube),
          "contraction_upper_e12": proof.bounds([norm])[0][1],
          "inverse_alpha_lower_e12": proof.bounds([inverse_floor])[0][0],
          "determinant_e12": proof.bounds([determinant])[0],
          "strength_secant_L_e12": proof.bounds([slope])[0],
          "strength_checkpoint_denominator": CHECKPOINT_DENOMINATOR,
          "checkpoint_w_L_e12": {tick: proof.bounds(box) for tick, box in enclosures.items()}})
    return {tick: box[1] for tick, box in enclosures.items()}, slope


def common_interval(proof, curves, emit):
    bounds = proof.bounds
    (a, slope_a), (b, slope_b) = curves
    gaps = {tick: a[tick]-b[tick] for tick in CHECKPOINTS}
    assert gaps[0] < 0 < gaps[4]
    assert gaps[1] < 0 < gaps[3]
    lower = max(box[1] for box in bounds([a[4], b[4]]))
    upper = min(box[0] for box in bounds([a[0], b[0]]))
    millilog = TICKS//1000
    left = (lower//millilog+1)*millilog
    right = ((upper-1)//millilog)*millilog
    assert lower < left < right < upper
    ends = [arb(x)/TICKS for x in (left, right)]
    interval = ends[0].union(ends[1])
    energies = [1000*value.exp() for value in ends]
    strengths = []
    for values, slope in ((a, slope_a), (b, slope_b)):
        from_zero = (values[0]-interval)/(-slope)
        from_one = 1-(interval-values[4])/(-slope)
        strength = from_zero.intersection(from_one)
        assert 0 < strength < 1
        strengths.append(strength)
    shared_lower = max(box[0] for box in bounds([a[3], b[3]]))
    shared_upper = min(box[1] for box in bounds([a[1], b[1]]))
    assert left < shared_lower < shared_upper < right
    shared_energies = [1000*(arb(tick)/TICKS).exp() for tick in (shared_lower, shared_upper)]
    emit({"stage": "conclusion", "targets": TARGETS, "references": REFERENCES,
          "native_target_copies": 12, "native_reference_copies": 1, "yukawa_flavors": 9,
          "common_L_e12": [left, right], "Q_endpoints_GeV": bounds(energies, 1),
          "common_Q_width_GeV": bounds([energies[1]-energies[0]], 1)[0],
          "margins_from_curve_endpoints_e12": [left-lower, upper-right],
          "independent_strengths_e12": bounds(strengths),
          "shared_strength_open_interval": ["1/4", "3/4"],
          "shared_L_e12": [shared_lower, shared_upper],
          "shared_Q_endpoints_GeV": bounds(shared_energies, 1),
          "strength_checkpoint_denominator": CHECKPOINT_DENOMINATOR,
          "shared_checkpoint_gaps_e12": {tick: bounds([gap])[0] for tick, gap in gaps.items()},
          "common_interval_result": "all_scales_exact",
          "shared_strength_result": "exact_by_strict_opposite_signs"})


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--list-sources", action="store_true")
    args = parser.parse_args()
    directory = args.sources.resolve()
    ctx.prec, ctx.threads = 160, 1
    manifest = source_manifest(directory, args.list_sources)
    if args.list_sources:
        return
    forecast, hashes = manifest
    replay = run_path(str(directory / ENDPOINT_REPLAY))
    proof = replay["Certificate"](directory)
    emit = replay["emit"]
    seed = run_path(str(directory / SEED_REPLAY))
    continuation = run_path(str(directory / "ch39-all-strength-gauge-root-continuation.py"))
    integrator_class = run_path(str(directory / "ch39-raw-mirror-zero-height-entry.py"))["Experiment"]
    integrator = object.__new__(integrator_class)
    integrator.gauge, integrator.point = proof.gauge, proof.point
    ckm = run_path(str(directory / "ch39-flavour-symmetry-gap.py"))["ckm"]
    a, b, c, d = map(arb, proof.feedback["CKM"])
    integrator.mixing_ball = acb_mat(ckm(a.sin(), b.sin(), c.sin(), d))
    emit({"stage": "sources", "public_commit": PIN, "sources_sha256": hashes,
          "model_manifest_sha256": MODEL_DIGEST, "arb_bits": ctx.prec, "arb_threads": ctx.threads})
    proposals = scan(proof, integrator.mixing_ball, emit)
    logs = certify_spectra(directory, proof, seed, forecast, emit)
    with patch.dict(continuation["make_profile"].__globals__, STEPS=1024):
        curves = [root_curve(proof, seed, continuation, integrator, n, ref, logs, guess, emit)
                  for n, ref, guess in zip(TARGETS, REFERENCES, proposals, strict=True)]
    common_interval(proof, curves, emit)


if __name__ == "__main__":
    main()
