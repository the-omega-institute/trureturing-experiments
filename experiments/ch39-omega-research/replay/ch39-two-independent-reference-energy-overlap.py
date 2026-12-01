"""Certify a uniform common scale interval and the order at self-reference."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


PIN = "4b1b1a102fc71ac81676f2de4bc19a0cbce30aa9"
ENDPOINT_REPLAY = "ch39-two-zero-energy-varying-reference.py"
SOURCE_HASHES = {
    ENDPOINT_REPLAY: "1e79551c534354b373520733aef1e108ea0e1236502bf693944f5dd44cdb3abd",
    "ch39-two-target-reference-existence-domain.md":
        "4b4da809d9fb8428e966967044abe6d10ca26e6ae67992f316adca17804877cc",
    "ch39-two-zero-paired-flow-reference-residual.md":
        "06177e24c025b45b675b72c478f3df0f4ff7af11d84975a099464067a305a4cd",
    "ch39-two-zero-paired-flow-reference-residual.py":
        "5b4df9513e8734b9acb7a7c6d12344b8c16bbedd1d7a44b4b80023361bdf36ef",
    "ch39-dilated-zero-phase-independence.md":
        "0ce557a438eed6721e33bbbd47111fbff5c41fc5a6c737174e93345657d45bd2",
}
PHASE_NUMERATORS = {"low": (15, 28), "high": (127, 62)}
PHASE_DENOMINATOR = 256
STEPS = 2048
LOCAL_BOXES = {
    (99596, "low"): (("-.407", "-.402"), ("28.28", "28.38")),
    (99596, "high"): (("-.420", "-.413"), ("28.42", "28.55")),
    (99596, "self"): (("-.419", "-.411"), ("28.41", "28.54")),
    (4194321, "low"): (("-.404", "-.4005"), ("28.24", "28.34")),
    (4194321, "high"): (("-.417", "-.410"), ("28.39", "28.52")),
    (4194321, "self"): (("-.416", "-.408"), ("28.37", "28.50")),
}
TICKS = 10**12
MILLI_LOG_STEP = TICKS//1000
SHARED_LOG_GAP_LOWER_TICKS = 3465391773


def enclose_roots(proof, target, reference, name):
    table, thresholds = proof.raw["threshold_table"](proof.gauge, reference, target)
    faces = LOCAL_BOXES[name]
    outer = tuple(arb(lo).union(arb(hi)) for lo, hi in faces)
    assert -arb(9)/20 < outer[0] < -arb(2)/5
    assert 12*proof.gauge.log10 < outer[1] < 13*proof.gauge.log10
    mapped, record = proof.image(table, outer, STEPS)
    margins = [[low-int(Fraction(lo)*TICKS), int(Fraction(hi)*TICKS)-high]
               for (lo, hi), (low, high) in zip(faces, proof.bounds(mapped), strict=True)]
    # The image lies inside the exact box. Brouwer and public uniqueness put
    # the only root there at every fixed strength, including both endpoints.
    assert all(margin > 0 for pair in margins for margin in pair), (name, margins)
    minimum_inverse = record["minimum_inverse_alpha_lower_e12"]
    for _ in range(3):
        outer = tuple(axis.intersection(image) for axis, image in zip(outer, mapped, strict=True))
        mapped, record = proof.image(table, outer, STEPS)
        minimum_inverse = min(minimum_inverse, record["minimum_inverse_alpha_lower_e12"])
    outer = tuple(axis.intersection(image) for axis, image in zip(outer, mapped, strict=True))
    assert minimum_inverse > 3*TICKS
    proof.raw["emit"]({
        "stage": "root_enclosure", "target": name[0], "reference": name[1],
        "all_roots_w_L_e12": proof.bounds(outer),
        "Q_GeV": proof.bounds([1000*outer[1].exp()], 1)[0],
        "minimum_inverse_alpha_lower_e12": minimum_inverse, "thresholds": thresholds,
        "exact_local_box": faces, "inward_margins_e12": margins,
    })
    return outer[1]


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent)
    sources = parser.parse_args().sources.resolve()
    for name, digest in SOURCE_HASHES.items():
        if sha256((sources / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source SHA-256 mismatch: {name}")

    ctx.prec, ctx.threads = 160, 1
    replay = run_path(str(sources / ENDPOINT_REPLAY))
    proof = replay["Certificate"](sources)
    targets = replay["TARGETS"]
    emit, bounds = proof.raw["emit"], proof.bounds
    clock_edges = [g for _, _, d, g in proof.arcs.edges if d in replay["CHORDS"]]
    assert len(clock_edges) == 12 and all(abs(g) < arb(11)/10 for g in clock_edges)
    assert all(abs(x) < arb(1)/10 for row in proof.gauge.b for x in row)
    assert all(abs(x) < arb(11)/100 for matrix in proof.gauge.m for row in matrix for x in row)
    assert 12*2*4*arb.pi()*6*arb(11)/10 < 2000
    emit({
        "stage": "sources", "commit": PIN, "source_hashes": SOURCE_HASHES,
        "endpoint_source_hashes": {f"ch39-{name}": digest for name, digest in replay["SOURCE_HASHES"].items()},
        "endpoint_readout_sha256": replay["READOUT_HASH"],
        "height_guard_numerators": {n: replay["GUARDS"][n] for n in targets},
        "height_guard_denominator": replay["TURN_SCALE"],
        "reference_phase_numerators": PHASE_NUMERATORS,
        "reference_phase_denominator": PHASE_DENOMINATOR,
        "feedback_strengths": [[0, 1], [0, 1]], "steps_per_segment": STEPS,
        "target_copies_per_run": 12, "reference_copies_per_run": 1,
    })

    actual_towers = {
        n: proof.tower(replay["actual_turns"](proof.model, n), n) for n in targets
    }
    reference_towers = {
        label: proof.tower(tuple(arb(x)/PHASE_DENOMINATOR for x in pair), label)
        for label, pair in PHASE_NUMERATORS.items()
    }

    brackets = {label: [] for label in reference_towers}
    self_scales = []
    for target, tower in actual_towers.items():
        for label, reference in reference_towers.items():
            scale = enclose_roots(proof, tower, reference, (target, label))
            brackets[label].append(bounds([scale])[0])
        self_scales.append(enclose_roots(proof, tower, tower, (target, "self")))

    low_ceiling = max(hi for _, hi in brackets["low"])
    high_floor = min(lo for lo, _ in brackets["high"])
    # Keep strictly inside the endpoint bounds and use exact millilog endpoints.
    low_ticks = (low_ceiling//MILLI_LOG_STEP+1)*MILLI_LOG_STEP
    high_ticks = ((high_floor-1)//MILLI_LOG_STEP)*MILLI_LOG_STEP
    assert low_ceiling < low_ticks < high_ticks < high_floor
    left, right = arb(low_ticks)/TICKS, arb(high_ticks)/TICKS
    low_energy, high_energy = 1000*left.exp(), 1000*right.exp()
    self_gap = self_scales[0]-self_scales[1]
    assert self_gap > 0

    emit({
        "stage": "conclusion", "targets": targets,
        "uniform_common_L_e12": [low_ticks, high_ticks],
        "uniform_common_Q_endpoints_GeV": bounds([low_energy, high_energy], 1),
        "uniform_common_Q_endpoints_over_1e15_GeV_e12": bounds([low_energy/10**15, high_energy/10**15]),
        "uniform_common_Q_width_GeV": bounds([high_energy-low_energy], 1)[0],
        "uniform_common_Q_hi_over_Q_lo_e12": bounds([(right-left).exp()])[0],
        "endpoint_margins_e12": [low_ticks-low_ceiling, high_floor-high_ticks],
        "self_L_a_minus_L_b_e12": bounds([self_gap])[0],
        "self_Q_a_over_Q_b_e12": bounds([self_gap.exp()])[0],
        "self_Q_a_minus_Q_b_GeV": bounds([1000*(self_scales[0].exp()-self_scales[1].exp())], 1)[0],
        "shared_reference_L_gap_lower_e12_from_pinned_theorem": SHARED_LOG_GAP_LOWER_TICKS,
        "phase_L_lipschitz_bound_from_pinned_adjoint": 3*10**10,
    })


if __name__ == "__main__":
    main()
