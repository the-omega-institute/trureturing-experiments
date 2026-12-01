"""Certify all-strength gauge crossings and the five finite Wilson representations."""

from fractions import Fraction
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
SCALE = 10**12
HEIGHT_SCALE = 2**24
REFERENCE = 35
CHARGES = (1, -4, 6, 2, -3)
BOXES = {
    78596: (("-.420", "-.401"), ("28.22", "28.56")),
    91038: (("-.427", "-.407"), ("28.32", "28.66")),
    99596: (("-.445", "-.424"), ("28.52", "28.86")),
}
EXPECTED = {78596: (3, 0, 3, 0), 91038: (3, 0, 3, 0), 99596: (3, 0, 2, 0)}
REPRESENTATIONS = (("Q", 1, (1, -1), 3), ("L", -3, (1, -1), 1),
                   ("u^c", -4, (0,), 3), ("d^c", 2, (0,), 3), ("e^c", 6, (0,), 1))
SOURCES = {
    "one-doubled-replica-full-feedback": "0689c10a31cc43f04d367dea58a6cb18b75d6de24db1701c300ca2a3260a937b",
    "free-reference-chiral-gauge": "8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5",
    "refined-340-gauge": "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "light-yukawa-magnetic-targets": "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc",
    "flavour-symmetry-gap": "bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990",
    "four-high-magnetic-targets": "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "free-reference-candidate-magnetic-index": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
}
HALF_DIMENSION = 2*13**4
FREE_SCHUR_NEGATIVE = 518


def load(name):
    path = ROOT/f"ch39-{name}.py"
    expected = SOURCES[name]
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return run_path(str(path))


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def height_certificate(number, hardy_z):
    with ctx.workprec(192):
        zero = acb.zeta_zero(number)
        assert zero.real == arb(1)/2
        height = zero.imag
        tick = int((height*HEIGHT_SCALE).floor().unique_fmpz())
        left, right = (arb(k)/HEIGHT_SCALE for k in (tick, tick+1))
        assert left < height < right
        counts = [int(x.zeta_nzeros().unique_fmpz()) for x in (left, right)]
        assert counts == [number-1, number]
        a, b = (hardy_z(x) for x in (left, right))
        assert a < 0 < b or b < 0 < a
        return height, {"cut_ticks": [tick, tick+1], "counts": counts,
                        "hardy_z_signs": [1 if a > 0 else -1, 1 if b > 0 else -1],
                        "height": height.str(30, more=True)}


def squared_levels(gauge, model, height):
    phases = {chord: factor**2 for chord, factor in model["phases"](height).items()}
    assert set(phases) == {724, 804}
    levels = gauge.charged["phase_spectra"](model, phases, radius_text="1e-12")
    assert len(levels) == len(CHARGES)
    assert all(len(row) == 9 for row in levels)
    assert all(mass.rad() < arb("1e-10") for row in levels for mass in row)
    return levels


def gauge_certificate(gauge, refined, feedback, point, table, endpoints):
    box = tuple(arb(lo).union(arb(hi)) for lo, hi in endpoints)
    assert all(outer.contains_interior(inner) for outer, inner in zip(gauge.window, box, strict=True))
    _, record = feedback["parameter_image"](
        gauge, refined, point, table, None, None, box, arb(0).union(1))
    image_e12 = record["all_strengths_image_e12"]
    # Compare outward-rounded images against the exact rational faces.
    margins = []
    for (lo, hi), (image_lo, image_hi) in zip(endpoints, image_e12, strict=True):
        left, right = int(Fraction(lo)*SCALE), int(Fraction(hi)*SCALE)
        margins.append([image_lo-left, right-image_hi])
    assert all(value > 0 for pair in margins for value in pair)
    assert record["minimum_inverse_alpha_lower_e12"] > 3*SCALE
    return {"box": endpoints, "feedback_interval": [0, 1],
            "map_image_e12": image_e12, "inward_margins_e12": margins,
            "minimum_inverse_alpha_lower_e12": record["minimum_inverse_alpha_lower_e12"]}


def magnetic_lines(scanner, data, angles):
    lines = {0: {"inertia_zero_negative_positive": [0, HALF_DIMENSION, HALF_DIMENSION],
                 "index": 0, "wilson_gap_strict_lower_e12": SCALE//10}}
    for power in range(1, 5):
        result = scanner["certify"](data, tuple(power*angle for angle in angles))
        assert result["status"] == "invertible"
        index = result["negative"]-FREE_SCHUR_NEGATIVE
        assert index == result["I"] == FREE_SCHUR_NEGATIVE-result["positive"]
        lines[power] = {
            "inertia_zero_negative_positive": [0, HALF_DIMENSION+index, HALF_DIMENSION-index],
            "index": index,
            "schur_gap_strict_lower_e12": result["schur_ticks"],
            "wilson_gap_strict_lower_e12": result["wilson_ticks"],
        }
    return lines


def representation_invariants(lines, weak_power):
    rows = {}
    for name, charge, weak_weights, colors in REPRESENTATIONS:
        assert all((charge+weak_power*w) % 2 == 0 for w in weak_weights)
        signed_powers = [(charge+weak_power*w)//2 for w in weak_weights]
        blocks = [lines[abs(power)] for power in signed_powers]
        inertia = [colors*sum(counts) for counts in zip(
            *(block["inertia_zero_negative_positive"] for block in blocks), strict=True)]
        per_color = sum(block["index"] for block in blocks)
        index = (inertia[1]-inertia[2])//2
        assert index == colors*per_color
        rows[name] = {
            "signed_line_powers": signed_powers,
            "color_multiplicity": colors,
            "inertia_zero_negative_positive": inertia,
            "wilson_gap_strict_lower_e12": min(b["wilson_gap_strict_lower_e12"] for b in blocks),
            "index_per_color_or_singlet": per_color,
            "full_index": index,
            "three_generation_full_index": 3*colors*len(weak_weights),
        }
    return rows


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    fixed = load("one-doubled-replica-full-feedback")
    free = load("free-reference-chiral-gauge")
    refined = load("refined-340-gauge")
    feedback = load("light-yukawa-full-magnetic-rectangles")
    point = load("light-yukawa-magnetic-targets")
    ckm = load("flavour-symmetry-gap")["ckm"]
    hardy_z = load("four-high-magnetic-targets")["hardy_z"]
    scanner = load("free-reference-candidate-magnetic-index")
    ctx.threads = 1
    ctx.prec = 160
    gauge = fixed["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, ckm)
    model = free["same"]["load_model"]()
    ctx.prec = 160

    emit({"kind": "inputs", "source_sha256": SOURCES, "reference": REFERENCE,
          "height_cut_denominator": HEIGHT_SCALE, "charges": CHARGES, "gap_scale": SCALE,
          "target_copies": 12, "reference_copies": 1, "tower_clock_power": 2,
          "magnetic_h": 1, "wilson_mass": "139/40"})
    ref_height, ref_proof = height_certificate(REFERENCE, hardy_z)
    reference = squared_levels(gauge, model, ref_height)
    emit({"kind": "reference_height", "zero": REFERENCE, **ref_proof})
    targets = {}
    for number, box in BOXES.items():
        height, height_proof = height_certificate(number, hardy_z)
        target = squared_levels(gauge, model, height)
        table = [ref+12*row for ref, row in zip(reference, target, strict=True)]
        assert all(len(row) == 117 for row in table)
        proof = gauge_certificate(gauge, refined, feedback, point, table, box)
        emit({"kind": "gauge", "zero": number, "height": height_proof, **proof})
        targets[number] = tuple((model["theta"](d)-model["theta"](244))*height
                                for d in (724, 804))

    with ctx.workprec(128):
        magnetic = scanner["prepare"]()
        for number, angles in targets.items():
            lines = magnetic_lines(scanner, magnetic, angles)
            assert tuple(lines[k]["index"] for k in range(1, 5)) == EXPECTED[number]
            emit({"kind": "magnetic", "zero": number, "lines": lines,
                  "representations_s1": representation_invariants(lines, 1),
                  "representations_s5": representation_invariants(lines, 5)})


if __name__ == "__main__":
    main()
