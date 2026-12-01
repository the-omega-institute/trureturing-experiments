"""Certify the first actual raw-mirror joint hit in the sealed 28-index cohort."""

from collections import Counter
from contextlib import contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SEAL = "7fb1de0798c9a4b048dfa60f117207b254418b88"
FORECAST_NAME = "raw-mirror-enriched-4194305-forecast"
FORECAST_SHA256 = "812e148593ed6b3d05ee68d60999e7579e344e68a4c9c9b3d511e7fec8b0a7c8"
READOUT_SHA256 = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"
SOURCES = {
    FORECAST_NAME: "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb",
    "raw-mirror-gauge-density-at-99596": "131c493679be65f80b275ce64375897588751684494d41b3860665d4e9c96382",
    "squared-tower-five-representations": "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397",
    "all-strength-gauge-root-continuation": "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
    "four-high-magnetic-targets": "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
}
TARGET, REFERENCE = 4194321, 35
CHORDS = (724, 804)
BOX_BITS, HEIGHT_BITS = 24, 40
TICKS = 10**12
ZERO_GUARDS = {TARGET: 37524902927578, REFERENCE: 1876945321}
RAW_FACES = ((-406000000000, -400800000000), (28245000000000, 28360000000000))
SECANT_FACES = ((-402150000000, -400080000000), (28250000000000, 28295000000000))
NORMALIZED_FACES = ((-435000000000, -423000000000), (28510000000000, 28760000000000))


def load(name):
    path = HERE / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return run_path(str(path))


def sealed_row():
    source = (HERE / f"ch39-{FORECAST_NAME}.json").read_bytes()
    assert sha256(source).hexdigest() == FORECAST_SHA256
    frozen = json.loads(source)
    indices = [row["n"] for row in frozen["rows"]]
    assert len(set(indices)) == len(indices) == 28 and min(indices) == TARGET
    assert frozen["reference"] == REFERENCE and frozen["feedback"] == 1
    row, = [row for row in frozen["rows"] if row["n"] == TARGET]
    pred = row["predictions"]
    calls = {mode: {key: pred[mode][key] for key in ("gauge", "F1", "joint")}
             for mode in ("g", "H", "R")}
    assert [(call["gauge"], call["joint"]) for call in calls.values()] == [(0, 0), (0, 0), (None, None)]
    assert all(call["F1"] is None for call in calls.values())
    ranks = {mode: subset.index(TARGET)+1 for mode, subset in frozen["cohorts"].items()}
    assert set(row["cohorts"]) == set(ranks) == {"g", "H", "R"}
    assert TARGET in frozen["enriched_union"] and TARGET not in frozen["controls"] and not row["control"]
    return {"commit": SEAL, "forecast_sha256": FORECAST_SHA256, "size": len(indices),
            "minimum_selected_index": min(indices), "control": row["control"],
            "enrichment_ranks": ranks, "frozen_calls": calls,
            "R_word_over_2_pow_40": pred["R"]["word"]}


def check_readout_sources(names):
    combined = sha256()
    for name in names:
        filename = f"ch39-{name}.py"
        digest = sha256((HERE / filename).read_bytes()).digest()
        combined.update(filename.encode() + bytes([0]) + digest)
    assert combined.hexdigest() == READOUT_SHA256


def height_cell(word):
    return tuple(arb(2*word+offset)/2**(HEIGHT_BITS+1) for offset in (-1, 1))


def number_and_angles(number, readout, reps, hardy):
    height, record = reps["height_certificate"](number, hardy)
    cut = ZERO_GUARDS[number]
    assert record["cut_ticks"] == [cut, cut+1]
    with ctx.workprec(192):
        word = int((height*2**HEIGHT_BITS+arb(1)/2).floor().unique_fmpz())
        hlo, hhi = height_cell(word)
        assert hlo < height < hhi
        angles, angle_box, distances, ends, turns = [], [], {}, [], []
        for chord, slope in zip(CHORDS, readout.slopes, strict=True):
            lift = height*slope/(2*arb.pi())
            integer = lift.floor().unique_fmpz()
            turn = lift-integer
            tick = int((turn*2**BOX_BITS).floor().unique_fmpz())
            lo, hi = arb(tick)/2**BOX_BITS, arb(tick+1)/2**BOX_BITS
            cell_turn = hlo.union(hhi)*slope/(2*arb.pi())-integer
            assert 0 <= lo < cell_turn < hi <= 1 and lo < turn < hi
            angles.append(2*arb.pi()*turn)
            angle_box.append(2*arb.pi()*lo.union(hi))
            distances[chord] = 2*arb.pi()*max((turn-lo).upper(), (hi-turn).upper())
            ends.append([tick, tick+1])
            turns.append(turn)
    record.update({
        "height_guard_fraction_bits": 24, "height_word_over_2_pow_40": word,
        "turn_box_fraction_bits": BOX_BITS, "turn_box_numerators": ends,
        "actual_turns_e12": readout.raw["bounds"](turns),
        "center_to_box_radians_upper_e12": [
            readout.raw["bounds"]([r])[0][1] for r in distances.values()],
    })
    return height, record, angles, distances, angle_box


def magnetic_records(scanner, reps, angles, distances, bounds):
    with ctx.workprec(128):
        data = scanner["prepare"]()
        _, _, _, links = data
        degree = Counter()
        for i, j, _, p, q in links:
            degree[i] += abs(p)+abs(q)
            degree[j] += abs(p)+abs(q)
        assert max(degree.values()) == 18
        free_negative = reps["FREE_SCHUR_NEGATIVE"]
        half = reps["HALF_DIMENSION"]
        lines = {0: {"inertia_zero_negative_positive": [0, half, half], "index": 0,
                     "wilson_gap_strict_lower_e12": TICKS//10}}
        for power in (1, 2, 3):
            point = scanner["certify"](data, [power*a for a in angles])
            assert point["status"] == "invertible"
            index = point["I"]
            assert point["negative"]-free_negative == index == free_negative-point["positive"]
            motion = 18*power*max(distances.values())
            gap = arb(point["schur_ticks"])/TICKS-motion
            assert gap > 0
            full_gap = 1/(10+100*(20+400/gap))
            full_ticks = bounds([full_gap])[0][0]
            assert full_ticks > 0
            lines[power] = {
                "index": index, "center_schur_inertia_negative_positive": [point["negative"], point["positive"]],
                "center_schur_gap_lower_e12": point["schur_ticks"],
                "box_schur_motion_upper_e12": bounds([motion])[0][1],
                "box_schur_gap_lower_e12": bounds([gap])[0][0],
                "inertia_zero_negative_positive": [0, half+index, half-index],
                "wilson_gap_strict_lower_e12": full_ticks,
            }
        assert lines[1]["index"] == 3
        return {"lines": lines, "weak_power": 1, "color_chain": "identity",
                "representations": reps["representation_invariants"](lines, 1)}


class GaugeProof:
    def __init__(self, readout, continuation):
        self.raw = readout.raw
        self.gauge = readout.gauge
        self.refined = readout.refined
        self.point = readout.point
        self.feedback = readout.feedback
        self.faces = readout.true_faces
        self.continuation = continuation
        self.bounds = self.raw["bounds"]

    @contextmanager
    def integration_steps(self, steps):
        settings = self.feedback["normalized_feedback"].__globals__
        previous = settings["STEPS"]
        settings["STEPS"] = steps
        try:
            yield
        finally:
            settings["STEPS"] = previous

    def image_for(self, table):
        def image(box, strength):
            return self.feedback["parameter_image"](
                self.gauge, self.refined, self.point, table, None, None, box, strength)
        return image

    def inward(self, faces, image_for, strength):
        box = tuple((arb(lo)/TICKS).union(arb(hi)/TICKS) for lo, hi in faces)
        assert all(lo < axis < hi for (lo, hi), axis in zip(self.faces, box, strict=True))
        mapped, record = image_for(box, strength)
        margins = [[a-lo, hi-b] for (lo, hi), (a, b)
                   in zip(faces, self.bounds(mapped), strict=True)]
        assert all(margin > 0 for pair in margins for margin in pair), margins
        return box, {"exact_box_e12": faces, "strict_inward_margins_e12": margins, "image": record}

    def contraction(self, table, box):
        jacobian = self.gauge.enclosure(table, None, *box, 64)
        inverse = self.refined["preconditioner"](jacobian)
        assert inverse is not None
        # Identical to the fixed preconditioner used by parameter_image on this box.
        dot = self.point["dot"]
        rows = [tuple(dot(row, column) for column in zip(*self.gauge.rows)) for row in inverse]
        profile = self.continuation["make_profile"](self.gauge, self.point, table, None, *box)
        (a, b), (c, d) = [self.continuation["adjoint_row"](self.gauge, row, box[0], profile)[0]
                          for row in rows]
        weight = 16
        norm = max((abs(1-a)+weight*abs(b)).upper(), (abs(1-d)+abs(c)/weight).upper())
        upper = self.bounds([norm])[0][1]
        assert upper < TICKS
        return {"contraction_upper_e12": upper, "parameter_weight_ratio_L_to_w": weight,
                "preconditioned_derivatives_e12": [self.bounds(row) for row in ((a, b), (c, d))]}

    def complete_count(self, table, faces, strength, steps):
        image_for = self.image_for(table)
        with self.integration_steps(steps):
            box, existence = self.inward(faces, image_for, strength)
            outer, coverage = self.raw["constrain_roots"](
                self.gauge.window, image_for, strength, rounds=12)
        assert outer is not None
        assert all(arb(lo)/TICKS < axis < arb(hi)/TICKS
                   for (lo, hi), axis in zip(faces, outer, strict=True))
        uniqueness = self.contraction(table, box)
        return outer, {
            "existence": existence, "uniqueness": uniqueness,
            "closed_window_coverage": coverage, "feedback_steps_per_segment": steps,
            "closed_window_root_count": 1,
        }

    def endpoint(self, table, start, steps):
        with self.integration_steps(steps):
            root, refinement = self.raw["constrain_roots"](
                start, self.image_for(table), arb(1), rounds=6)
            assert root is not None
            couplings = self.raw["coupling"](self.gauge, self.feedback, self.point, table, root, arb(1))
        assert all(lo < v < hi for (lo, hi), v in zip(self.faces, root, strict=True))
        energy = 1000*root[1].exp()
        return energy, {"feedback_steps_per_segment": steps, "refinement": refinement,
                        "energy_GeV": self.bounds([energy], 1)[0], **couplings}


def replay():
    sealed = sealed_row()
    forecast = load(FORECAST_NAME)
    check_readout_sources(forecast["PINNED_READOUT_SOURCES"])
    readout = forecast["Readouts"](HERE)
    density = load("raw-mirror-gauge-density-at-99596")
    reps = load("squared-tower-five-representations")
    hardy = load("four-high-magnetic-targets")["hardy_z"]
    proof = GaugeProof(readout, load("all-strength-gauge-root-continuation"))

    towers, heights, spectra = {}, {}, {}
    for number in (REFERENCE, TARGET):
        height, zero, angles, distances, angular_box = number_and_angles(number, readout, reps, hardy)
        heights[number] = height
        spectra[number], tower = density["raw_spectrum"](
            readout.raw, readout.arcs, height, distances, angular_box)
        towers[number] = {"numbering_and_clocks": zero, "five_charge_spectra": tower}
        if number == TARGET:
            magnetic = magnetic_records(
                readout.load("free-reference-candidate-magnetic-index"), reps,
                angles, distances, proof.bounds)

    table, thresholds = readout.raw["threshold_table"](proof.gauge, spectra[REFERENCE], spectra[TARGET])
    outer, actual = proof.complete_count(table, RAW_FACES, arb(0).union(1), steps=512)
    raw_energy, raw_endpoint = proof.endpoint(table, outer, steps=4096)
    actual.update({"feedback_strength": [0, 1], "angle_domain": "target box times reference box",
                   "thresholds": thresholds, "t1": raw_endpoint})

    secant_height = height_cell(sealed["R_word_over_2_pow_40"])
    assert secant_height[1] < heights[TARGET]
    secant_spectrum = readout.spectra(secant_height[0].union(secant_height[1]))
    secant_table, secant_thresholds = readout.raw["threshold_table"](
        proof.gauge, spectra[REFERENCE], secant_spectrum)
    secant_outer, post_hoc = proof.complete_count(secant_table, SECANT_FACES, arb(1), steps=2048)
    _, secant_endpoint = proof.endpoint(secant_table, secant_outer, steps=4096)
    post_hoc.update({"feedback_strength": [1, 1], "height_cell_numerators": [
        2*sealed["R_word_over_2_pow_40"]-1, 2*sealed["R_word_over_2_pow_40"]+1],
        "height_cell_fraction_bits": HEIGHT_BITS+1, "thresholds": secant_thresholds,
        "t1": secant_endpoint, "score_use": "none"})

    normalized_levels = [reps["squared_levels"](proof.gauge, readout.arcs.model, heights[n])
                         for n in (REFERENCE, TARGET)]
    normalized_table, normalized_thresholds = readout.raw["threshold_table"](proof.gauge, *normalized_levels)
    normal_box, normal_existence = proof.inward(NORMALIZED_FACES, proof.image_for(normalized_table), arb(1))
    normal_energy, normal_endpoint = proof.endpoint(normalized_table, normal_box, steps=4096)
    assert raw_energy < normal_energy
    difference = normal_energy-raw_energy
    return {
        "experiment": "ch39-4194321-actual-joint-continuation",
        "source_sha256": SOURCES, "readout_sources_sha256": READOUT_SHA256,
        "sealed_cohort": sealed, "target": TARGET, "reference": REFERENCE,
        "towers": towers, "first_dirichlet_pole_e9": proof.bounds([readout.arcs.first_pole], 10**9)[0],
        "actual_raw": actual, "actual_frozen_label_rule": {"gauge": 1, "F1": 3, "joint": 1},
        "target_box_magnetic": magnetic, "post_hoc_secant_gauge": post_hoc,
        "actual_t1_normalized_comparison": {
            "existence": normal_existence, "thresholds": normalized_thresholds,
            "t1": normal_endpoint, "normalized_minus_raw_energy_GeV": proof.bounds([difference], 1)[0],
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    print(json.dumps(replay(), sort_keys=True, separators=(",", ":"), allow_nan=False))
