"""Enclose all raw-mirror gauge meetings of two fixed actual targets."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

BASELINE = "a894fdacc011df9cf55f87a26db9990242e087b6"
FORECAST = "raw-mirror-enriched-4194305-forecast"
SOURCE_HASHES = {
    FORECAST + ".py": "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb",
    "raw-mirror-gauge-density-at-99596.md": "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "4194321-actual-joint-continuation.md": "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
}
READOUT_HASH = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"
GUARDS = {35: 1876945321, 99596: 1252427438599, 4194321: 37524902927578}
TARGETS = (99596, 4194321)
CHORDS = (724, 804)
SCALE = 10**12
TURN_SCALE = 2**24
LOCAL = {
    99596: (("-.414", "-.401"), ("28.16", "28.52")),
    4194321: (("-.406", "-.4008"), ("28.245", "28.36")),
}


def checked_sources(directory):
    def load(name):
        return run_path(str(directory / f"ch39-{name}.py"))

    for name, expected in SOURCE_HASHES.items():
        assert sha256((directory / f"ch39-{name}").read_bytes()).hexdigest() == expected
    forecast = load(FORECAST)
    combined = sha256()
    for name in forecast["PINNED_READOUT_SOURCES"]:
        filename = f"ch39-{name}.py"
        digest = sha256((directory / filename).read_bytes()).digest()
        combined.update(filename.encode() + bytes([0]) + digest)
    assert combined.hexdigest() == READOUT_HASH
    return load, forecast


def ball(lo, hi):
    return arb(lo).union(arb(hi))


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def actual_turns(model, number):
    cut = GUARDS[number]
    height = ball(arb(cut)/TURN_SCALE, arb(cut+1)/TURN_SCALE)
    turns = []
    for chord in CHORDS:
        lift = height*(model["theta"](chord)-model["theta"](244))/(2*arb.pi())
        integer = lift.floor().unique_fmpz()
        turn = lift-integer
        assert 0 < turn < 1
        turns.append(turn)
    return tuple(turns)


def spectrum(raw, arcs, turns):
    """Use ordinal inertia probes at uniform angle-box endpoints in energy."""
    angular = {d: acb(0, 4*arb.pi()*x).exp()
               for d, x in zip(CHORDS, turns, strict=True)}
    center = {d: acb(0, 4*arb.pi()*x.mid()).exp()
              for d, x in zip(CHORDS, turns, strict=True)}

    def links(factors, q):
        return [(g*factors.get(d, 1))**q
                * (arcs.coefficients[d][q] if d in CHORDS else 1)
                for _, _, d, g in arcs.edges]

    levels = []
    energy_records = []
    for q in raw["CHARGES"]:
        wide = links(angular, q)
        point = links(center, q)
        assert arcs.count(arb(0), wide) == 0
        assert arcs.count(arb(raw["HEAVY_TEST"]), wide) == 9
        row = []
        for rank, candidate in enumerate(arcs.float_levels(point)):
            endpoints = []
            for direction in (-1, 1):
                radius = arb("2e-8")
                for _ in range(24):
                    trial = (arb(candidate)+direction*radius).mid()
                    if 0 < trial < 16:
                        try:
                            count = arcs.count(trial, wide)
                        except (AssertionError, ZeroDivisionError):
                            count = None
                        if count is not None and ((count <= rank) if direction == -1 else (count > rank)):
                            endpoints.append(trial)
                            break
                    radius *= 2
                else:
                    raise ArithmeticError(f"Unresolved rank {rank+1} of charge {q}")
            energy = ball(*endpoints)
            assert 0 < energy < 16
            row.append(energy)
        levels.append([energy.log()/2-arb(32).log() for energy in row])
        energy_records.append(raw["bounds"](row))
    return levels, energy_records


class Certificate:
    def __init__(self, directory):
        load, forecast = checked_sources(directory)
        self.raw = load("raw-mirror-amplitude-gauge-meetings")
        self.feedback = load("light-yukawa-full-magnetic-rectangles")
        self.refined = load("refined-340-gauge")
        self.point = load("light-yukawa-magnetic-targets")
        replica = load("one-doubled-replica-full-feedback")
        free = load("free-reference-chiral-gauge")
        self.gauge = replica["fixed_table_flow"](self.refined, free)
        self.feedback["check_inputs"](self.gauge, self.point, load("flavour-symmetry-gap")["ckm"])
        self.model = free["same"]["load_model"]()
        native = self.gauge.charged["equal"]["native"]
        inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        self.arcs = self.raw["ArcSpectrum"](
            self.model, forecast["Readouts"].inertia_with_fallback(inertia))
        assert self.gauge.charged["charges"] == self.raw["CHARGES"]
        assert self.gauge.charged["high"].overlaps(
            arb(self.raw["HEAVY_TEST"]).log()/2-arb(32).log())
        self.bounds = self.raw["bounds"]
        self.strength = ball(0, 1)
        self.targets = {}

    def tower(self, turns, name):
        levels, energies = spectrum(self.raw, self.arcs, turns)
        emit({"stage": "spectrum", "tower": name, "turns_e12": self.bounds(turns),
              "energy_e12": energies, "log_mass_e12": [self.bounds(row) for row in levels],
              "negative_inertias_at_0_20000_per_charge": [[0, 9]]*5})
        return levels

    def image(self, table, box, steps):
        self.feedback["normalized_feedback"].__globals__["STEPS"] = steps
        return self.feedback["parameter_image"](
            self.gauge, self.refined, self.point, table, None, None, box, self.strength)

    def meeting(self, number, reference, phase):
        table, thresholds = self.raw["threshold_table"](
            self.gauge, reference, self.targets[number])
        # Cover the entire closed parameter window, independently of existence.
        outer = self.gauge.window
        history = []
        for steps in (512,)*8 + (2048,)*4:
            mapped, record = self.image(table, outer, steps)
            history.append({"steps": steps, **record})
            if not all(a.overlaps(b) for a, b in zip(outer, mapped, strict=True)):
                emit({"stage": "meeting", "reference": phase, "target": number,
                      "thresholds": thresholds, "root_status": "absent", "necessary_images": history})
                return None, False
            outer = tuple(a.intersection(b) for a, b in zip(outer, mapped, strict=True))
        # Test Brouwer existence independently, using the published inner-box faces.
        faces = LOCAL[number]
        local = tuple(ball(lo, hi) for lo, hi in faces)
        mapped, record = self.image(table, local, 2048)
        margins = [[low-int(Fraction(lo)*SCALE), int(Fraction(hi)*SCALE)-high]
                   for (lo, hi), (low, high) in zip(faces, self.bounds(mapped), strict=True)]
        inward = all(v > 0 for pair in margins for v in pair)
        assert -arb(9)/20 < local[0] < -arb(2)/5
        assert 12*self.gauge.log10 < local[1] < 13*self.gauge.log10
        emit({"stage": "meeting", "reference": phase, "target": number,
              "thresholds": thresholds, "root_status": "exists_per_strength" if inward else "unknown",
              "window_e12": self.bounds(self.gauge.window), "necessary_images": history,
              "all_roots_e12": self.bounds(outer),
              "energy_GeV": self.bounds([1000*outer[1].exp()], 1)[0],
              "existence": {"exact_box": faces, "inward_margins_e12": margins, "map": record}})
        return outer, inward

    def comparison(self, reference, phase):
        meetings = [self.meeting(n, reference, phase) for n in TARGETS]
        left, right = [r[0] for r in meetings]
        if left is None or right is None:
            status = "at_least_one_target_absent"
            delta = energy_difference = None
        else:
            delta = left[1]-right[1]
            energy_difference = 1000*(left[1].exp()-right[1].exp())
            status = "separated" if not delta.contains(0) else "unresolved"
        existence = [r[1] for r in meetings]
        emit({"stage": "comparison", "reference": phase, "status": status,
              "existence_per_strength": existence,
              "L_99596_minus_L_4194321_e12": None if delta is None else self.bounds([delta])[0],
              "Q_99596_minus_Q_4194321_GeV": None if energy_difference is None
              else self.bounds([energy_difference], 1)[0]})
        assert status == "separated" and all(existence), (phase, status, existence)
        assert delta > 0 and energy_difference > 0
        return status


def main():
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    proof = Certificate(args.sources)
    emit({"stage": "sources", "commit": BASELINE, "source_hashes": SOURCE_HASHES,
          "readout_hash": READOUT_HASH, "height_guards_numerators": GUARDS,
          "height_guard_denominator": TURN_SCALE, "targets": TARGETS,
          "target_copies_each": 12, "reference_copies": 1, "strengths": [[0, 1], [0, 1]]})
    for number in TARGETS:
        proof.targets[number] = proof.tower(actual_turns(proof.model, number), number)
    reference_turns = actual_turns(proof.model, 35)
    reference = proof.tower(reference_turns, 35)
    proof.comparison(reference, "actual_35")
    # Positive-area closed reference domain strictly containing the actual point.
    ends = ((5666371, 5666627), (5521157, 5521413))
    turns = tuple(ball(arb(lo)/TURN_SCALE, arb(hi)/TURN_SCALE) for lo, hi in ends)
    assert all(a.contains_interior(b) for a, b in zip(turns, reference_turns, strict=True))
    reference = proof.tower(turns, "reference_box")
    status = proof.comparison(reference, "reference_box")
    area = Fraction((ends[0][1]-ends[0][0])*(ends[1][1]-ends[1][0]), TURN_SCALE**2)
    emit({"stage": "scope", "reference_box_numerators": ends,
          "denominator": TURN_SCALE, "certified_reference_area": str(area),
          "box_status": status, "outside_box": "unresolved",
          "unresolved_reference_area": str(1-area)})


if __name__ == "__main__":
    main()
