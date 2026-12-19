"""Replay two fixed-support dual certificates using regenerated oscillator boxes."""

import argparse
from base64 import b64decode
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import isfinite
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
UNIFORM = HERE.parent / "uniform60"
sys.path.insert(0, str(UNIFORM))
from arb_inputs import B, C, PI, generate, pair, target

TURNS = {
    "regular": tuple(range(0, 240, 5)),
    "refined": tuple(40 * block + slot for block in range(6)
                     for slot in (0, 4, 8, 12, 25, 28, 32, 36)),
}
RADIUS = 64
MODES = RADIUS * RADIUS + 1
LATTICE = 2**60
PAYOFF_SCALE = 10**12
MIXTURE_SCALE = 10**9
DIRECTION_SCALE = 10**6
DOUBLE_PAIR = struct.Struct("<dd")

MULTIPLICITIES = Counter(
    m * m + n * n for m in range(-RADIUS, RADIUS + 1)
    for n in range(-RADIUS, RADIUS + 1)
)
ROWS = tuple(
    tuple((h, s, 2 * MULTIPLICITIES[s])
          for s in range(RADIUS * RADIUS - h * h) if MULTIPLICITIES[s])
    for h in range(1, RADIUS)
)
HIGH_GROUPS = tuple(group for row in ROWS[2:] for group in row)
GROUP_COUNT = 2 + len(HIGH_GROUPS)


def read_cuts(layout):
    with gzip.open(HERE / f"{layout}-certificate.json.gz", "rt") as stream:
        certificate = json.load(stream)
    assert certificate["class"] == layout
    assert certificate["direction_denominator"] == DIRECTION_SCALE
    assert certificate["mixture_denominator"] == MIXTURE_SCALE
    expected_count = {"regular": 47, "refined": 45}[layout]
    assert len(certificate["cuts"]) == expected_count
    cuts = []
    ids = [entry["id"] for entry in certificate["cuts"]]
    assert all(type(label) in (int, str) for label in ids) and len(set(ids)) == len(ids)
    for entry in certificate["cuts"]:
        mask = b64decode(entry["membership_bitset_base64"], validate=True)
        assert len(mask) == (GROUP_COUNT + 7) // 8
        assert int.from_bytes(mask, "little").bit_length() <= GROUP_COUNT
        selection = tuple(i for i in range(GROUP_COUNT) if mask[i // 8] & (1 << (i % 8)))
        real, imaginary = entry["direction_numerators"]
        mass = entry["mixture_numerator"]
        assert type(real) is int and type(imaginary) is int and type(mass) is int
        assert real * real + imaginary * imaginary <= DIRECTION_SCALE**2 and mass > 0
        cuts.append((selection, Fraction(real, DIRECTION_SCALE),
                     Fraction(imaginary, DIRECTION_SCALE), mass))
    assert sum(cut[3] for cut in cuts) == MIXTURE_SCALE
    return tuple(cuts)


def lattice_interval(data, group):
    h, s, multiplicity = group
    center, radius = DOUBLE_PAIR.unpack_from(data, DOUBLE_PAIR.size * ((h - 1) * MODES + s))
    assert isfinite(center) and isfinite(radius) and radius >= 0
    center_num, center_den = center.as_integer_ratio()
    radius_num, radius_den = radius.as_integer_ratio()
    primary = center_num * LATTICE
    outward_radius = -((-radius_num * LATTICE) // radius_den)
    return (multiplicity * (primary // center_den - outward_radius),
            multiplicity * (-((-primary) // center_den) + outward_radius))


def scalar_intervals(data):
    assert len(data) == RADIUS * MODES * DOUBLE_PAIR.size
    bottom = []
    for row in ROWS[:2]:
        lo, hi = zip(*(lattice_interval(data, group) for group in row), strict=True)
        bottom.append((sum(lo), sum(hi)))
    return tuple(zip(*bottom, *(lattice_interval(data, group) for group in HIGH_GROUPS), strict=True))


def endpoints(ball):
    center, radius = map(Fraction, ball)
    return center - radius, center + radius


def outward_column(lower, upper, phase, row_one_target, cuts):
    total = 0
    for selection, real, imaginary, mass in cuts:
        scalar_lo = Fraction(sum(map(lower.__getitem__, selection)), LATTICE)
        scalar_hi = Fraction(sum(map(upper.__getitem__, selection)), LATTICE)
        demodulation = [real * x + imaginary * y for x in phase[0] for y in phase[1]]
        bound = min(value * direction for value in (scalar_lo, scalar_hi)
                    for direction in demodulation)
        if selection and selection[0] == 0:
            bound -= max(real * x + imaginary * y for x in row_one_target[0] for y in row_one_target[1])
        scaled = bound * PAYOFF_SCALE
        total += (scaled.numerator // scaled.denominator) * mass
    return Fraction(total, PAYOFF_SCALE * MIXTURE_SCALE)


def replay_turn(job):
    slot, fixture, work, executable, applicable, row_one_target = job
    with TemporaryDirectory(dir=work) as directory:
        stage = Path(directory)
        generate((0, fixture, stage, (slot, 240)))
        boxes = stage / "boxes.bin"
        subprocess.run([executable, stage / "uniform60", "1", boxes], check=True,
                       env={**os.environ, "OMP_NUM_THREADS": "1"},
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        lower, upper = scalar_intervals(boxes.read_bytes())
    exact_turn = B(slot) / 240
    rotation = C(0, -2 * PI * exact_turn).exp()
    phase = endpoints(pair(rotation.real)), endpoints(pair(rotation.imag))
    return slot, {name: outward_column(lower, upper, phase, row_one_target, cuts)
                  for name, cuts in applicable}


def verify(work, workers):
    assert sum(group[2] for group in HIGH_GROUPS) == 1033682 and GROUP_COUNT == 49375
    assert [sum(group[2] for group in row) for row in ROWS[:2]] == [25698, 25682]
    shell = [(h, RADIUS * RADIUS - h * h) for h in range(1, RADIUS + 1)
             if MULTIPLICITIES[RADIUS * RADIUS - h * h]]
    assert shell == [(64, 0)] and MULTIPLICITIES[0] == 1
    slots = sorted(set().union(*TURNS.values()))
    assert len(slots) == 84
    fixture = HERE.parent / "oblique-sampled-winding-check.py"
    assert sha256(fixture.read_bytes()).hexdigest() == "f7b80370a36a0f70441d3e5e3873a598f9f1ac700f4b949622a8826bc23b2184"
    work.mkdir()
    executable = work / "arb-oscillator"
    subprocess.run(["gcc", "-std=gnu11", "-O3", "-march=native", "-fopenmp", "-ffp-contract=off",
                    "-fno-fast-math", UNIFORM / "arb-oscillator.c", "-lm", "-o", executable], check=True)

    cuts = {name: read_cuts(name) for name in TURNS}
    row_one_target = tuple(endpoints(ball) for ball in target())
    jobs = [
        (slot, fixture, work, executable,
         tuple((name, cuts[name]) for name, turns in TURNS.items() if slot in turns), row_one_target)
        for slot in slots
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = dict(pool.map(replay_turn, jobs))

    uniform = json.loads((UNIFORM / "enclosure.json").read_text())
    denominator = int(uniform["squared_denominator"])
    answer = {}
    for name, turns in TURNS.items():
        lower_bound, minimizing_turn = min((results[slot][name], slot) for slot in turns)
        assert lower_bound > 0
        for cap in ("4095", "4096"):
            upper_squared = Fraction(int(uniform["caps"][cap]["squared_upper_numerator"]), denominator)
            assert lower_bound**2 > upper_squared
        answer[name] = {
            "cut_count": len(cuts[name]),
            "turn_denominator": 240,
            "column_minimizer_numerator": minimizing_turn,
            "lower_bound": str(lower_bound),
            "column_lower_bounds": {str(slot): str(results[slot][name]) for slot in turns},
        }
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="fresh directory for the compiler and temporary node files")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.workers <= 0:
        parser.error("--workers must be positive")
    print(json.dumps(verify(args.work.resolve(), args.workers), indent=2))
