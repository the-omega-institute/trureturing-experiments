"""Audit the lattice search output in marked four-coordinate conventions."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import isqrt
from pathlib import Path
import sys

EDGES = tuple(combinations(range(4), 2))
UPPER = tuple(combinations_with_replacement(range(4), 2))
COORDINATE_PERMUTATIONS = tuple(permutations(range(4)))
MARK_PERMUTATIONS = tuple(permutations(range(5)))
ZERO = (0,) * 6
G_INVERSE = tuple(tuple(1 + (i == j) for j in range(4)) for i in range(4))
ROOT = Path(__file__).resolve().parent
PINS = {
    "ch39-released-filtered-split-minima.json": (
        "a952a1952d3f984b9db1a193e9c7fc142d2f2c3a",
        "7ea499a8ef5f0b9083b31e4228cd7167cc92bd1e950fdc2ed5320f6fc8321729",
    ),
    "ch39-equal-action-opposite-indices.json": (
        "72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4",
        "dfc438e38c3aaa6c96674d7a063b6c5a2fb50b13c0ab8e311ef744084a82227f",
    ),
    "ch39-filtered-action-chiral-budget.md": (
        "c4dab193e17c1f805f6bed0ed119bd16a869eab7",
        "60852c5d89953c798106e9a94b30d6328398d3ae8f2a434a90a071947a6577c7",
    ),
}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def pinned(name):
    content = (ROOT / name).read_bytes()
    require(sha256(content).hexdigest() == PINS[name][1], name)
    return json.loads(content) if name.endswith(".json") else content


def sign(order):
    return (-1) ** sum(order[i] > order[j] for i, j in combinations(range(len(order)), 2))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def matrix(f):
    result = [[0]*4 for _ in range(4)]
    for (i, j), value in zip(EDGES, f):
        result[i][j], result[j][i] = value, -value
    return result


def line(f):
    form = matrix(f)
    raised = [[dot(row, direction) for direction in G_INVERSE] for row in form]
    square = [[dot(row, column) for column in form] for row in raised]
    twice_norm = sum(dot(row, column) for row, column in zip(square, G_INVERSE))
    require(twice_norm % 2 == 0, "integral norm")
    norm = twice_norm // 2
    faces = list(f) + [-sum(row) for row in form]
    require(sum(x*x for x in faces) == norm, "metric and face norm")
    zeros = sum(x % 169 == 0 for x in faces)
    weight = 17 + zeros**2

    wedge = sum(sign((a, b, c, d))*form[a][b]*form[c][d]
                for a, b, c, d in COORDINATE_PERMUTATIONS)
    require(wedge % 8 == 0, "integral wedge index")
    return weight * norm, wedge // 8, norm, zeros, tuple(
        weight * (10*square[i][j] - norm*(5*(i == j)-1)) for i, j in UPPER
    )


def record(frame):
    rows = [line(f) for f in frame]
    return {
        "fluxes": [list(f) for f in frame],
        "line_filtered_energies": [row[0] for row in rows],
        "line_indices": [row[1] for row in rows],
        "line_plain_energies": [row[2] for row in rows],
        "line_zero_faces_mod_169": [row[3] for row in rows],
        "weighted_stress_times_ten": [sum(values) for values in zip(*(row[4] for row in rows))],
    }


def transform(frame, mark):
    steps = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,)*4,)
    images = tuple(steps[i] for i in mark)
    transformed = []
    for f in frame:
        form = matrix(f)
        transformed.append(tuple(dot(images[i], [dot(row, images[j]) for row in form])
                                 for i, j in EDGES))
    return tuple(sorted(transformed))


def rank(frame):
    basis = {}
    for f in frame:
        row = list(map(Fraction, f))
        for i in range(len(row)):
            value = row[i]
            if value == 0:
                continue
            if i in basis:
                row = [x - value*y for x, y in zip(row, basis[i])]
            else:
                basis[i] = [x / value for x in row]
                break
    return len(basis)


def independent_catalogue_counts():
    histogram = Counter()
    budget = 950 // 17

    def visit(prefix, left):
        if len(prefix) < 6:
            width = isqrt(left)
            for x in range(-width, width+1):
                visit(prefix + (x,), left - x*x)
            return
        a, b, c, d, e, h = prefix
        faces = (*prefix, -a-b-c, a-d-e, b+d-h, c+e+h)
        norm = sum(x*x for x in faces)
        if 0 < norm <= budget:
            energy = (17 + faces.count(0)**2) * norm
            if energy <= 950:
                histogram[energy] += 1

    visit((), budget)
    catalogue = {bound: sum(n for c, n in histogram.items() if c <= bound)
                 for bound in (950, 780, 610)}
    unordered_pairs = 0
    for a, b in combinations_with_replacement(sorted(histogram), 2):
        if a+b <= 645:
            unordered_pairs += histogram[a]*histogram[b] if a != b else histogram[a]*(histogram[a]+1)//2
    return catalogue, unordered_pairs


def audit(lines):
    old = pinned("ch39-released-filtered-split-minima.json")
    opposite = pinned("ch39-equal-action-opposite-indices.json")
    pinned("ch39-filtered-action-chiral-budget.md")
    source_ref = old["reference"]
    reference = tuple(map(tuple, source_ref["fluxes"]))
    require(record(reference) == source_ref, "source reference metrics")
    require(opposite["fluxes"] == source_ref["fluxes"], "same reference in both sources")
    require(opposite["path_resolution"] == 13, "original path resolution")
    readouts = opposite["orientations"]["1"]
    require(readouts["energy_coefficients_a2_ab_b2"][0] == 1290, "source weighted energy")
    require(readouts["index_coefficients_a2_ab_b2"][0] == 3, "source index and orientation")
    baseline = old["global_split_minima_by_signed_index"]["3"]["witness"]
    require(record(tuple(map(tuple, baseline["fluxes"]))) == baseline, "source 594 witness")
    require(sum(baseline["line_filtered_energies"]) == 594, "released minimum")
    require(any(baseline["weighted_stress_times_ten"]), "released winner has nonzero stress")

    counts = {}
    census = Counter()
    frames = {}
    pair_count = None
    for row in lines:
        kind, *tokens = row.split()
        values = tuple(map(int, tokens))
        if kind == "catalogue":
            bound, count = values
            require(bound not in counts, "duplicate catalogue count")
            counts[bound] = count
        elif kind == "pairs":
            require(pair_count is None and len(values) == 1, "pair count")
            pair_count = values[0]
        elif kind == "frame":
            require(len(values) == 31, "five fluxes and index")
            claimed_index = values[0]
            frame = tuple(values[i:i+6] for i in range(1, 31, 6))
            require(tuple(sorted(frame)) == frame and frame not in frames, "unique sorted frame")
            require(all(sum(column) == 0 for column in zip(*frame)), "determinant flux")
            data = record(frame)
            energy = sum(data["line_filtered_energies"])
            index = sum(data["line_indices"])
            require(index == claimed_index and abs(index) == 3, "Dirac index")
            require(energy <= 1290 and not any(data["weighted_stress_times_ten"]), "stationarity cutoff")
            census[index, energy, sum(f != ZERO for f in frame), rank(frame), len(set(frame))] += 1
            frames[frame] = index
        else:
            raise ValueError(f"Unknown search record {kind!r}")

    require((counts, pair_count) == independent_catalogue_counts(), "independent catalogue and pair counts")
    require(census == Counter({(-3, 1290, 5, 2, 4): 20, (3, 1290, 5, 2, 4): 20}),
            "complete low-energy census")
    orbit = {}
    stabilizer = []
    sorted_ref = tuple(sorted(reference))
    for p in MARK_PERMUTATIONS:
        image = transform(reference, p)
        index = 3*sign(p)
        require(orbit.get(image, index) == index, "orientation of the orbit")
        orbit[image] = index
        if image == sorted_ref:
            stabilizer.append(tuple(i+1 for i in p))
    require(orbit == frames, "both signs exhaust the reference orbit")
    reflected = {transform(f, (1, 0, 2, 3, 4)) for f, index in frames.items() if index == 3}
    require(reflected == {f for f, index in frames.items() if index == -3}, "odd mark reflection")

    return {
        "source_pins": {name: {"commit": pin, "sha256": digest}
                        for name, (pin, digest) in PINS.items()},
        "cutoff_inclusive": 1290,
        "original_action_normalization": "S_F = (2*pi)^2 E_B / sqrt(5)",
        "stationary_energy_divisor": 10,
        "catalogue_counts_by_line_cutoff": counts,
        "unordered_pairs_through_645": pair_count,
        "reference": source_ref,
        "released_minimum_witness": baseline,
        "curvature_multisets_through_cutoff": [
            {"index": index, "energy": energy, "nonzero_lines": active, "flux_span_rank": r,
             "distinct_fluxes": distinct, "count_with_fixed_marks": count}
            for (index, energy, active, r, distinct), count in sorted(census.items())
        ],
        "minimum_by_index": {"-3": 1290, "+3": 1290},
        "nonzero_line_counts_3_and_4": "No qualifying frame through 1290",
        "reference_mark_stabilizer": stabilizer,
        "mark_orbits_per_sign_under_even_permutations": 1,
        "ordered_curvature_frames_per_sign_with_fixed_marks": 1200,
        "frames_by_signed_index": {
            str(index): [frame for frame in sorted(frames) if frames[frame] == index]
            for index in (-3, 3)
        },
    }


if __name__ == "__main__":
    print(json.dumps(audit(sys.stdin), sort_keys=True, indent=2))
