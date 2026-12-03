"""Exact finite certificate for the original 13-cell filtered Wilson lift gap."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PIN = "c4dab193e17c1f805f6bed0ed119bd16a869eab7"
HASHES = {
    "ch39-five-step-orientation-loop.py": "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1",
    "ch39-yang-mills-flux-lift-gap.py": "193fbda34016d8414843da69637e81a3735657cd08249dffb41aacf60e93796f",
    "ch39-filtered-action-chiral-budget.py": "ab94a29fe28416fab8d84def9a8e7c67daba7dc142261ca7bd9f1c70df8bb403",
    "ch39-smooth-holonomy-small-energy.py": "d8773c15cadbca96328dadbdd148a9b3ea3c1cae12ccfb0d5241496e5a0576db",
}
PAIRS = tuple(combinations(range(4), 2))
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,) * 4,)
FACE_FORMS = tuple(
    tuple(left[i] * right[j] - left[j] * right[i] for i, j in PAIRS)
    for left, right in combinations(STEPS, 2)
)


def faces(v):
    a, b, c, d, e, f = v
    return (a, b, c, d, e, f, -a-b-c, a-d-e, b+d-f, c+e+f)


def energy(v):
    values = faces(v)
    return sum(x*x for x in values)


def weight(v):
    z = sum(x % 169 == 0 for x in faces(v))
    return 17 + z*z


def cost(v):
    return weight(v) * energy(v)


def pf(v):
    a, b, c, d, e, f = v
    return a*f - b*e + c*d


def label(v, m):
    # Twice the oriented area of the ordered 1,2,3,4,5 pentagon is (1,...,1).
    return tuple(x % m for x in v), sum(v) % (2*m)


def add(v, w, factor=1):
    return tuple(x + factor*y for x, y in zip(v, w))


def negative_sum(vectors):
    return tuple(-sum(xs) for xs in zip(*vectors))


def line_rows(reference, m, budget):
    radius = isqrt(budget // 17)
    # For each coordinate the smallest allowed integer >= -radius has this residue.
    domains = [range(-radius + (x + radius) % m, radius + 1, m) for x in reference]
    rows = {}
    for v in product(*domains):
        if sum(v) % (2*m) != sum(reference) % (2*m):
            continue
        e = energy(v)
        if 17*e > budget:
            continue
        c = cost(v)
        if c <= budget:
            rows[v] = c
    return rows


def independent_rows(reference, m, budget, quadratic, source):
    # Enumerate increments in a separately bounded cube; use the published
    # quadratic and literal evaluations on the ten ordered coordinate planes.
    radius = isqrt(budget // 17)
    lift_radius = (radius + max(map(abs, reference))) // m
    rows = {}
    for g in product(range(-lift_radius, lift_radius + 1), repeat=6):
        if sum(g) % 2:
            continue
        v = add(reference, g, m)
        e = quadratic(v)
        if 17*e > budget:
            continue
        powers = [sum(x*y for x, y in zip(v, face)) for face in FACE_FORMS]
        assert sum(x*x for x in powers) == e == energy(v)
        assert pf(v) == source["pfaffian"](v)
        w = 17 + sum(x % 169 == 0 for x in powers)**2
        assert w == weight(v)
        if w*e <= budget:
            assert label(v, m) == label(reference, m)
            rows[v] = w*e
    return rows


def describe(frame):
    energies = list(map(energy, frame))
    weights = list(map(weight, frame))
    indices = list(map(pf, frame))
    return {
        "fluxes": frame,
        "line_energies": energies,
        "line_zero_faces_mod_169": [isqrt(w-17) for w in weights],
        "line_weights": weights,
        "line_indices": indices,
        "plain_energy": sum(energies),
        "filtered_energy": sum(e*w for e, w in zip(energies, weights)),
        "signed_index": sum(indices),
    }


def census(reference, m, transfer, quadratic, source):
    witness = list(reference)
    witness[1] = add(reference[1], transfer, m)
    witness[2] = add(reference[2], transfer, -m)
    witness_record = describe(witness)
    assert negative_sum(witness) == (0,)*6
    assert [label(v, m) for v in witness] == [label(v, m) for v in reference]
    assert witness_record["signed_index"] == 3-3*m
    budget = witness_record["filtered_energy"]
    rows = [line_rows(v, m, budget) for v in reference]
    for v, row in zip(reference, rows):
        assert row == independent_rows(v, m, budget, quadratic, source)
    minima = [min(row.values()) for row in rows]
    trimmed = [
        {v: c for v, c in row.items() if c + sum(minima) - minimum <= budget}
        for row, minimum in zip(rows, minima)
    ]
    # Sum of the five fluxes must vanish as an integer vector. The last line
    # is determined by the first four. A lookup enforces all its constraints.
    frames = []
    for prefix in product(*trimmed[:4]):
        last = negative_sum(prefix)
        if last not in trimmed[4]:
            continue
        frame = (*prefix, last)
        if sum(row[v] for row, v in zip(trimmed, frame)) <= budget:
            frames.append(frame)

    # Independent join using the three singleton lines (established by all
    # line minima), deriving the third line directly from the second.
    assert [list(trimmed[j]) for j in (0, 3, 4)] == [[reference[j]] for j in (0, 3, 4)]
    independent_frames = []
    for v in rows[1]:
        w = negative_sum((reference[0], v, reference[3], reference[4]))
        candidate = (reference[0], v, w, reference[3], reference[4])
        if w in rows[2] and sum(map(cost, candidate)) <= budget:
            independent_frames.append(candidate)
    assert sorted(frames) == sorted(independent_frames)

    counts = Counter((sum(map(cost, frame)), sum(map(pf, frame))) for frame in frames)
    assert counts == {(1290, 3): 1, (budget, 3-3*m): 3}
    assert len({tuple(sorted(frame)) for frame in frames}) == len(frames)
    assert all(negative_sum(frame) == (0,)*6 for frame in frames)
    assert all([label(v, m) for v in frame] == [label(v, m) for v in reference] for frame in frames)
    assert tuple(witness) in frames
    return {
        "mesh_N": isqrt(m),
        "wilson_root_order": m,
        "filter_root_order": 169,
        "witness": witness_record,
        "finite_cut": {
            "upper_filtered_energy": budget,
            "plain_energy_upper_floor": budget//17,
            "coordinate_radius": isqrt(budget//17),
            "line_counts": list(map(len, rows)),
            "line_minima": minima,
            "trimmed_counts": list(map(len, trimmed)),
        },
        "first_changed_index_energy": budget,
        "first_changed_index_increment": budget-1290,
        "attainable_energy_index_pairs": [
            {"filtered_energy": e, "index": i, "curvature_multisets": n}
            for (e, i), n in sorted(counts.items())
        ],
        "all_frames_within_cut": [describe(frame) for frame in sorted(frames, key=lambda f: (sum(map(cost, f)), f))],
    }


def replay():
    for name, digest in HASHES.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE/"ch39-five-step-orientation-loop.py"))
    gap = run_path(str(HERE/"ch39-yang-mills-flux-lift-gap.py"))
    filtered = run_path(str(HERE/"ch39-filtered-action-chiral-budget.py"))["replay"]()
    ordinary = gap["certificate"]()
    assert ordinary["examples"][2] == {"minimum_competing_energy": 82, "competing_index": -9}
    assert filtered["reference_weighted_action"] == 1290
    assert filtered["strict_weighted_budget"] == 1394
    reference = source["split_frame"](source["SHORT"], source["LONG"])
    # Verify label generator independently from the literal ordered path.
    position = (0,)*4
    twice_area = [0]*6
    for step in STEPS:
        for k, (i, j) in enumerate(PAIRS):
            twice_area[k] += position[i]*step[j] - position[j]*step[i]
        position = add(position, step)
    assert position == (0,)*4 and twice_area == [1]*6
    transfer = ordinary["witness_transfer"]
    half = census(reference, 4, transfer, gap["quadratic"], source)
    native = census(reference, 169, transfer, gap["quadratic"], source)
    assert half["first_changed_index_energy"] == 1991
    assert native["first_changed_index_energy"] == 4835366
    assert all(row["plain_energy"] == 82 for row in half["all_frames_within_cut"][1:])
    assert all(row["line_weights"] == filtered["line_weights"] for row in native["all_frames_within_cut"])
    return {
        "source_commit": PIN,
        "source_sha256": HASHES,
        "coordinate_order": ["12", "13", "14", "23", "24", "34"],
        "reference": describe(reference),
        "ordinary_half_grid_threshold": 82,
        "previous_uniform_filtered_bound": 1394,
        "sharp_half_grid_gain_over_uniform_bound": 1991-1394,
        "sharp_half_grid_relative_excess": str(Fraction(1991-1290, 1290)),
        "half_grid": half,
        "native_grid": native,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
