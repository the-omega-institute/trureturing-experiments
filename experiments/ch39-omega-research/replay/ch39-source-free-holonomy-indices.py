"""Exact finite inputs for the source-free chiral-index counterexample."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = "d94ab855c99fab8971faa754b5e2d63636e21bea"
HASHES = {
    "ch39-gauge-invariant-chiral-index.md":
        "a0d0e846e2f3087671541821532df2321a6467fe1349792b57ac372ac5c503a0",
    "ch39-gauge-invariant-chiral-index.py":
        "52fc1f0dbfc9634480d6acf3ab01affaeb9564496130123391dc50330839fb3b",
    "ch39-five-step-orientation-loop.py":
        "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-yang-mills-flux-lift-gap.md":
        "ae02f5b4e259fa8d555d29b49ee37fd6a6bcfcc0b254e298f10aaa733b13e605",
    "ch39-cyclic-serre-integer-phase-bubbling.md":
        "b740378480da9a87d731b8f20257524b68c6e1cf99b6c32035fe8bb95b7c418b",
    "ch39-cyclic-serre-integer-phase-bubbling.py":
        "8a9e6487c57381a70ee6347367d1a036a3562f4c2f0c0ec9b75510edc7232ef9",
}
EXPECTED_POWERS = (0, 1, 2, 3, 4, -3, -2, -1)
REPLACED_LINES = (0, 3)
KEPT_LINES = (1, 2, 4)
REFLECTION = (1, 0, 2, 3)
TRANSLATED_BUBBLE = tuple(Fraction(i, 11) for i in range(1, 5))


def cyclotomic8(exponents):
    """Coefficients in (1, z, z^2, z^3), with z = exp(2 pi i / 8)."""
    coefficients = [0] * 4
    for exponent in exponents:
        residue = exponent % 8
        coefficients[residue % 4] += 1 if residue < 4 else -1
    return tuple(coefficients)


def word_certificate(word, steps, pairs, frame, dot, trace_vector):
    position = (0,) * 4
    twice_area = [0] * 6
    for letter in word:
        direction = 1 if letter > 0 else -1
        step = tuple(direction * value for value in steps[abs(letter) - 1])
        for k, (i, j) in enumerate(pairs):
            twice_area[k] += position[i] * step[j] - position[j] * step[i]
        position = tuple(x + y for x, y in zip(position, step))
    assert position == (0, 0, 0, 0)
    exponents = tuple(dot(form, twice_area) % 8 for form in frame)
    assert sum(exponents) % 8 == 0
    shared = exponents[REPLACED_LINES[0]]
    assert shared == exponents[REPLACED_LINES[1]]
    three_lines = tuple(exponents[i] for i in KEPT_LINES)
    assert (2 * shared + sum(three_lines)) % 8 == 0
    trace = cyclotomic8(exponents)
    assert trace == trace_vector(exponents[0], exponents[1])
    assert trace == cyclotomic8((shared, shared, *three_lines))
    return {
        "letters": word,
        "cover_displacement_in_half_steps": position,
        "twice_area_before_rescaling": twice_area,
        "reference_exponents_mod_8": exponents,
        "five_times_reference_trace": trace,
    }


def graph_certificate(steps, pairs):
    """Separate each edge with a circle-valued character constant on it."""
    vertices = tuple(product((0, Fraction(1, 2)), repeat=4))
    edge_bounds = []
    for vertex, step in product(vertices, steps):
        covectors = [
            tuple(int(k == i) for k in range(4))
            for i in range(4) if step[i] == 0
        ] + [
            tuple(int(k == i) - int(k == j) for k in range(4))
            for i, j in pairs if step[i] == step[j]
        ]
        dual_norm_squared = {sum(x * x for x in c) + sum(c) ** 2 for c in covectors}
        assert dual_norm_squared == {2}
        gaps = []
        for c in covectors:
            assert sum(x * v for x, v in zip(c, step)) == 0
            gap = sum(x * (p - v) for x, p, v in zip(c, TRANSLATED_BUBBLE, vertex)) % 1
            gaps.append(min(gap, 1 - gap))
        edge_bounds.append(max(gaps))
    assert len(edge_bounds) == 80 and min(edge_bounds) >= Fraction(1, 11)
    return {
        "vertex_count": len(vertices),
        "positive_marked_edge_count": len(edge_bounds),
        "bubble_coordinates": tuple(map(str, TRANSLATED_BUBBLE)),
        "physical_distance_to_graph_lower_bound": "1/(11*sqrt(2))",
    }


def main():
    for name, digest in HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / "ch39-five-step-orientation-loop.py"))
    steps, pairs = source["STEPS"], source["PAIRS"]
    frame = source["split_frame"](source["SHORT"], source["LONG"])
    assert tuple(map(sum, zip(*frame))) == (0,) * 6

    metric = source["metric_times_five"]
    assert all(metric(steps[i], steps[j]) == 5 * int(i == j) - 1
               for i, j in product(range(4), repeat=2))
    images = tuple(steps[i] for i in REFLECTION)
    assert all(metric(images[i], images[j]) == metric(steps[i], steps[j])
               for i, j in product(range(4), repeat=2))
    orientation = source["permutation_sign"](REFLECTION)
    assert orientation == -1
    # The flat-character pair from the polarizing form and the fixed point T.
    f = (0, 1, -1, 0, 1, 0)
    t_times_five = (4, 3, 2, 1)
    char = tuple(
        sum(c * (t_times_five[i] * step[j] - t_times_five[j] * step[i])
            for c, (i, j) in zip(f, pairs))
        for step in steps[:4]
    )
    assert char == (-1, -1, 4, -1)
    residues = tuple(x % 5 for x in char)
    reflected = tuple(residues[i] for i in REFLECTION)
    assert reflected == residues == (4, 4, 4, 4)
    twist = (Fraction(0), Fraction(0), Fraction(1, 6), Fraction(1, 3))
    midpoint = tuple(x / 2 for x in twist)
    assert tuple(2 * x for x in midpoint) == twist and midpoint[0] == 0

    pentagon = (1, 2, 3, 4, 5)
    squares = {(i, j): (i + 1, j + 1, -i - 1, -j - 1) for i, j in pairs}
    words = {}
    for k in EXPECTED_POWERS:
        anchor = (pentagon if k >= 0 else tuple(-i for i in reversed(pentagon))) * abs(k)
        if k:
            words[f"P^{k}"] = anchor
        for (i, j), square in squares.items():
            words[f"P^{k}Q{i + 1}{j + 1}"] = anchor + square
    assert len(set(words.values())) == len(words) == 55
    records = {
        name: word_certificate(word, steps, pairs, frame, source["dot"], source["trace_vector"])
        for name, word in words.items()
    }
    assert records["P^1"]["reference_exponents_mod_8"] == (1, 3, 4, 1, 7)
    assert max(map(len, words.values())) == 24
    for k in EXPECTED_POWERS:
        for n, (i, j) in enumerate(pairs):
            record = records[f"P^{k}Q{i + 1}{j + 1}"]
            assert record["twice_area_before_rescaling"] == [k + 2 * int(m == n) for m in range(6)]

    pfaffians = tuple(map(source["pfaffian"], frame))
    assert pfaffians == (0, 0, 3, 0, 0)
    line_energies = []
    for form in frame:
        row_sums = [
            sum(c * (int(i == k) - int(j == k)) for c, (i, j) in zip(form, pairs))
            for k in range(4)
        ]
        line_energies.append(sum(x * x for x in (*form, *row_sums)))
    assert line_energies == [3, 15, 18, 3, 3]
    baseline_energy = sum(line_energies)
    positive_charge = 3  # Analytic input from the pinned Serre proof.
    charges = (orientation * positive_charge, positive_charge)
    added_sqrt5_coefficient = 2 * positive_charge
    assert 5 * added_sqrt5_coefficient ** 2 < (82 - baseline_energy) ** 2
    result = {
        "base_commit": BASE,
        "input_sha256": HASHES,
        "reference_flux_frame": frame,
        "reference_pfaffians": pfaffians,
        "reference_line_energies": line_energies,
        "reflection_orientation": orientation,
        "flat_pair_character_exponents_mod_5": [residues, tuple(-a % 5 for a in residues)],
        "reflected_first_character_mod_5": reflected,
        "midpoint_flat_twist_turns": tuple(map(str, midpoint)),
        "noncontractible_e1_trace_gap": "(5 - sqrt(5))/10",
        "physical_rank_two_charges": charges,
        "physical_net_indices": tuple(sum(pfaffians) + q for q in charges),
        "exact_energy_coefficients_in_1_sqrt5": [baseline_energy, added_sqrt5_coefficient],
        "energy_strict_upper_bound": 82,
        "graph": graph_certificate(steps, pairs),
        "word_count": len(records),
        "word_records": records,
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
