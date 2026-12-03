"""Exact finite inputs and threshold comparisons for the filtered-action defect bound."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PIN = "48c626c1936aeedaf0fb8e5e67ac56f4d18789ed"
HASHES = {
    "ch39-five-step-orientation-loop.py": "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1",
    "ch39-three-chiral-vectorlike-resonance-extension.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-native-plaquette-finite-wilson-flavor-kinetic.md": "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
    "ch39-filtered-action-chiral-budget.md": "60852c5d89953c798106e9a94b30d6328398d3ae8f2a434a90a071947a6577c7",
    "ch39-source-free-holonomy-indices.md": "71545da7c6582dfab610e1db9157165aa8b934bf84a70233b88d4721a43a18d5",
    "ch39-cyclic-serre-integer-phase-bubbling.md": "b740378480da9a87d731b8f20257524b68c6e1cf99b6c32035fe8bb95b7c418b",
    "ch39-equal-action-opposite-indices.md": "366b1d93dcf1202da5c84efca3f805bb2c395c360115062a7ebff006a7ed0615",
}


def main():
    for name, digest in HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name

    source = run_path(str(HERE / "ch39-five-step-orientation-loop.py"))
    pairs = source["PAIRS"]
    frame = source["split_frame"](source["SHORT"], source["LONG"])
    assert tuple(map(sum, zip(*frame))) == (0,) * 6
    metric = [[5 * int(i == j) - 1 for j in range(4)] for i in range(4)]
    inverse = [[int(i == j) + 1 for j in range(4)] for i in range(4)]
    assert all(sum(metric[i][k] * inverse[k][j] for k in range(4)) == 5 * int(i == j)
               for i in range(4) for j in range(4))
    # G0 has eigenvalues 1,1,1,1/5 in the labelled coordinate basis.
    assert all(sum(row) == 1 for row in metric)
    determinant = Fraction(1, 5)
    gram = [[inverse[i][k] * inverse[j][l] - inverse[i][l] * inverse[j][k]
             for k, l in pairs] for i, j in pairs]
    energies = [sum(f[i] * gram[i][j] * f[j] for i in range(6) for j in range(6))
                for f in frame]
    indices = [source["pfaffian"](f) for f in frame]
    step_pairs = tuple(combinations(source["STEPS"], 2))
    face_powers = [[sum(value * (d[i] * e[j] - d[j] * e[i])
                        for value, (i, j) in zip(f, pairs))
                    for d, e in step_pairs] for f in frame]
    counts = [sum(power % 169 == 0 for power in row) for row in face_powers]
    weights = [17 + count**2 for count in counts]
    assert (energies, indices, counts, weights) == (
        [3, 15, 18, 3, 3], [0, 0, 3, 0, 0], [7, 3, 0, 7, 7], [66, 26, 17, 66, 66])
    plain = sum(energies)
    weighted = sum(w * e for w, e in zip(weights, energies))
    remainder = weighted - 17 * plain
    assert (plain, weighted, remainder) == (42, 1290, 576)

    # The exact bounds follow by squaring positive rational numbers.
    sqrt5_lower = Fraction(2236067, 1000000)
    sqrt5_upper = Fraction(2236068, 1000000)
    assert sqrt5_lower**2 < 5 < sqrt5_upper**2
    budget = 17 * 82
    intervals = {}
    for charge in (1, 2, 3):
        coefficient = 34 * charge
        intervals[str(charge)] = [weighted + coefficient * sqrt5_lower,
                                  weighted + coefficient * sqrt5_upper]
    assert intervals["1"][1] < budget < intervals["2"][0] < intervals["3"][0]
    assert 42 + 6 * sqrt5_upper < 82
    # A stronger action cost than the plain 17E bound requires the limit remainder.
    assert 17 * (42 + 6 * sqrt5_upper) < budget
    assert intervals["3"][0] - budget > 124
    assert sum(indices) == 3 and [sum(indices) + q for q in (-3, 3)] == [0, 6]

    return {
        "source_commit": PIN,
        "checked_source_sha256": HASHES,
        "metric_determinant": str(determinant),
        "face_powers": face_powers,
        "zero_faces": counts,
        "line_energies": energies,
        "line_indices": indices,
        "line_weights": weights,
        "reference_plain_energy": plain,
        "reference_filtered_energy": weighted,
        "reference_remainder": remainder,
        "bubbling_alias_indices": [0, 6],
        "bubbling_alias_plain_energy": "42+6*sqrt(5)",
        "weighted_budget": budget,
        "lower_bound_by_absolute_charge": {
            charge: {"exact": f"1290+{34*int(charge)}*sqrt(5)",
                     "strict_rational_enclosure": list(map(str, interval))}
            for charge, interval in intervals.items()
        },
        "maximum_absolute_charge_sum_under_1394_with_reference_limit": 1,
        "finite_arithmetic_only": True,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
