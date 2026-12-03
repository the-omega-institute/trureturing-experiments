"""Replay actual-zero support, rational shell projectors and the exact L=4 free overlap."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpq_mat, fmpz_mat, fmpz_poly

SOURCES = {
    "ch39-grounded-shell-prime-transitions.py": {
        "commit": "0f66ffb57accee8b1a209ce261d3259de86f0de1",
        "sha256": "476ab3157e4ec92ff8b13fa4cfc52536d307cc534cfaf53e61cd289576c28784",
    },
    "ch39-grounded-triplet-cp.py": {
        "commit": "22dfb2e3a1553b338723d3cb5733745eda4dd248",
        "sha256": "c8223f001a2b5e48518e7c30793ad0eff21dae9048d0e0a0571f23f414e34efd",
    },
}


def source(folder, name, pin):
    path = folder / name
    if sha256(path.read_bytes()).hexdigest() != pin["sha256"]:
        raise ValueError(f"Pinned source SHA-256 mismatch for {name}")
    return run_path(str(path))


def identity(size):
    return fmpz_mat([[int(i == j) for j in range(size)] for i in range(size)])


def shell_data(folder):
    windows, cyclic = [source(folder, name, pin) for name, pin in SOURCES.items()]
    data = windows["certificate"]()
    characters = cyclic["certificate"]()
    levels = {level["level"]: level for level in data["levels"]}
    assert len(levels) == 9 and len(data["windows"]) == 36
    assert {tuple(row["levels"]) for row in data["windows"]} == set(combinations(levels, 2))
    assert data["finite_height"] == 2**23 and data["positive_zero_count"] == 17495678

    # Select by the finite intervals alone. Inspect the prime labels only afterwards.
    units = Fraction(data["interval_endpoint_units"])
    threshold = 1 / units
    field = "corrected_P_plus_arch_midpoint_minus_ST"
    hits = {}
    for row in data["windows"]:
        low, high = row[field]
        assert low <= high
        if low > threshold or high < -threshold:
            start, target = [levels[label] for label in row["levels"]]
            assert start["integer"] == start["multiplicity"] == 1
            level = target["integer"]
            assert level == row["prime_power"] and target["multiplicity"] == 3 and level not in hits
            hits[level] = {"level_pair": row["levels"], "corrected_interval": row[field]}
        else:
            assert -threshold <= low <= high <= threshold and row["prime_power"] is None
    assert sorted(hits) == [11, 17, 19]

    graph_name = windows["GRAPH"]
    graph = source(folder, graph_name, data["input_sources"][graph_name])
    sites, edges, _ = graph["build"]()
    pole = data["graph"]["grounded_pole_index_in_graph_source"]
    assert sites == characters["sites"] and pole == characters["pole_index"]
    live = [i for i in range(len(sites)) if i != pole]
    degree = Counter(i for i, _ in edges)
    ground = fmpz_mat([
        [degree[i] if i == j else -int((i, j) in edges) for j in live] for i in live
    ])
    assert ground == ground.transpose()
    polynomial = fmpz_poly(data["graph"]["characteristic_polynomial_ascending"])
    assert ground.charpoly() == polynomial

    image = characters["coordinate_pullbacks_1_based"]["231"]["site_image"]
    assert image == [sites.index((y, z, x)) for x, y, z in sites] and image[pole] == pole
    rotation = fmpz_mat([[int(i == image[j]) for j in live] for i in live])
    unit = identity(len(live))
    assert rotation**3 == unit and rotation.transpose() == rotation**2
    assert rotation * ground == ground * rotation
    fixed = fmpq_mat(unit + rotation + rotation**2) / 3

    distinct = fmpz_poly([1])
    for factor, _ in polynomial.factor()[1]:
        distinct *= factor

    target = fmpq_mat(len(live), len(live))
    projector = fmpq_mat(len(live), len(live))
    for level, hit in sorted(hits.items()):
        quotient, remainder = divmod(distinct, fmpz_poly([-level, 1]))
        assert not remainder and quotient(level) != 0
        numerator = fmpz_mat(len(live), len(live))
        for coefficient in reversed(list(quotient)):
            numerator = numerator * ground + coefficient * unit
        band = fmpq_mat(numerator) / quotient(level)
        assert band == band.transpose() and band**2 == band and band.rank() == 3
        assert ground * band == level * band
        line = fixed * band
        assert line == line.transpose() and line**2 == line and line.rank() == 1
        assert rotation * line == line
        target += band
        projector += line

        # Recover a small rational witness for the line from any nonzero column.
        column = next(j for j in range(len(live)) if line[j, j] != 0)
        entries = [line[i, column] for i in range(len(live))]
        denominator = lcm(*(int(entry.denominator) for entry in entries))
        vector = [int(entry * denominator) for entry in entries]
        norm2 = sum(entry**2 for entry in vector)
        assert fmpq_mat([[x*y for y in vector] for x in vector]) / norm2 == line
        hit["fixed_line_vector"] = vector
        hit["fixed_line_vector_norm_squared"] = norm2

    assert target**2 == target and target.rank() == 9
    assert projector == fixed * target == target * fixed
    assert projector**2 == projector and projector == projector.transpose() and projector.rank() == 3
    wilson_mass = 2 * projector - unit
    assert wilson_mass**2 == unit and wilson_mass == wilson_mass.transpose()

    return {
        "finite_height": data["finite_height"],
        "positive_zero_count": data["positive_zero_count"],
        "windows": len(data["windows"]),
        "correction_interval_endpoint_units": data["interval_endpoint_units"],
        "absolute_threshold": int(threshold * units),
        "retained_ground_to_target_windows": hits,
        "grounded_site_order": [sites[i] for i in live],
        "target_rank": target.rank(),
        "fixed_target_rank": projector.rank(),
        "wilson_mass_plus_rank": projector.rank(),
        "wilson_mass_minus_rank": len(live) - projector.rank(),
    }


def kronecker(left, right):
    return fmpz_mat([
        [left[i, j] * right[k, m] for j in range(left.ncols()) for m in range(right.ncols())]
        for i in range(left.nrows()) for k in range(right.nrows())
    ])


def spin_matrices():
    # Realification in the order (Re z, Im z). Multiplication by i is a real rotation.
    unit2 = identity(2)
    x = fmpz_mat([[0, 1], [1, 0]])
    j = fmpz_mat([[0, -1], [1, 0]])
    z = fmpz_mat([[1, 0], [0, -1]])
    imaginary = kronecker(j, identity(4))
    gamma = [
        kronecker(unit2, kronecker(x, x)),
        kronecker(j, kronecker(x, j)),
        kronecker(unit2, kronecker(x, z)),
        kronecker(j, kronecker(j, unit2)),
    ]
    unit = identity(8)
    gamma5 = gamma[0] * gamma[1] * gamma[2] * gamma[3]
    assert imaginary**2 == -unit and imaginary.transpose() == -imaginary
    for index, g in enumerate(gamma):
        assert g == g.transpose() and g**2 == unit and imaginary * g == g * imaginary
        assert gamma5 * g == -g * gamma5
        assert all(g * h == -h * g for h in gamma[:index])
    assert gamma5**2 == unit and gamma5.transpose() == gamma5 and (unit - gamma5).rank() == 4
    return unit, [imaginary * g for g in gamma], gamma5


def lattice4(ranks):
    unit, i_gamma, gamma5 = spin_matrices()
    cosine = (1, 0, -1, 0)
    sine = (0, 1, 0, -1)
    bins = {mass: Counter() for mass in ranks}
    nullities = {}
    corners = Counter()
    noncorner = {}
    for labels in product(range(4), repeat=4):
        x = [1 - cosine[j] for j in labels]
        s = [sine[j] for j in labels]
        w = sum(x)
        s2 = sum(a*a for a in s)
        pairs = sum(a*b for a, b in combinations(x, 2))
        spin_part = sum((a * matrix for a, matrix in zip(s, i_gamma)), fmpz_mat(8, 8))
        for mass in ranks:
            scalar = w - mass
            q = scalar**2 + s2
            assert q == 1 + 2*pairs + (0 if mass == 1 else 4*w)
            assert 1 <= q <= 81

            a = scalar * unit + spin_part
            assert a.transpose() * a == q * unit
            assert a.transpose() == gamma5 * a * gamma5
            assert a + a.transpose() == 2*scalar * unit
            # For V=A/sqrt(q), these give (gamma5 V)^2=1 and
            # D (1+gamma5 V) = (1+gamma5) D, including the constant term.
            assert a * gamma5 * a == q * gamma5
            gamma5_a = gamma5 * a
            assert gamma5_a == gamma5_a.transpose()
            assert sum(gamma5_a[i, i] for i in range(8)) == 0

            bins[mass][(scalar, q)] += 1
            # D†D=2(1+scalar/sqrt(q)) I. Test its vanishing without rounding.
            if scalar < 0 and scalar**2 == q:
                nullities[labels, mass] = ranks[mass]
            if s2 == 0:
                corners[sum(value == 2 for value in x)] += int(mass == 1)
                assert q == scalar**2 and (scalar < 0) == (mass == 1 and w == 0)
            if labels == (1, 0, 0, 0):
                noncorner[mass] = {"scalar": scalar, "A_dagger_A": q}

    origin = (0, 0, 0, 0)
    assert nullities == {(origin, 1): 3}
    assert dict(corners) == {0: 1, 1: 4, 2: 6, 3: 4, 4: 1}
    assert noncorner == {1: {"scalar": 0, "A_dagger_A": 1}, -1: {"scalar": 2, "A_dagger_A": 5}}
    spectrum = {}
    for mass, counts in bins.items():
        assert counts.total() == 4**4
        minimum = min(q for _, q in counts)
        maximum = max(q for _, q in counts)
        assert (minimum, maximum) == ((1, 49) if mass == 1 else (1, 81))
        spectrum[mass] = {
            "rank_in_shell": ranks[mass],
            "A_dagger_A_range": [minimum, maximum],
            "scalar_and_A_dagger_A": [
                {"scalar": scalar, "A_dagger_A": q, "momentum_count": count}
                for (scalar, q), count in sorted(counts.items())
            ],
        }
    light_copies = nullities[origin, 1]
    return {
        "L": 4,
        "momentum_count": 4**4,
        "corners_by_number_of_pi_components": dict(sorted(corners.items())),
        "noncorner_example_labels": [1, 0, 0, 0],
        "noncorner_example": noncorner,
        "wilson_mass_sectors": spectrum,
        "zero_momentum_dirac_copies": light_copies,
        "other_momentum_dirac_copies": sum(nullities.values()) - light_copies,
        "dirac_nullity_complex": 4 * light_copies,
        "imposed_left_weyl_nullity_complex": 2 * light_copies,
        "free_index": 0,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 ch39-grounded-free-overlap.py [pinned-source-directory]")
    folder = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).parent
    shell = shell_data(folder)
    ranks = {1: shell["wilson_mass_plus_rank"], -1: shell["wilson_mass_minus_rank"]}
    print(json.dumps({"sources": SOURCES, "shell": shell, "lattice": lattice4(ranks)}, indent=2))
