"""Check the exterior-Fock Gauss projectors on the grounded 11/17/19 bands."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path


INPUTS = {
    "ch39-grounded-shell-prime-transitions.json": (
        "0f66ffb57accee8b1a209ce261d3259de86f0de1",
        "0792cff1ab0e43f7cadf20401b8e14059aea1e715f9b72ce667ccb4885c3d126",
    ),
    "ch39-grounded-triplet-cp.json": (
        "22dfb2e3a1553b338723d3cb5733745eda4dd248",
        "37069a835a1a9b6b78504c4edceb52eeb33f51303012b1f89045869e31722fa9",
    ),
    "ch39-grounded-triplet-cp.py": (
        "22dfb2e3a1553b338723d3cb5733745eda4dd248",
        "c8223f001a2b5e48518e7c30793ad0eff21dae9048d0e0a0571f23f414e34efd",
    ),
    "ch39-grounded-free-overlap.json": (
        "c2391d0190a1906d4eb4cbf1a5e62872e6cff580",
        "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024",
    ),
    "ch39-shell-clock-holonomy.py": (
        "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
        "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    ),
}
BANDS = (11, 17, 19)
BAND_SIGNS = (-1, -1, 1)
ENERGIES = tuple(p for p in BANDS for _ in range(3))
MODES = range(len(ENERGIES))
GROUP = tuple(product(range(3), range(2)))
CYCLE = (1, 0)
SWAP = (0, 1)


def verify_shell():
    here = Path(__file__).resolve().parent
    for name, (_, digest) in INPUTS.items():
        actual = sha256((here / name).read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f"Pinned SHA-256 mismatch for {name}: {actual}")

    prime = json.loads((here / "ch39-grounded-shell-prime-transitions.json").read_bytes())
    unit = 10**12
    windows = prime["windows"]
    assert len(windows) == 36 and prime["interval_endpoint_units"] == "1e-12"
    retained = []
    for window in windows:
        low, high = window["corrected_P_plus_A_minus_ST"]
        if low > unit or high < -unit:
            source, target = (prime["levels"][i - 1] for i in window["levels"])
            assert source["integer"] == 1 and source["multiplicity"] == 1
            assert target["integer"] == window["prime_power"]
            assert target["multiplicity"] == window["dimension_per_direction"] == 3
            retained.append(target["integer"])
        else:
            assert -unit <= low <= high <= unit and window["prime_power"] is None
    assert tuple(retained) == BANDS

    cp = run_path(str(here / "ch39-grounded-triplet-cp.py"))["certificate"]()
    assert json.loads(json.dumps(cp)) == json.loads((here / "ch39-grounded-triplet-cp.json").read_bytes())
    overlap = json.loads((here / "ch39-grounded-free-overlap.json").read_bytes())["shell"]
    assert (overlap["target_rank"], overlap["fixed_target_rank"], overlap["wilson_mass_plus_rank"]) == (9, 3, 3)
    sites = [tuple(site) for site in cp["sites"]]
    live = [i for i in range(len(sites)) if i != cp["pole_index"]]
    neighbours = {
        i: {j for j in range(len(sites))
            if j != i and sum((a - b)**2 for a, b in zip(sites[i], sites[j])) <= 804}
        for i in live
    }
    for p, sign in zip(BANDS, BAND_SIGNS):
        chars = cp["triplet_characters"][p]
        assert chars["S3_character_id_swap_cycle"] == [3, sign, 0]
        assert chars["C3_multiplicities_1_omega_omega2"] == [1, 1, 1]
        line = overlap["retained_ground_to_target_windows"][str(p)]
        vector = dict(zip(live, line["fixed_line_vector"], strict=True))
        assert sum(v*v for v in vector.values()) == line["fixed_line_vector_norm_squared"] > 0
        for i in live:
            assert len(neighbours[i])*vector[i] - sum(vector.get(j, 0) for j in neighbours[i]) == p*vector[i]
            for action, expected in (("231", 1), ("213", sign)):
                image = cp["coordinate_pullbacks_1_based"][action]["site_image"]
                assert vector[image[i]] == expected*vector[i]


def wedge_action(element, subset):
    """Apply r^a s^b to an ordered wedge in the signed permutation basis."""
    a, b = element
    image = []
    sign = 1
    for mode in subset:
        band, index = divmod(mode, 3)
        image.append(3*band + (a + (-1)**b * index) % 3)
        sign *= BAND_SIGNS[band]**b
    sign *= (-1)**sum(i > j for i, j in combinations(image, 2))
    return tuple(sorted(image)), sign


def group_product(left, right):
    a, b = left
    c, d = right
    return (a + (-1)**b * c) % 3, (b + d) % 2


def polynomial(factors):
    """Multiply the sparse factors 1 + coefficient*z^degree*q^energy."""
    terms = {(0, 0): 1}
    for degree, energy, coefficient in factors:
        shifted = {(n + degree, e + energy): coefficient * value
                   for (n, e), value in terms.items()}
        result = Counter(terms)
        result.update(shifted)
        terms = {key: value for key, value in result.items() if value}
    return Counter(terms)


def integer_quotient(numerator, denominator):
    value, remainder = divmod(numerator, denominator)
    assert remainder == 0 and value >= 0
    return value


def verify_projectors(states, actions):
    """Check rational projector numerators on the full signed wedge basis."""
    def apply(weights, vector):
        image = Counter()
        for element, weight in weights.items():
            for subset, coefficient in vector.items():
                target, sign = actions[element][subset]
                image[target] += weight * coefficient * sign
        return {target: coefficient for target, coefficient in image.items() if coefficient}

    rotations = {(a, 0): 1 for a in range(3)}
    trivial = dict.fromkeys(GROUP, 1)
    sign = {g: (-1)**g[1] for g in GROUP}
    standard = {(0, 0): 2, (1, 0): -1, (2, 0): -1}
    for subset in states:
        basis = {subset: 1}
        for weights, denominator in ((rotations, 3), (trivial, 6), (sign, 6), (standard, 3)):
            image = apply(weights, basis)
            assert apply(weights, image) == {target: denominator * value for target, value in image.items()}
        for left, right in combinations((trivial, sign, standard), 2):
            assert apply(left, apply(right, basis)) == {}


def partition_by_charge():
    states = tuple(subset for n in range(10) for subset in combinations(MODES, n))
    actions = {g: {subset: wedge_action(g, subset) for subset in states} for g in GROUP}
    for left, right in product(GROUP, repeat=2):
        combined = actions[group_product(left, right)]
        for subset, (intermediate, sign_right) in actions[right].items():
            final, sign_left = actions[left][intermediate]
            assert combined[subset] == (final, sign_left * sign_right)
    verify_projectors(states, actions)

    traces = {g: Counter() for g in GROUP}
    charges = [Counter() for _ in range(3)]
    for subset in states:
        key = len(subset), sum(ENERGIES[i] for i in subset)
        charges[sum(i % 3 for i in subset) % 3][key] += 1
        for g, action in actions.items():
            image, sign = action[subset]
            if image == subset:
                traces[g][key] += sign

    identity = polynomial((1, p, 1) for p in ENERGIES)
    swap = polynomial((1, p, eigenvalue) for p, sign in zip(BANDS, BAND_SIGNS)
                      for eigenvalue in (sign, sign, -sign))
    cycle = polynomial((3, 3*p, 1) for p in BANDS)
    for g in GROUP:
        expected = swap if g[1] else cycle if g[0] else identity
        assert traces[g] == expected

    partitions = {name: Counter() for name in (
        "C3_charge_0", "C3_charge_1", "C3_charge_2", "S3_trivial", "S3_sign",
        "S3_standard_multiplicity", "S3_transposition_centralizer",
    )}
    for key, dimension in identity.items():
        trace_swap, trace_cycle = swap[key], cycle[key]
        counts = (
            integer_quotient(dimension + 2*trace_cycle, 3),
            integer_quotient(dimension - trace_cycle, 3),
            integer_quotient(dimension - trace_cycle, 3),
            integer_quotient(dimension + 3*trace_swap + 2*trace_cycle, 6),
            integer_quotient(dimension - 3*trace_swap + 2*trace_cycle, 6),
            integer_quotient(dimension - trace_cycle, 3),
            integer_quotient(dimension + trace_swap, 2),
        )
        assert counts[:3] == tuple(charge[key] for charge in charges)
        assert sum(counts[:3]) == counts[3] + counts[4] + 2*counts[5] == dimension
        for partition, count in zip(partitions.values(), counts):
            if count:
                partition[key] = count
    partitions["Fock_of_C3_fixed_one_particle"] = polynomial((1, p, 1) for p in BANDS)
    partitions["Fock_of_S3_fixed_one_particle"] = polynomial([(1, 19, 1)])
    return partitions, actions


def verify_pair(actions):
    # Pair in the 11 and 17 standard planes. Its coefficient matrix is 3I-J.
    pair = {(i, j + 3): 3*int(i == j) - 1 for i, j in product(range(3), repeat=2)}
    assert all(sum(pair[i, j + 3] for j in range(3)) == 0 for i in range(3))
    assert all(sum(pair[i, j + 3] for i in range(3)) == 0 for j in range(3))
    assert sum(coefficient**2 for coefficient in pair.values()) == 18
    for action in actions.values():
        image = {}
        for subset, coefficient in pair.items():
            target, sign = action[subset]
            image[target] = sign * coefficient
        assert image == pair
    assert {sum(ENERGIES[i] for i in subset) for subset in pair} == {28}
    # det(Standard) gives a C3-neutral, S3-sign wedge in band 11.
    determinant = {(0, 1): 1, (0, 2): -1, (1, 2): 1}
    for g, action in actions.items():
        image = {}
        for subset, coefficient in determinant.items():
            target, sign = action[subset]
            image[target] = sign * coefficient
        assert image == {subset: (-1)**g[1] * coefficient
                         for subset, coefficient in determinant.items()}


def certificate():
    verify_shell()
    partitions, actions = partition_by_charge()
    verify_pair(actions)
    particle_counts = {
        name: [sum(count for (n, _), count in partition.items() if n == degree)
               for degree in range(10)]
        for name, partition in partitions.items()
    }
    expected = {
        "C3_charge_0": (176, 12), "C3_charge_1": (168, 12), "C3_charge_2": (168, 12),
        "S3_trivial": (88, 4), "S3_sign": (88, 8), "S3_standard_multiplicity": (168, 12),
        "S3_transposition_centralizer": (256, 16),
        "Fock_of_C3_fixed_one_particle": (8, 3), "Fock_of_S3_fixed_one_particle": (2, 0),
    }
    assert {name: (sum(counts), counts[2]) for name, counts in particle_counts.items()} == expected
    examples = {
        f"n{n}_E{energy}": {name: partition[n, energy] for name, partition in partitions.items()}
        for n, energy in ((2, 22), (2, 28))
    }
    assert [examples["n2_E28"][name] for name in (
        "C3_charge_0", "S3_trivial", "Fock_of_C3_fixed_one_particle",
        "Fock_of_S3_fixed_one_particle",
    )] == [3, 2, 1, 0]
    assert [examples["n2_E22"][name] for name in ("C3_charge_0", "S3_trivial", "S3_sign")] == [1, 0, 1]

    # One matter particle at each end of a regular C3 link. Link charge is (k,-k).
    dressed = sum((qa + k) % 3 == (qb - k) % 3 == 0
                  for qa, qb, k in product(range(3), repeat=3))
    dressed *= len(BANDS)**2
    assert dressed == 27
    return {
        "bands": BANDS,
        "inputs": {name: {"commit": pin, "sha256": digest} for name, (pin, digest) in INPUTS.items()},
        "particle_counts_degrees_0_to_9": particle_counts,
        "total_counts": {name: sum(counts) for name, counts in particle_counts.items()},
        "finite_thermal_examples": examples,
        "one_particle_per_endpoint_C3_regular_link": dressed,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(certificate(), indent=2, ensure_ascii=False))
