#!/usr/bin/env python3
"""Exact C5 flavor counts and Grassmann checks for dimension-six BNV."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path
from runpy import run_path


MODULUS = 5
RESIDUES = range(MODULUS)
TRIPLES = tuple(combinations(RESIDUES, 3))
ORDERED_TRIPLES = tuple(permutations(RESIDUES, 3))
PAIRINGS = ((0, 1), (2, 3))
WEAK_PAIRS = {
    "DUQL": ((2, 3),),
    "QQUE": ((0, 1),),
    "QQQL": ((0, 3), (1, 2)),
    "DUUE": (),
}
RANK_BY_DISTINCT_Q = {1: 1, 2: 2, 3: 4}


def check_field_contents():
    # 6Y, number of weak doublet indices, number of dotted indices.
    fields = {
        "Q": (1, 1, 0), "U": (4, 0, 1), "D": (-2, 0, 1),
        "L": (-3, 1, 0), "E": (-6, 0, 1), "N": (0, 0, 1),
        "Lbar": (3, 1, 1), "e^c": (6, 0, 0), "N^c": (0, 0, 0),
    }
    contents = []
    for quarks, lepton in product(combinations_with_replacement("QUD", 3),
                                  ("L", "E", "N", "Lbar", "e^c", "N^c")):
        hypercharge, weak, dotted = map(sum, zip(*(fields[k] for k in (*quarks, lepton))))
        if hypercharge == 0 and weak % 2 == 0 and dotted % 2 == 0:
            contents.append("".join(quarks) + lepton)
    assert contents == ["QQQL", "QQUE", "QQDN", "QUDL", "UUDE", "UDDN"]
    return contents


def sum_counts(sets):
    counts = Counter(sum(chars) % MODULUS for chars in product(*sets))
    return tuple(counts[r] for r in RESIDUES)


def check_duql():
    for left, right in product(TRIPLES, repeat=2):
        counts = sum_counts((left, right))
        assert min(counts) >= 1
        assert counts == tuple(
            len(set(left) & {(r - y) % MODULUS for y in right}) for r in RESIDUES
        )

    complement_profiles = [
        sum_counts(((0, 1),) * k + ((0, 2),) * (4 - k)) for k in (2, 3, 4)
    ]
    assert complement_profiles == [(3, 3, 3, 4, 3), (2, 3, 4, 4, 3), (1, 4, 6, 4, 1)]
    histogram = Counter()
    for sets in product(TRIPLES, repeat=4):
        counts = sum_counts(sets)
        complements = tuple(tuple(sorted(set(RESIDUES) - set(chars))) for chars in sets)
        assert counts == tuple(13 + n for n in sum_counts(complements))
        histogram.update(counts)
    assert histogram == {14: 2500, 15: 5000, 16: 25000, 17: 16250, 19: 1250}
    example = sum_counts(((0, 1, 2),) * 4)
    assert (example[1], example[4]) == (14, 19)
    return {
        "pair_configurations": len(TRIPLES) ** 2,
        "ordered_set_and_target_configurations": sum(histogram.values()),
        "tuple_histogram_all_targets": dict(sorted(histogram.items())),
        "same_012_sets_counts_by_target": example,
        "complement_profiles_k_2_3_4": complement_profiles,
    }


def qque_count(quarks, up, charged):
    return sum(sum((*pair, u, e)) % MODULUS == 0
               for pair, u, e in product(combinations_with_replacement(quarks, 2),
                                         up, charged))


def qqql_count(quarks, leptons):
    return sum(RANK_BY_DISTINCT_Q[len(set(triple))]
               for triple, lepton in product(combinations_with_replacement(quarks, 3),
                                             leptons)
               if (sum(triple) + lepton) % MODULUS == 0)


def check_basis_counts():
    unrestricted = {
        "duql": Counter(sum_counts(sets)[0] for sets in product(TRIPLES, repeat=4)),
        "qque": Counter(qque_count(q, u, e) for q, u, e in product(TRIPLES, repeat=3)),
        "qqql": Counter(qqql_count(q, l) for q, l in product(TRIPLES, repeat=2)),
        "duue": Counter(sum_counts((d, u, u, e))[0] for d, u, e in product(TRIPLES, repeat=3)),
    }
    yukawa = {name: Counter() for name in unrestricted}
    for q, l in product(TRIPLES, repeat=2):
        for higgs in RESIDUES:
            u = tuple((a + higgs) % MODULUS for a in q)
            d = tuple((a - higgs) % MODULUS for a in q)
            e = tuple((a - higgs) % MODULUS for a in l)
            counts = {
                "duql": sum_counts((d, u, q, l))[0],
                "qque": qque_count(q, u, e),
                "qqql": qqql_count(q, l),
                "duue": sum_counts((d, u, u, e))[0],
            }
            assert counts["duql"] == counts["duue"] == sum_counts((q, q, q, l))[0]
            assert counts["qque"] == qque_count(q, q, l)
            if higgs == 0:
                for name, count in counts.items():
                    yukawa[name][count] += 1
    bounds = {"duql": (14, 19), "qque": (10, 12), "qqql": (10, 13), "duue": (14, 19)}
    for collection in (unrestricted, yukawa):
        assert {name: (min(hist), max(hist)) for name, hist in collection.items()} == bounds
    return {"bounds": bounds, "arbitrary_sets": unrestricted, "yukawa_sets": yukawa,
            "yukawa_higgs_characters_checked": len(RESIDUES)}


def exterior_components(fields, flavors, epsilon, spin_pairs=PAIRINGS, fixed_weak=None):
    # Each atom is (species, flavor, color, weak index, spin index).
    weak_slots = {slot for pair in WEAK_PAIRS[fields] for slot in pair}
    weak_options = ([0, 1] if slot in weak_slots else [-1] for slot in range(4))
    weak_assignments = product(*weak_options) if fixed_weak is None else (fixed_weak,)
    components = Counter()
    for weak in weak_assignments:
        weak_sign = prod(epsilon(tuple(weak[i] for i in pair)) for pair in WEAK_PAIRS[fields])
        for spins in product(range(2), repeat=4):
            spin_sign = prod(epsilon(tuple(spins[i] for i in pair)) for pair in spin_pairs)
            if spin_sign * weak_sign == 0:
                continue
            for colors in permutations(range(3)):
                atoms = tuple(zip(fields, flavors, (*colors, -1), weak, spins))
                order = tuple(sorted(range(4), key=atoms.__getitem__))
                components[tuple(atoms[i] for i in order)] += (
                    epsilon(order) * epsilon(colors) * weak_sign * spin_sign
                )
    return {key: value for key, value in components.items() if value}


def integer_rank(columns):
    pivots = []
    for column in columns:
        vector = column.copy()
        for pivot, row in pivots:
            if pivot in vector:
                vector = {
                    key: value for key in vector.keys() | row.keys()
                    if (value := row[pivot] * vector.get(key, 0) - vector[pivot] * row.get(key, 0))
                }
        if vector:
            pivots.append((min(vector), vector))
    return len(pivots)


def check_contractions(replay_root):
    epsilon = run_path(str(replay_root / "ch39-su3-center-triplication-yukawa-proton.py"))["epsilon"]
    ranks = {}
    for flavors in ((0, 0, 0), (0, 0, 1), (0, 1, 2)):
        orders = sorted(set(permutations(flavors)))
        columns = {order: exterior_components("QQQL", (*order, 0), epsilon)
                   for order in orders}
        ranks[len(set(flavors))] = integer_rank(columns.values())
        for p, r, s in orders:
            lhs = Counter(columns[p, r, s])
            lhs.update(columns[r, p, s])
            lhs.subtract(columns[s, p, r])
            lhs.subtract(columns[s, r, p])
            assert not any(lhs.values())
    assert ranks == RANK_BY_DISTINCT_Q

    qque = exterior_components("QQUE", (0, 1, 0, 0), epsilon)
    assert qque == exterior_components("QQUE", (1, 0, 0, 0), epsilon)
    assert exterior_components("QQUE", (0, 0, 0, 0), epsilon)
    duue = [exterior_components("DUUE", flavors, epsilon)
            for flavors in ((0, 0, 1, 0), (0, 1, 0, 0))]
    assert integer_rank(duue) == 2
    assert exterior_components("DUUE", (0, 0, 0, 0), epsilon)
    assert not exterior_components("DUUE", (0, 0, 0, 0), epsilon,
                                   spin_pairs=((0, 3), (1, 2)))

    duql_weak = {"charged": (-1, -1, 0, 1), "neutral": (-1, -1, 1, 0)}
    duql_components = {}
    for channel, weak in duql_weak.items():
        components = exterior_components("DUQL", (0, 0, 0, 0), epsilon, fixed_weak=weak)
        assert len(components) == 24
        assert set(components.values()) == {-1, 1}
        duql_components[channel] = len(components)

    su2 = run_path(str(replay_root / "ch39-nonabelian-flavor-three-index-symmetry-anomalies.py"))
    center_witness = su2["check_qqql"]()
    assert center_witness["PPQ_witness_coefficient"] == -2
    assert center_witness["flavor_center_character"] == 1
    return {"qqql_ranks": ranks, "qque_symmetric": True, "duue_distinct_u_rank": 2,
            "duql_weak_component_monomials": duql_components,
            "su2_local_QQQL_coefficient": center_witness["PPQ_witness_coefficient"]}


def channels(quarks, leptons):
    # Ordered as pi0 charged, pi+ neutral, K0 charged, K+ neutral.
    a, b, c = quarks
    quark_sums = (2 * a + b, a + 2 * b, 2 * a + c, a + b + c)
    needed = tuple(-charge % MODULUS for charge in quark_sums)
    accessible = (leptons[:2], leptons, leptons[:2], leptons)
    return needed, tuple(tuple(char for char in allowed if char == need)
                         for need, allowed in zip(needed, accessible))


def check_proton_channels():
    examples = {}
    for label, up, down, leptons, expected in (
        ("all_blocked", 1, (1, 0, 4), (0, 1, 4), (False,) * 4),
        ("all_allowed", 0, (0, 1, 4), (0, 4, 1), (True,) * 4),
        ("distinct_uds_kaon_only", 2, (0, 1, 2), (2, 4, 0), (False, False, False, True)),
    ):
        assert up in down
        quarks = (up, *down[:2])
        needed, accessible = channels(quarks, leptons)
        assert tuple(map(bool, accessible)) == expected
        assert (3 * sum(down) + sum(leptons)) % MODULUS == 0
        opposite_neutral = tuple(r for r in (-needed[1] % MODULUS, -needed[3] % MODULUS)
                                 if r in leptons)
        examples[label] = {"quarks_u_d_s": quarks, "down_d_s_b": down, "leptons_e_mu_tau": leptons,
                           "needed_chars": needed, "accessible_chars": accessible,
                           "opposite_lepton_number_neutral_chars": opposite_neutral}
        if label in ("all_blocked", "all_allowed"):
            # Both choices have the ordinary continuous U(1) lift 0,+1,-1.
            assert set(down) == set(leptons) == {0, 1, 4}
    assert not examples["all_blocked"]["opposite_lepton_number_neutral_chars"]
    histograms = {"all": Counter(), "light_weak_instanton_neutral": Counter(),
                  "light_weak_instanton_neutral_distinct_uds": Counter()}
    for down, leptons in product(ORDERED_TRIPLES, repeat=2):
        anomaly = (3 * sum(down) + sum(leptons)) % MODULUS
        d, s, bottom = down
        for up in down:
            needed, accessible = channels((up, d, s), leptons)
            open_count = sum(map(bool, accessible))
            histograms["all"][open_count] += 1
            if anomaly == 0:
                histograms["light_weak_instanton_neutral"][open_count] += 1
                if up == bottom:
                    histograms["light_weak_instanton_neutral_distinct_uds"][open_count] += 1
                    assert needed[1] != needed[3] and (accessible[1] or accessible[3])
    assert histograms == {
        "all": {0: 520, 1: 2480, 2: 4800, 3: 2480, 4: 520},
        "light_weak_instanton_neutral": {0: 160, 1: 440, 2: 960, 3: 520, 4: 80},
        "light_weak_instanton_neutral_distinct_uds": {1: 80, 2: 440, 3: 200},
    }
    return {"examples": examples, "number_of_open_channel_classes": histograms}


def main():
    replay_root = Path(__file__).resolve().parent
    result = {
        "field_contents_with_optional_N": check_field_contents(),
        "duql": check_duql(),
        "basis_counts": check_basis_counts(),
        "contractions": check_contractions(replay_root),
        "proton_channels": check_proton_channels(),
    }
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
