"""Exact charge counts and signed Grassmann expansions for the common flavor line."""

from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path
from runpy import run_path


sign = run_path(str(Path(__file__).with_name("ch39-baryon-triality-operator-floor.py")))["sign"]

# (6Y, 3B, L, weak doublet, Lorentz chirality). Color is antifundamental for 3B = -1.
# Weak duals are converted to doublets with epsilon before indexing components.
FIELDS = {
    "Qbar": (-1, -1, 0, True, "R"),
    "u": (-4, -1, 0, False, "L"),
    "d": (2, -1, 0, False, "L"),
    "Lbar": (3, 0, -1, True, "R"),
    "e": (6, 0, -1, False, "L"),
    "N": (0, 0, -1, False, "L"),
    "L": (-3, 0, 1, True, "L"),
    "ebar": (-6, 0, 1, False, "R"),
    "Nbar": (0, 0, 1, False, "R"),
    "H": (3, 0, 0, True, None),
}
ANTIQUARKS = ("Qbar", "u", "d")
ANTILEPTONS = ("Lbar", "e", "N")
LEPTONS = ("L", "ebar", "Nbar")


def charges(names):
    return tuple(sum(FIELDS[name][index] for name in names) for index in range(3))


def occupations(total):
    for first in range(total + 1):
        for second in range(total - first + 1):
            yield first, second, total - first - second


def expand_names(species, counts):
    return tuple(name for name, count in zip(species, counts) for _ in range(count))


def pairing_options(indices):
    if not indices:
        yield ()
        return
    first, *rest = indices
    for offset, partner in enumerate(rest):
        remainder = rest[:offset] + rest[offset + 1:]
        for pairing in pairing_options(remainder):
            yield ((first, partner), *pairing)


def slots_with_chirality(names, chirality):
    return [i for i, name in enumerate(names) if FIELDS[name][4] == chirality]


def weak_slots(names):
    return [i for i, name in enumerate(names) if FIELDS[name][3]]


def distinct_flavors(names):
    seen = Counter()
    flavors = []
    for name in names:
        seen[name] += 1
        assert seen[name] <= 3
        flavors.append(0 if name == "H" else seen[name])
    return tuple(flavors)


def components(size, pairs, bits):
    values = [-1] * size
    for (first, second), bit in zip(pairs, bits):
        values[first], values[second] = bit, 1 - bit
    return values


def expand(names, flavors, spin_pairs, weak_pairs):
    assert len(names) == len(flavors)
    assert all(FIELDS[name][1] == -1 for name in names[:3])
    assert all(FIELDS[name][1] == 0 for name in names[3:])
    assert sorted(i for pair in spin_pairs for i in pair) == [
        i for i, name in enumerate(names) if FIELDS[name][4] is not None
    ]
    assert all(FIELDS[names[i]][4] == FIELDS[names[j]][4] for i, j in spin_pairs)
    assert sorted(i for pair in weak_pairs for i in pair) == weak_slots(names)

    coefficients = Counter()
    for colors in permutations(range(3)):
        for bits in product(range(2), repeat=len(spin_pairs) + len(weak_pairs)):
            spins = components(len(names), spin_pairs, bits[:len(spin_pairs)])
            weak = components(len(names), weak_pairs, bits[len(spin_pairs):])
            word = tuple(zip(names, flavors, (*colors, *([-1] * (len(names) - 3))), weak, spins))
            fermions = tuple(component for component in word if component[0] != "H")
            if len(set(fermions)) != len(fermions):
                continue
            ordered = tuple(sorted(fermions))
            bosons = tuple(component for component in word if component[0] == "H")
            reordering = sign(tuple(ordered.index(component) for component in fermions))
            coefficients[ordered + bosons] += sign(colors) * (-1)**sum(bits) * reordering
    return {word: coefficient for word, coefficient in coefficients.items() if coefficient}


def contractions(names):
    return product(
        pairing_options(slots_with_chirality(names, "L")),
        pairing_options(slots_with_chirality(names, "R")),
        pairing_options(weak_slots(names)),
    )


def verify_occupations():
    # Even total fermion number and odd antiquark excess imply odd lepton occupancy.
    # Below dimension nine, at most four fermions fit, regardless of the bosons.
    for fermions in (0, 2, 4):
        for quarks in range(3, fermions + 1, 2):
            leptons = fermions - quarks
            assert all(charge % 3 for charge in range(-leptons, leptons + 1, 2))

    same_sign = defaultdict(list)
    pure_sm_opposite_hypercharges = {}
    opposite_sign_hypercharge_passes = 0
    for quarks, leptons in product(occupations(3), repeat=2):
        for species, lepton_charge in ((ANTILEPTONS, -3), (LEPTONS, 3)):
            names = expand_names(ANTIQUARKS, quarks) + expand_names(species, leptons)
            q, three_b, actual_lepton_charge = charges(names)
            assert (three_b, actual_lepton_charge) == (-3, lepton_charge)
            if lepton_charge == 3 and leptons[2] == 0:
                pure_sm_opposite_hypercharges[names] = q
            if q:
                continue
            if lepton_charge == 3:
                opposite_sign_hypercharge_passes += 1
                assert len(slots_with_chirality(names, "R")) % 2 == 1
                continue
            flavors = distinct_flavors(names)
            assert any(expand(names, flavors, left + right, weak)
                       for left, right, weak in contractions(names))
            same_sign[leptons[2]].append((quarks, leptons))

    assert opposite_sign_hypercharge_passes == 5
    assert {sterile: len(rows) for sterile, rows in same_sign.items()} == {0: 2, 1: 4, 2: 4, 3: 2}
    for sterile, rows in sorted(same_sign.items()):
        print(f"d=9, (B,L)=(-1,-3), {sterile} N: {rows}")
        if sterile == 0:
            for quarks, leptons in rows:
                names = expand_names(ANTIQUARKS, quarks) + expand_names(ANTILEPTONS, leptons)
                first_generation = (1, 1, 1, *distinct_flavors(names)[3:])
                assert not any(expand(names, first_generation, left + right, weak)
                               for left, right, weak in contractions(names))
    print("d=9, (B,L)=(-1,+3): all five hypercharge-neutral occupations have odd dotted count")

    assert max(pure_sm_opposite_hypercharges.values()) == -3
    assert [names for names, q in pure_sm_opposite_hypercharges.items() if q == -3] == [
        ("d", "d", "d", "L", "L", "L")
    ]


def verify_witness(names, flavors, spin_pairs, weak_pairs, expected_charges, dimension,
                   expected_coefficient=1):
    assert charges(names) == expected_charges
    _, baryon_times_three, lepton = expected_charges
    assert (baryon_times_three + lepton) % 3 == 0
    assert 3 * sum(name != "H" for name in names) + 2 * names.count("H") == 2 * dimension

    # In the displayed slot order take colors (0, 1, 2) and the epsilon_01
    # term for every spin and weak pair. Undo sorting to read its coefficient.
    zero_bits = (0,) * len(names)
    spins = components(len(names), spin_pairs, zero_bits)
    weak = components(len(names), weak_pairs, zero_bits)
    colors = (0, 1, 2, *([-1] * (len(names) - 3)))
    word = tuple(zip(names, flavors, colors, weak, spins))
    fermions = tuple(component for component in word if component[0] != "H")
    ordered = tuple(sorted(fermions))
    canonical = ordered + tuple(component for component in word if component[0] == "H")
    coefficient = expand(names, flavors, spin_pairs, weak_pairs)[canonical]
    coefficient *= sign(tuple(ordered.index(component) for component in fermions))
    assert coefficient == expected_coefficient
    print(f"d={dimension}, q,3B,L={expected_charges}, coefficient={coefficient}: {word}")


def main():
    adjacent_spin_pairs = ((0, 1), (2, 3), (4, 5))
    verify_occupations()
    verify_witness(("u", "d", "d", "N", "N", "N"), (1, 1, 2, 1, 2, 3),
                   adjacent_spin_pairs, (), (0, -3, -3), 9)
    verify_witness(("u", "u", "u", "e", "Lbar", "Lbar"), (1, 2, 3, 3, 1, 2),
                   adjacent_spin_pairs, ((4, 5),), (0, -3, -3), 9)
    verify_witness(("d", "d", "d", "L", "L", "L", "H"), (1, 1, 1, 1, 2, 3, 0),
                   ((0, 3), (1, 4), (2, 5)), ((3, 4), (5, 6)), (0, -3, 3), 10,
                   expected_coefficient=6)
    verify_witness(("u", "u", "d", "e", "N", "N"), (1, 1, 1, 1, 1, 2),
                   ((0, 3), (1, 4), (2, 5)), (), (0, -3, -3), 9,
                   expected_coefficient=2)
    for continuous_charge, expected_insertions in ((-6, 2), (0, 0)):
        additions = (3, -3, 12, -12)
        minimum = next(n for n in range(3) if any(
            continuous_charge + sum(insertions) == 0
            for insertions in product(additions, repeat=n)
        ))
        assert minimum == expected_insertions
    print("d=9 with first-generation quarks: both pure SM occupations vanish; the uud eNN witness survives")
    print("continuous X: same-sign d=9 insertion needs two condensate fields; opposite-sign d=10 needs none")


if __name__ == "__main__":
    main()
