"""Exact integer checks of the u,u,d projection in the X = 3B + L model."""

from collections import Counter
from itertools import permutations, product
from pathlib import Path
from runpy import run_path


# Reuse the Grassmann permutation sign and the published QQQL coefficient.
CERTIFICATE = run_path(str(Path(__file__).with_name("ch39-baryon-triality-operator-floor.py")))
sign = CERTIFICATE["sign"]
BITS = (0, 1)
HYPERCHARGE = {"Q": 1, "U": 4, "D": -2, "L": -3, "E": -6, "N": 0}
DOUBLETS = ("Q", "L", "H")
DOTTED = ("U", "D", "E", "N")


def allowed_contents(dimension):
    """Necessary hypercharge, weak-center and spin-center conditions."""
    budget = dimension - 9
    unit_counts = range(budget + 1)
    strength_counts = range(budget // 2 + 1)
    contents = set()
    for r, s, e, n in product(range(3), BITS, BITS, range(3)):
        quarks = "Q" * (3 - r - s) + "U" * r + "D" * s
        leptons = "L" * (3 - e - n) + "E" * e + "N" * n
        fields = quarks + leptons
        q = sum(HYPERCHARGE[field] for field in fields)
        weak = sum(field in DOUBLETS for field in fields)
        dotted = sum(field in DOTTED for field in fields)
        for h, hbar, derivatives, strengths in product(unit_counts, unit_counts, unit_counts, strength_counts):
            if budget != h + hbar + derivatives + 2 * strengths:
                continue
            if q + 3 * (h - hbar) or (weak + h + hbar) % 2:
                continue
            if (dotted + derivatives) % 2 or (6 - dotted + derivatives) % 2:
                continue
            contents.add((r, s, e, n, h, hbar, derivatives, strengths))
    return contents


def epsilon_product(components, pairs):
    value = 1
    for first, second in pairs:
        # epsilon_01 = +1, epsilon_10 = -1.
        value *= components[second] - components[first]
    return value


def project(fields, weak_pairs, spin_pairs, *, jets=(), extra_spins=(), fixed_spins=()):
    """Expand a specified contraction after H=(0,1) and the six-leg projection.

    The first three slots are quarks. The remaining fermion slots have distinct
    lepton flavors. Marked jets and extra commuting tensor components are fixed
    in this projection. A component key is (color or lepton slot, field,
    weak component or -1 for singlets, spin, derivative flag).
    """
    doublet_slots = [slot for slot, field in enumerate(fields) if field in DOUBLETS]
    coefficients = Counter()
    for components in product(BITS, repeat=len(doublet_slots)):
        weak = dict(zip(doublet_slots, components))
        if any(weak[slot] != 1 for slot, field in enumerate(fields) if field == "H"):
            continue
        down = sum(field == "D" or (field == "Q" and weak[slot] == 1)
                   for slot, field in enumerate(fields[:3]))
        charged = sum(field == "E" or (field == "L" and weak[slot] == 1)
                      for slot, field in enumerate(fields[3:6], start=3))
        if (down, charged) != (1, 1):
            continue
        weak_sign = epsilon_product(weak, weak_pairs)
        if not weak_sign:
            continue
        for spins in product(BITS, repeat=6):
            if any(spins[slot] != component for slot, component in fixed_spins):
                continue
            spin_sign = epsilon_product(spins + extra_spins, spin_pairs)
            if not spin_sign:
                continue
            for colors in permutations(range(3)):
                labels = colors + (3, 4, 5)
                word = tuple((labels[slot], field, weak.get(slot, -1), spins[slot], int(slot in jets))
                             for slot, field in enumerate(fields[:6]))
                coefficients[tuple(sorted(word))] += sign(colors) * sign(word) * weak_sign * spin_sign
    return {word: value for word, value in coefficients.items() if value}


def coefficient(polynomial, word, expected):
    # Witness tuples omit the derivative flag for undifferentiated fields.
    key = tuple(term + (0,) if len(term) == 4 else term for term in word)
    assert key == tuple(sorted(key))
    value = polynomial.get(key, 0)
    assert value == expected, (key, value, expected)
    return value


def verify():
    bare = {
        (2, 0, 0, 0), (1, 0, 0, 1), (2, 1, 0, 1), (0, 0, 0, 2),
        (1, 1, 0, 2), (2, 0, 1, 1), (1, 0, 1, 2), (2, 1, 1, 2),
    }
    assert all(not allowed_contents(dimension) for dimension in range(9))
    assert allowed_contents(9) == {shape + (0, 0, 0, 0) for shape in bare}
    assert not allowed_contents(10)
    no_n_d11 = {row for row in allowed_contents(11) if row[3] == 0}
    assert Counter(row[4:] for row in no_n_d11) == {
        (2, 0, 0, 0): 4, (1, 1, 0, 0): 1, (1, 0, 1, 0): 3,
        (0, 0, 2, 0): 1, (0, 0, 0, 1): 1,
    }
    assert {row[:4] for row in no_n_d11 if row[4:] == (2, 0, 0, 0)} == {
        (0, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0), (2, 1, 1, 0),
    }
    print("d=9 (r,s,e,n) necessary contents:", sorted(bare))
    print("d=10 necessary contents: 0")
    print("d=11 no N, counts by (H,Hdagger,D,F):", sorted(Counter(row[4:] for row in no_n_d11).items()))

    pairings = (((2, 3), (4, 5)), ((2, 4), (3, 5)), ((2, 5), (3, 4)))
    for weak_pairs, left_pairs in product(pairings, repeat=2):
        assert not project("UUQLLL", weak_pairs, ((0, 1),) + left_pairs)
    print("d=9 UUQLLL: all 9 weak/spin pairings vanish after the same-u projection")

    qqql_weak = ((0, 1), (2, 3))
    qqql_spin = ((0, 1), (2, 3))
    qqql = ((0, "Q", 0, 0), (1, "Q", 1, 1), (2, "Q", 0, 0), (3, "L", 1, 1))
    qqql_coefficient = CERTIFICATE["qqql"]()
    assert qqql_coefficient == 4

    two_n = project("QQQLNN", qqql_weak, qqql_spin + ((4, 5),))
    print("d=9 QQQLNN witness:", coefficient(two_n, qqql + ((4, "N", -1, 0), (5, "N", -1, 1)), qqql_coefficient))
    one_n = project("QQULLN", ((0, 1), (3, 4)), ((0, 1), (3, 4), (2, 5)))
    one_n_word = ((0, "Q", 0, 0), (1, "Q", 1, 1), (2, "U", -1, 0),
                  (3, "L", 1, 1), (4, "L", 0, 0), (5, "N", -1, 1))
    print("d=9 QQULLN witness:", coefficient(one_n, one_n_word, 2))
    two_h = project("QQQLLLHH", qqql_weak + ((4, 6), (5, 7)), qqql_spin + ((4, 5),))
    print("d=11 QQQLLLHH witness:", coefficient(two_h, qqql + ((4, "L", 0, 0), (5, "L", 0, 1)), qqql_coefficient))

    # Fixed component D^(0,dot0) on the first Q.
    one_h = project("QQULLLH", ((0, 1), (3, 4), (5, 6)),
                    ((0, 1), (3, 4), (6, 5), (7, 2)), jets=(0,), extra_spins=(0, 0))
    one_h_word = ((0, "Q", 0, 0, 1), (1, "Q", 1, 1), (2, "U", -1, 1),
                  (3, "L", 1, 1), (4, "L", 0, 0), (5, "L", 0, 1))
    print("d=11 D QQULLLH witness:", coefficient(one_h, one_h_word, 1))

    # The time-time component of D_mu on U and D^mu on Q has metric sign +.
    two_d = project("UUQLLL", ((2, 3), (4, 5)), ((0, 1), (2, 3), (4, 5)), jets=(0, 2))
    last_leptons = ((3, "L", 0, 1), (4, "L", 0, 0), (5, "L", 1, 1))
    derivative_word = ((0, "U", -1, 0, 1), (1, "U", -1, 1), (2, "Q", 1, 0, 1))
    swapped_jet = ((0, "U", -1, 0), (1, "U", -1, 1, 1), (2, "Q", 1, 0, 1))
    print("d=11 D^2 UUQLLL witnesses:", coefficient(two_d, derivative_word + last_leptons, -1),
          coefficient(two_d, swapped_jet + last_leptons, 1))

    field_strength = project("UUQLLL", ((2, 3), (4, 5)), ((2, 3), (4, 5)),
                             fixed_spins=((0, 0), (1, 0)))
    strength_word = ((0, "U", -1, 0), (1, "U", -1, 0), (2, "Q", 1, 0))
    print("d=11 B_dot0dot0 UUQLLL witness:", coefficient(field_strength, strength_word + last_leptons, -2))

    verify_derivative_kinematics()
    # The only two-factor X=-6 singlet dressing available from S_3 and S_12.
    singlet_charges = (-12, -3, 3, 12)
    assert [(a, b) for a, b in product(singlet_charges, repeat=2) if a + b == -6] == [(-3, -3)]
    print("minimum EFT d: without N = 11, with light N = 9")


def verify_derivative_kinematics():
    def dot(p, q):
        return p[0] * q[0] - sum(pi * qi for pi, qi in zip(p[1:], q[1:]))

    incoming = ((1, 1, 0, 0), (1, 0, 1, 0), (1, -1, 0, 0))
    u0, u1, down = incoming
    outgoing = incoming
    l1, l2, l3 = outgoing
    assert all(p[0] > 0 and dot(p, p) == 0 for p in incoming + outgoing)
    assert tuple(map(sum, zip(*incoming))) == tuple(map(sum, zip(*outgoing)))
    assert all(dot(p, q) > 0 for p, q in ((u0, u1), (down, l1), (l2, l3)))
    difference = dot(u0, down) - dot(u1, down)
    assert difference == 1
    print("d=11 D^2 on-shell momentum factor:", difference)


if __name__ == "__main__":
    verify()
