#!/usr/bin/env python3
"""Exact C5 fiber comparison on the marked pentagram torus."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-cyclic-serre-explicit-first-zero-theta.py":
        "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    "ch39-cyclic-serre-minimal-reduced-equivariant-charge.py":
        "6971e435ac1def35c8ae762d45d4d4e46f9c15f9e4aebdf81cfdf78319ec5f37",
    "ch39-cyclic-serre-punctual-charge-two.py":
        "509f60602ccc1271372d8ff208bb3ff601ca93de56a660f93419250180a29232",
    "ch39-four-jet-weierstrass-cyclic-charge-two.py":
        "54196599e49a30650aa3a14939ea3b589259ddae99b8141dc2417608be59a804",
    "ch39-cyclic-serre-family-characters-and-ckm.md":
        "4a47bd82621cadebc39eed0366cc82e3b7ce63766e333f4cd8bf872f9c5f0eee",
    "ch39-cyclic-serre-zero-holdout-score.py":
        "67c0f09706c2cc2429c2590f5d271a10fceaf06a85191d0f2b3e775d732b7f6d",
}
WEIGHTS = range(5)
TANGENT = (1, 3)
CANONICAL = -sum(TANGENT) % 5


def paired(weight):
    return tuple(sorted((weight % 5, -weight % 5)))


def conjugacy_table(fibers):
    return tuple(pair[0] for pair in fibers)


def chern_residue(fibers, generator=1):
    euler = TANGENT[0] * TANGENT[1] * generator**2
    numerator = sum(a * b * generator**2 for a, b in fibers)
    return numerator * pow(euler, -1, 5) % 5


def holomorphic_trace(fibers, character, sign, reduce):
    # Multiply the asserted trace by the Lefschetz denominator before comparing.
    for k in range(1, 5):
        fixed_trace = reduce((k * a, 1) for pair in fibers for a in pair)
        section_trace = reduce(
            (k * (a - i * TANGENT[0] - j * TANGENT[1]), sign * (-1)**(i + j))
            for a, i, j in product(character, range(2), range(2))
        )
        if fixed_trace != section_trace:
            return False
    return True


def check_clifford(multiply):
    # Gaussian integer entries make every one of these operations exact.
    unit = ((1, 0), (0, 1))
    pauli_x = ((0, 1), (1, 0))
    pauli_y = ((0, -1j), (1j, 0))
    pauli_z = ((1, 0), (0, -1))

    def tensor(a, b):
        slots = tuple(product(range(2), repeat=2))
        return tuple(tuple(a[i][j] * b[k][l] for j, l in slots) for i, k in slots)

    def scale(c, matrix):
        return tuple(tuple(c * a for a in row) for row in matrix)

    gamma = (tensor(pauli_x, unit), tensor(pauli_y, unit),
             tensor(pauli_z, pauli_x), tensor(pauli_z, pauli_y))
    first = multiply(gamma[0], gamma[1])
    second = multiply(gamma[2], gamma[3])
    chirality = multiply(first, second)
    clifford = (chirality, *(scale(1j, multiply(chirality, g)) for g in gamma))
    identity = tensor(unit, unit)
    for i, a in enumerate(clifford):
        assert multiply(a, a) == identity
        assert sum(a[j][j] for j in range(4)) == 0
        for b in clifford[:i]:
            assert multiply(a, b) == scale(-1, multiply(b, a))
    quaternion = multiply(clifford[1], clifford[3])

    def conjugate(matrix):
        return tuple(tuple(a.conjugate() for a in row) for row in matrix)

    assert multiply(quaternion, conjugate(quaternion)) == scale(-1, identity)
    for a in clifford:
        assert multiply(quaternion, conjugate(a)) == multiply(a, quaternion)
    # The two rotation-plane Clifford products are diagonal in this frame.
    for j in range(4):
        sign_product = first[j][j] * second[j][j]
        assert chirality[j][j] == sign_product
        assert sign_product in (-1, 1)
    assert sum(chirality[j][j] == 1 for j in range(4)) == 2
    print("Wilson Clifford: rank two on both signs, commuting quaternionic structure")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name

    punctual = run_path(str(HERE / "ch39-cyclic-serre-punctual-charge-two.py"))
    arithmetic_name = punctual["SOURCE"] + ".py"
    arithmetic_hash = punctual["SOURCE_HASHES"][arithmetic_name]
    assert sha256((HERE / arithmetic_name).read_bytes()).hexdigest() == arithmetic_hash
    arithmetic = run_path(str(HERE / arithmetic_name))
    check_clifford(arithmetic["multiply"])
    line = tuple(punctual["check_geometry"](arithmetic))
    punctual["check_sections"](line)
    reduce = punctual["reduce_cyclotomic"]
    rotate = punctual["R"]
    act = punctual["act"]
    assert line == (0, 3, 2, 2, 3)

    fixed_mod_five = {
        a for a in product(WEIGHTS, repeat=4)
        if all((b - c) % 5 == 0 for b, c in zip(act(rotate, a), a, strict=True))
    }
    step = (-4, -3, -2, -1)
    assert fixed_mod_five == {
        tuple(j * a % 5 for a in step) for j in WEIGHTS
    }
    dual_rotate = tuple(zip(*rotate))
    fixed_spin = [
        p for p in product(range(2), repeat=4)
        if tuple(a % 2 for a in act(dual_rotate, p)) == p
    ]
    assert fixed_spin == [(0, 0, 0, 0)]

    # Half-angle weights before the central sign are (±1 ±(-2))/2 in fifth-turn units.
    # Centering the second real rotation as -2, the four numerators are odd.
    centered_angles = (1, -2)
    spin = {}
    for signs in product((-1, 1), repeat=2):
        raw = Fraction(sum(a * b for a, b in zip(signs, centered_angles)), 2)
        assert (2 * raw) % 2 == 1
        true_weight = (raw + Fraction(5, 2)) % 5
        assert true_weight.denominator == 1
        spin[signs] = int(true_weight)
    even_spin = tuple(sorted(spin[s] for s in spin if s[0] == s[1]))
    odd_spin = tuple(sorted(spin[s] for s in spin if s[0] != s[1]))
    assert (odd_spin, even_spin) == ((1, 4), (2, 3))
    print(f"physical Spin+={odd_spin}, Spin-={even_spin}, both uniform")

    shifted = [tuple(paired(a + r) for a in line) for r in WEIGHTS]
    assert {chern_residue(row, k) for row in shifted for k in range(1, 5)} == {3}
    assert len({conjugacy_table(row) for row in shifted}) == 5
    for r, row in enumerate(shifted):
        print(f"theta shift {r}: {conjugacy_table(row)}; c2 mod 5 = 3")
    # Flat holonomies are constant across the five step directions. The
    # gluing shift j*e1 gives -m*j, using the forward fiber convention.
    for m, r in product(WEIGHTS, repeat=2):
        affine = tuple(paired(r - m * j) for j in WEIGHTS)
        assert chern_residue(affine) == 0
        assert affine not in shifted
        theta_affine = tuple(paired(line[j] + r - m * j) for j in WEIGHTS)
        assert chern_residue(theta_affine) == 3
    print("25 normalized flat-holonomy / character combinations: c2 mod 5 = 0")

    # Read the free Bloch fixed momenta using f(P_j, -), only after choosing f.
    # gamma5 in physical orientation is the product of the two spin signs.
    form = ((0, 0, 1, -1), (0, 0, 0, 1), (-1, 0, 0, 0), (1, -1, 0, 0))
    dual_fixed_generator = act(tuple(zip(*form)), step)
    assert tuple(a % 5 for a in (*dual_fixed_generator, -sum(dual_fixed_generator))) == (1,) * 5
    mass = Fraction(139, 40)
    midpoint = Fraction(25, 4) - mass
    assert 0 < midpoint and midpoint**2 < Fraction(125, 16)
    assert mass < Fraction(7, 2) < Fraction(25, 4)
    light_centers = (0, 1, 4)
    negative_bloch = tuple(even_spin if j in light_centers else odd_spin for j in WEIGHTS)
    positive_bloch = tuple(odd_spin if j in light_centers else even_spin for j in WEIGHTS)
    assert conjugacy_table(negative_bloch) == (2, 2, 1, 1, 2)
    assert (chern_residue(negative_bloch), chern_residue(positive_bloch)) == (2, 3)
    assert negative_bloch not in shifted and positive_bloch == shifted[1]
    assert [r for r, row in enumerate(shifted) if row == positive_bloch] == [1]
    print("free Wilson negative bands: (2, 2, 1, 1, 2); c2 mod 5 = 2")
    print("free Wilson positive bands: (1, 1, 2, 2, 1); c2 mod 5 = 3")
    first_window_mass = Fraction(1, 16)
    assert (Fraction(25, 4) - first_window_mass)**2 > Fraction(125, 16)
    first_window = tuple(odd_spin if j == 0 else even_spin for j in WEIGHTS)
    assert chern_residue(first_window) == 1
    print("first Wilson window positive bands: (1, 2, 2, 2, 2); c2 mod 5 = 1")

    section_weights = (0, 1, 3, 4)
    missing, = set(WEIGHTS).difference(section_weights)
    shift, = [r for r in WEIGHTS if (2*r + missing + CANONICAL) % 5 == 0]
    assert shift == 1
    free = shifted[shift]
    for translation in WEIGHTS:
        normalized_line = tuple((line[(j + translation) % 5] - line[translation]) % 5
                                for j in WEIGHTS)
        assert normalized_line == tuple((3*j*j + translation*j) % 5 for j in WEIGHTS)
        translated_fibers = tuple(paired(line[(j + translation) % 5] + shift)
                                  for j in WEIGHTS)
        assert chern_residue(translated_fibers) == 3
        if translation:
            assert translated_fibers != free
    assert free == positive_bloch and free[0] != shifted[0][0]

    cases = (((0, "x4", "0"),), ((1, "sq", "0"),))
    for scheme, held_out in zip(cases, (0, 1), strict=True):
        assert punctual["stable"](scheme)
        twist, by_point = punctual["fiber_weights"](scheme, line)
        charge_two = tuple(by_point[punctual["signed"](j)] for j in WEIGHTS)
        assert twist == shift and chern_residue(charge_two) == 2
        assert [j for j in WEIGHTS if free[j] != charge_two[j]] == [held_out]
        assert charge_two[held_out] == (2, 3) and free[held_out] == (1, 4)
        assert charge_two not in shifted
        print(f"charge two, hold out P{held_out}: {conjugacy_table(charge_two)}; c2 mod 5 = 2")
        if held_out == 0:
            origin_jet = charge_two

    for rank, fibers in ((3, free), (2, origin_jet)):
        h1, = [weights for weights in combinations_with_replacement(WEIGHTS, rank)
               if holomorphic_trace(fibers, weights, -1, reduce)]
        positive_dirac = tuple(sorted((a + pow(2, -1, 5)*CANONICAL) % 5 for a in h1))
        assert positive_dirac == {3: (0, 2, 3), 2: (2, 3)}[rank]
        print(f"charge {rank}: H1={h1}, periodic untwisted positive Dirac={positive_dirac}")
    print("PASS: exact fixed-point and character comparisons")


if __name__ == "__main__":
    main()
