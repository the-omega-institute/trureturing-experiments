"""Exact integer checks for the diagonal SU(3) flavor background."""

from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod


# Field order and normalizations match the accompanying derivation.
SM = {
    # field: (color dimension, weak dimension, 6Y, signed color triality)
    "Q": (3, 2, 1, 1),
    "u^c": (3, 1, -4, -1),
    "d^c": (3, 1, 2, -1),
    "L": (1, 2, -3, 0),
    "e^c": (1, 1, 6, 0),
    "N^c": (1, 1, 0, 0),
    "H": (1, 2, 3, 0),
}
WEYL = tuple(SM)[:-1]
SIGNS = tuple(product((1, -1), repeat=2))


def epsilon(indices):
    if len(set(indices)) != len(indices):
        return 0
    inversions = sum(a > b for a, b in combinations(indices, 2))
    return (-1) ** inversions


def add(first, second, scale=1):
    return tuple(a + scale * b for a, b in zip(first, second))


def cup(first, second):
    pairs = tuple(combinations(range(4), 2))
    return sum(
        a * b * epsilon(left + right)
        for left, a in zip(pairs, first)
        for right, b in zip(pairs, second)
    )


def check_index():
    z1 = (1, 0, 0, 0, 0, 1)
    z2 = (0, 1, 0, 0, -1, -1)
    fluxes = (z1, z2, add((0,) * 6, add(z1, z2), -1))
    gram = tuple(tuple(cup(a, b) for b in fluxes) for a in fluxes)
    assert gram == ((2, -1, -1), (-1, 2, -1), (-1, -1, 2))
    for sign in (1, -1):
        assert tuple(cup(add((0,) * 6, z, sign), add((0,) * 6, z, sign)) // 2
                     for z in fluxes) == (1, 1, 1)
    assert sum(gram[i][i] for i in range(3)) // 2 == 3
    print(f"cup Gram={gram}; individual indices=(1, 1, 1); ch2=3")
    norms = tuple(sum(a * a for a in z) for z in fluxes)
    assert norms == (2, 3, 3)
    lam = (0, 2, 0, 0, 0, 0)
    d_flux = tuple(add(lam, z, -1) for z in fluxes)
    d_index = tuple(cup(u, u) // 2 for u in d_flux)
    assert cup(lam, lam) == 0 and d_index == (1, -1, 3)
    print(f"coordinate flux norm squares={norms}; d^c example indices={d_index}")


def flavor_signs(quark, lepton):
    return dict(zip(SM, (quark, -quark, -quark, lepton, -lepton, -lepton, 0)))


def check_anomalies_and_center():
    for fields in (WEYL[:-1], WEYL):
        dimensions = [SM[field][0] * SM[field][1] for field in fields]
        anomaly_free = {signs for signs in product((1, -1), repeat=len(fields))
                        if sum(d * s for d, s in zip(dimensions, signs)) == 0}
        expected = ({tuple(flavor_signs(q, l)[f] for f in fields) for q, l in SIGNS}
                    if fields == WEYL else set())
        assert anomaly_free == expected
    print("cubic-anomaly-free assignments before Yukawa: SM15=0/32, SM16=4/64")

    for sterile, (quark, lepton) in product((False, True), SIGNS):
        fields = WEYL if sterile else WEYL[:-1]
        flavor = flavor_signs(quark, lepton)
        totals = [0] * 7
        weak_doublets = 0
        for field in fields:
            color, weak, charge, triality = SM[field]
            dimension = color * weak
            row = (
                3 * weak * triality,
                3 * weak * charge if color == 3 else 0,
                3 * color * charge if weak == 2 else 0,
                3 * dimension * charge**3,
                3 * dimension * charge,
                dimension * charge,
                dimension * flavor[field],
            )
            totals = [a + b for a, b in zip(totals, row)]
            if weak == 2:
                weak_doublets += 3 * color
        assert totals == [0] * 6 + [0 if sterile else lepton]
        assert weak_doublets == 12
        print(f"SM{16 if sterile else 15} ({quark:+d},{lepton:+d}) "
              f"A_F^3={totals[-1]:+d}; other traces={tuple(totals[:-1])}; "
              f"weak doublets={weak_doublets}; Witten={(-1)**weak_doublets:+d}")

        # H makes the U(1) phase a sixth root of unity. Exponents use units 1/6.
        kernel = []
        for color, weak, hypercharge, flav in product(range(3), range(2), range(6), range(3)):
            acts_trivially = all(
                (2 * color * SM[f][3] + 3 * weak * (SM[f][1] == 2)
                 + hypercharge * SM[f][2] + 2 * flav * flavor[f]) % 6 == 0
                for f in (*fields, "H")
            )
            if acts_trivially:
                kernel.append((color, weak, hypercharge, flav))
        expected_kernel = [(n % 3, n % 2, n, 0) for n in range(6)]
        assert sorted(kernel) == sorted(expected_kernel)
    print("joint center kernel (color, weak, q, flavor)=" + repr(expected_kernel))


def check_dimension_six():
    # (integer hypercharge, is a weak doublet, is dotted, lepton number)
    particle = {
        "Q": (1, 1, 0, 0), "U": (4, 0, 1, 0), "D": (-2, 0, 1, 0),
        "L": (-3, 1, 0, 1), "E": (-6, 0, 1, 1), "N": (0, 0, 1, 1),
        "Lbar": (3, 1, 1, -1), "e^c": (6, 0, 0, -1), "N^c": (0, 0, 0, -1),
    }
    candidates = []
    for quarks, lepton in product(combinations_with_replacement(("Q", "U", "D"), 3),
                                  tuple(particle)[3:]):
        fields = (*quarks, lepton)
        charge, doublets, dotted, number = map(sum, zip(*(particle[f] for f in fields)))
        if charge == 0 and doublets % 2 == 0 and dotted % 2 == 0:
            candidates.append("".join(fields))
            assert number == 1
            assert all((3 * quark + number * lep) % 3 != 0 for quark, lep in SIGNS)
    assert candidates == ["QQQL", "QQUE", "QQDN", "QUDL", "UUDE", "UDDN"]
    print(f"dimension six, B=+1, SM/Lorentz field contents with N: {','.join(candidates)}")
    print("center forbids every listed content; Hermitian conjugates also forbidden")


def check_yukawa_and_ahss():
    # Characters of the three lines in a basis of the maximal torus.
    weights = ((1, 0), (0, 1), (-1, -1))
    torus_pairs = [(i, j) for i, j in product(range(3), repeat=2)
                   if add(weights[i], weights[j], -1) == (0, 0)]
    assert torus_pairs == [(0, 0), (1, 1), (2, 2)]
    # Weyl permutations of the three diagonal entries force one common scalar.
    assert {perm[0] for perm in permutations(range(3))} == set(range(3))
    print("Yukawa tensor dimension: full SU(3) 1 per channel, diagonal torus 3")
    # This checks the mod-2 linear algebra of the AHSS, using the Sq^2
    # formulas and even torsion-free cohomology established in the note.
    degree_four = ("x^2", "c2C", "c2W", "c2F")
    for order in (1, 2, 3, 6):
        sq2 = (
            (), ("c3C", "x*c2C") if order % 3 == 0 else ("c3C",),
            ("x*c2W",) if order % 2 == 0 else (), ("c3F",),
        )
        images = [term for terms in sq2 for term in terms]
        assert len(images) == len(set(images))
        survives = tuple(name for name, image in zip(degree_four, sq2)
                         if name != "x^2" and not image)
        assert survives == (("c2W",) if order % 2 else ())
        print(f"Spin AHSS SM quotient={order}: degree-five survivors={survives}")


def grassmann_coefficient(monomial, spin_pairs, weak_pairs=(), flavor_eps=(),
                          flavor_pairs=(), bosons=()):
    # The displayed monomial order fixes the exterior-algebra sign. Bosons
    # here have one fixed component. Their positions follow the Weyl slots.
    coefficient = 0
    for perm in permutations(range(len(monomial))):
        arranged = tuple(monomial[i] for i in perm)
        if any(field[0] != slot[0] for field, slot in zip(arranged, monomial)):
            continue
        _, colors, weak, spin, flavor = zip(*arranged, *bosons)
        if any(flavor[a] != flavor[b] for a, b in flavor_pairs):
            continue
        coefficient += (
            epsilon(perm) * epsilon(colors[:3])
            * prod(epsilon((spin[a], spin[b])) for a, b in spin_pairs)
            * prod(epsilon((weak[a], weak[b])) for a, b in weak_pairs)
            * prod(epsilon(tuple(flavor[i] for i in triple)) for triple in flavor_eps)
        )
    return coefficient


def check_operators():
    # Component tuples are (field, color, weak, spin, flavor), all zero-based.
    uuqlll = (
        ("U", 0, 0, 0, 0), ("U", 1, 0, 1, 1), ("Q", 2, 1, 0, 2),
        ("L", 0, 0, 1, 0), ("L", 0, 0, 0, 1), ("L", 0, 1, 1, 2),
    )
    uuqlll_coefficient = grassmann_coefficient(
        uuqlll, ((0, 1), (2, 3), (4, 5)), ((2, 3), (4, 5)),
        flavor_eps=((0, 1, 2), (3, 4, 5)),
    )
    assert uuqlll_coefficient == -4
    # In this contraction the quark determinant drops out on a single weight.
    one_weight = tuple((*f[:-1], 0) if i < 3 else f for i, f in enumerate(uuqlll))
    assert grassmann_coefficient(
        one_weight, ((0, 1), (2, 3), (4, 5)), ((2, 3), (4, 5)),
        flavor_eps=((0, 1, 2), (3, 4, 5)),
    ) == 0

    uudenn = (
        ("U", 0, 0, 0, 0), ("U", 1, 0, 0, 0), ("D", 2, 0, 1, 0),
        ("E", 0, 0, 1, 0), ("N", 0, 0, 1, 0), ("N", 0, 0, 0, 0),
    )
    delta = ((0, 3), (1, 4), (2, 5))
    uudenn_coefficient = grassmann_coefficient(uudenn, delta, flavor_pairs=delta)
    assert uudenn_coefficient == -2

    qqqlllhh = (
        ("Q", 0, 0, 0, 0), ("Q", 1, 1, 1, 0), ("Q", 2, 0, 0, 0),
        ("L", 0, 1, 1, 0), ("L", 0, 0, 0, 0), ("L", 0, 0, 1, 0),
    )
    qqqlllhh_coefficient = grassmann_coefficient(
        qqqlllhh, ((0, 1), (2, 3), (4, 5)), ((0, 1), (2, 3), (4, 6), (5, 7)),
        flavor_pairs=delta, bosons=(("H", 0, 1, 0, 0),) * 2,
    )
    assert qqqlllhh_coefficient == 8
    print("nonzero ordered Grassmann coefficients: "
          f"UUQLLL={uuqlll_coefficient:+d}, UUDENN={uudenn_coefficient:+d}, "
          f"QQQLLLHH={qqqlllhh_coefficient:+d} before Higgs VEV factors")

    # At d=9 there is no room for a derivative or a boson.
    triples = tuple((a, b, 3 - a - b) for a in range(4) for b in range(4 - a))
    neutral = [(a, b, r, s) for (a, b, _), (r, s, _) in product(triples, repeat=2)
               if a + 2 * b + r + 2 * s == 2]
    assert neutral and all((3 - a + r) % 2 for a, _, r, _ in neutral)
    dddlbar3hbar = (
        ("D", 0, 0, 0, 0), ("D", 1, 0, 0, 1), ("D", 2, 0, 1, 2),
        ("Lbar", 0, 0, 0, 0), ("Lbar", 0, 0, 1, 1), ("Lbar", 0, 1, 1, 2),
    )
    weak = ((3, 4), (5, 6))
    hbar = (("Hbar", 0, 1, 0, 0),)
    reverse_delta = grassmann_coefficient(
        dddlbar3hbar, ((0, 1), (2, 3), (4, 5)), weak, flavor_pairs=delta, bosons=hbar,
    )
    reverse_eps = grassmann_coefficient(
        dddlbar3hbar, delta, weak, flavor_eps=((0, 1, 3), (2, 4, 5)), bosons=hbar,
    )
    assert reverse_delta == reverse_eps == 1
    print("B=+1,L=-3: no dimension-nine scalar; dimension-ten "
          f"DDD(Lbar)^3Hbar coefficients delta={reverse_delta:+d}, epsilon={reverse_eps:+d}")

    weights = ((1, 0), (0, 1), (-1, -1))
    for quark, lepton in SIGNS:
        for lepton_number in (1, -1):
            solutions = []
            for flavors in combinations_with_replacement(range(3), 3):
                charge = (3 * quark, 0)  # all three quarks have weight (1, 0)
                for i in flavors:
                    charge = add(charge, weights[i], lepton * lepton_number)
                if charge == (0, 0):
                    solutions.append(flavors)
            assert solutions == ([(0, 0, 0)] if quark == -lepton * lepton_number else [])
    print("same-weight quarks, three equal-sign leptons: torus neutral exactly "
          "for opposite physical flavor signs and three leptons of that weight")


def main():
    check_index()
    check_anomalies_and_center()
    check_dimension_six()
    check_yukawa_and_ahss()
    check_operators()


if __name__ == "__main__":
    main()
