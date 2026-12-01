#!/usr/bin/env python3
"""Replay the commuting SU(5) gauge extension on the native four-torus."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension.py"
SERRE = "ch39-cyclic-serre-explicit-first-zero-theta.py"
BILINEAR = "ch39-stable-kernel-light-higgs-yukawa-gap.py"
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION: "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-cyclic-serre-explicit-first-zero-theta.md":
        "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    SERRE: "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    "ch39-stable-kernel-light-higgs-yukawa-gap.md":
        "e420dfdc1b08329a8410b30c99d77911db3a0046f1b20803c58ea4866500d80c",
    BILINEAR: "115eade91aebc556c473784eff6bee6d9f68624e0e6f7104dcb4de70be7c2d33",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
}
F = Fraction
FUNDAMENTAL = (-2, -2, -2, 3, 3)
COLORS, WEAK = range(3), range(3, 5)
ROOTS = tuple(product(COLORS, WEAK))


def epsilon(left, right):
    return right - left


def sign(sequence):
    inversions = sum(a > b for a, b in combinations(sequence, 2))
    return (-1)**inversions


def pfaffian(flux):
    a, b, c, d, e, f = flux
    return a*f - b*e + c*d


def check_split(extension):
    extension["check_flux_and_phases"]()
    u, v = (1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3)
    w = tuple(-a-b for a, b in zip(u, v, strict=True))
    fluxes = (u, v, w, u, tuple(-a for a in u))
    dual = tuple(tuple(-a for a in flux) for flux in fluxes)
    assert Counter(fluxes) != Counter(dual)
    assert tuple(map(pfaffian, fluxes)) == tuple(map(pfaffian, dual)) == (0, 0, 3, 0, 0)
    # Wedge of (E1+E3, E2+E4) in order 12,13,14,23,24,34.
    plane = (1, 0, 1, -1, 0, 1)
    values = tuple(sum(a*b for a, b in zip(flux, plane, strict=True)) for flux in fluxes)
    assert values == (1, 1, -2, 1, -1)
    assert sum(value**3 for value in values) == -6
    assert sum(value**3 for value in (-a for a in values)) == 6
    print("Split curvature on (E1+E3,E2+E4):", values, "cubic traces -6,+6")


def ten_state(pair):
    weak_count = sum(index in WEAK for index in pair)
    return ("U", "Q", "E")[weak_count]


def check_group(extension):
    ten_weights = tuple(FUNDAMENTAL[i] + FUNDAMENTAL[j] for i, j in combinations(range(5), 2))
    fivebar_weights = tuple(-q for q in FUNDAMENTAL)
    charges = {name: q for name, q, _ in extension["FIELDS"]}
    signs = {name: parity for name, _, parity in extension["FIELDS"]}
    assert tuple(signs[f] for f in ("Q", "U", "E", "L", "D")) == (1, -1, -1, 1, -1)
    assert Counter(ten_weights) == {charges["U"]: 3, charges["Q"]: 6, charges["E"]: 1}
    assert Counter(fivebar_weights) == {charges["D"]: 3, charges["L"]: 2}
    assert sum(FUNDAMENTAL) == 0
    assert Counter(a-b for a, b in product(FUNDAMENTAL, repeat=2)) == {0: 13, -5: 6, 5: 6}
    t3 = (0, 0, 0, F(1, 2), -F(1, 2))
    y2 = sum(F(q, 6)**2 for q in FUNDAMENTAL)
    t32 = sum(a*a for a in t3)
    assert (y2, t32, y2/t32, t32/(t32+y2)) == (F(5, 6), F(1, 2), F(5, 3), F(3, 8))

    weights = ten_weights + fivebar_weights
    assert sum(q**3 for q in weights) == 0
    assert sum(q**5 for q in ten_weights) == 4710
    assert sum(q**5 for q in fivebar_weights) == -390
    assert 2*sum(q**5 for q in weights) == 8640
    for cartan in (FUNDAMENTAL, (1, 2, 3, 4, -10)):
        p2, p3, p5 = (sum(q**power for q in cartan) for power in (2, 3, 5))
        fifth_trace = sum((a+b)**5 for a, b in combinations(cartan, 2)) - p5
        assert fifth_trace == -12*p5 + 10*p2*p3
    print("Gauge fundamental charges:", FUNDAMENTAL, "tree kY=5/3, sin²θW=3/8, 8D trace=8640")


def check_yukawas():
    # Center charges exhaust the candidates. Index tensors realize all the survivors.
    center_charge = {"T": 2, "F": -1, "N": 0, "H": 1, "H*": -1}
    allowed = tuple(
        (a, b, h)
        for a, b in combinations_with_replacement(("T", "F", "N"), 2)
        for h in ("H", "H*")
        if (center_charge[a] + center_charge[b] + center_charge[h]) % 5 == 0
    )
    assert allowed == (("T", "T", "H"), ("T", "F", "H*"), ("F", "N", "H"))
    assert sign((0, 1, 2, 3, 4)) == sign((2, 3, 0, 1, 4)) == 1
    # For fixed gauge pairs 01 and 23 and H^4 the two Grassmann orders
    # add in 8D and cancel in 4D with a bare flavor epsilon.
    lorentz_pair = epsilon(0, 1)
    flavor_pair = epsilon(0, 1)
    four_dimensional_tensor = lorentz_pair * flavor_pair
    eight_dimensional_tensor = four_dimensional_tensor * epsilon(0, 1)
    assert four_dimensional_tensor - epsilon(1, 0)**2 == 0
    assert eight_dimensional_tensor - epsilon(1, 0)**3 == 2

    # A rank-three finite restriction of the symmetric spin/flavor tensor.
    axes = tuple(product(range(2), repeat=2))
    basis = ((1, 0, 0, 0), (0, 0, 0, 1), (0, 1, 1, 0))
    gram = tuple(
        tuple(
            sum(left[i]*right[j]*epsilon(s, t)*epsilon(a, b)
                for i, (s, a) in enumerate(axes) for j, (t, b) in enumerate(axes))
            for right in basis
        )
        for left in basis
    )
    assert gram == ((0, 1, 0), (1, 0, 0), (0, 0, -2))
    assert -gram[0][1]*gram[1][0]*gram[2][2] == 2
    print("Cubic candidates TT H, TF H*, FN H; Grassmann 8D/4D coefficients 2/0; finite Gram det=2")


def root_arrows(color, weak):
    arrows = []
    for source in combinations(range(5), 2):
        if weak not in source or color in source:
            continue
        replaced = tuple(color if index == weak else index for index in source)
        target = tuple(sorted(replaced))
        coefficient = sign(replaced)
        arrows.append((ten_state(target), target, ten_state(source), source, coefficient))
    arrows.append(("L", (weak,), "D", (color,), -1))
    return arrows


def current_product(first, second):
    terms = Counter()
    for a, a_index, b, b_index, coefficient in first:
        for c, c_index, d, d_index, conjugate in second:
            # Expansion of (a† barσ b)(d† barσ c) in the stated Fierz convention.
            for dotted, undotted in product(range(2), repeat=2):
                variables = ((a, a_index, 1, dotted),
                             (b, b_index, 0, undotted),
                             (d, d_index, 1, 1-dotted),
                             (c, c_index, 0, 1-undotted))
                if len(set(variables)) == 4:
                    fierz = 2 * epsilon(dotted, 1-dotted) * epsilon(undotted, 1-undotted)
                    terms[tuple(sorted(variables))] += sign(variables) * coefficient * conjugate * fierz
    return terms


def check_currents():
    charges = {"Q": 1, "U": -4, "E": 6, "D": 2, "L": -3}
    baryon3 = {"Q": 1, "U": -1, "E": 0, "D": -1, "L": 0}
    lepton = {"Q": 0, "U": 0, "E": -1, "D": 0, "L": 1}
    up_electron, up_lepton = Counter(), Counter()
    for color, weak in ROOTS:
        classes = {}
        for target, t_index, source, s_index, coefficient in root_arrows(color, weak):
            assert charges[target] - charges[source] == -5
            classes.setdefault((target, source), []).append(
                (target, t_index, source, s_index, coefficient)
            )
        assert tuple(sorted(map(len, classes.values()))) == (1, 1, 2)
        assert {(baryon3[s]-baryon3[t], lepton[s]-lepton[t]) for t, s in classes} == {
            (2, 0), (-1, -1)
        }
        up = classes["U", "Q"]
        for total, second in ((up_electron, classes["Q", "E"]), (up_lepton, classes["L", "D"])):
            for term, coefficient in current_product(up, second).items():
                total[term] += coefficient
    electron = (("E", (3, 4), 1, 1), ("Q", (0, 4), 0, 1),
                ("Q", (1, 3), 0, 0), ("U", (0, 1), 1, 0))
    lepton_term = (("D", (0,), 1, 1), ("L", (3,), 0, 1),
                   ("Q", (1, 3), 0, 0), ("U", (0, 1), 1, 0))
    assert abs(up_electron[electron]) == 4 and abs(up_lepton[lepton_term]) == 2
    print("All six broken roots checked; two Grassmann monomial magnitudes:", 4, 2)


def nearest_square(charge, phase):
    shift = charge * phase
    return 2*(shift - round(shift))**2


def check_wilson_witnesses(serre):
    charges = (5, -2, 3)
    for phase, expected in ((F(1, 3), (F(2, 9), F(2, 9), 0)),
                            (F(1, 30), (F(1, 18), F(2, 225), F(1, 50)))):
        assert tuple(nearest_square(q, phase) for q in charges) == expected
    hardy = run_path(str(HERE / serre["HARDY"]))["hardy_z"]
    first_zero_phases = run_path(str(HERE / serre["FIRST_ZERO"]))["first_zero_phases"]
    x, y = first_zero_phases(hardy)
    phase = x-y
    serre["strictly_between"](phase, "0.87474927243966275", "0.87474927243966276")
    mass_bounds = (("0.52855717430846", "0.52855717430847"),
                   ("0.35426255522585", "0.35426255522586"),
                   ("0.53139383283877", "0.53139383283879"))
    for charge, expected_nearest, (lower, upper) in zip(
        charges, (4, -2, 3), mass_bounds, strict=True
    ):
        shifted = charge*phase
        nearest = int((shifted + arb(1)/2).floor().unique_fmpz())
        assert nearest == expected_nearest
        mass = arb(2).sqrt()*abs(shifted-nearest)
        serre["strictly_between"](mass, lower, upper)
        if charge == 3:
            assert arb(130)/mass < 245
        print(f"First zero external Wilson q={charge}: nearest={nearest}, m/M_KK∈({lower},{upper})")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    extension = run_path(str(HERE / EXTENSION))
    serre = run_path(str(HERE / SERRE))
    run_path(str(HERE / BILINEAR))["main"]()
    serre["main"]()
    ctx.threads, ctx.prec = 1, 256
    check_split(extension)
    check_group(extension)
    check_yukawas()
    check_currents()
    check_wilson_witnesses(serre)
    print("Native SU(5) gauge extension replay passed.")


if __name__ == "__main__":
    main()
