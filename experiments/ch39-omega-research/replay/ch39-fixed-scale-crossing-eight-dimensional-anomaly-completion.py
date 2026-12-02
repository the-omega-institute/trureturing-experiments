#!/usr/bin/env python3
"""Replay the eight-dimensional spectator completion at the fixed KK scale."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
FIXED = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
SPECTRUM = "ch39-instantonic-collision-twist-spectrum"
SU5 = "ch39-native-su5-gut-extension-test"
SOURCE_HASHES = {
    f"{FIXED}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    f"{FIXED}.py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    f"{SPECTRUM}.md": "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    f"{SPECTRUM}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    f"{SU5}.md": "1c88813bc3e9ded651c2a6c1d2023f500373e0bfbaea948398442087ba2b4f75",
    f"{SU5}.py": "a578db305a82547ca328a31161d763d0be0731a8c8522efebf3464d6ae6971ad",
    "ch39-cyclic-serre-family-characters-and-ckm.md":
        "4a47bd82621cadebc39eed0366cc82e3b7ce63766e333f4cd8bf872f9c5f0eee",
    "ch39-polarized-adjacent-step-derives-spin-and-charge-line.md":
        "91a99b3f1d342ef616d5e027d4e64c4566764a194bd6a99ddc517f88003387c5",
    "ch39-rh-shrinking-tolerance-fixed-scale-actual-crossings.md":
        "2f4ed9fc3c5f8f8c30cf2f530da3fe0a00867444b869ce89ddba662d965a80fc",
}

F = Fraction
HALF = F(1, 2)
SPIN = (0, 0, 1, 1)
REP_DIMENSIONS = {"Q": (3, 2), "U": (3, 1), "D": (3, 1), "L": (1, 2), "E": (1, 1)}
CHARGES = {"Q": 1, "U": -4, "D": 2, "L": -3, "E": 6}


def load_certificate(stem):
    return run_path(str(HERE / f"{stem}.py"))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def one_weyl_shells(spectrum, j, q, d, ceiling):
    """Return positive Dirac multiplicities and the number of zero chiral pairs."""
    shift = tuple(
        spectrum["balanced"](F(j, 5) + F(bit, 2) + q * d * step)
        for bit, step in zip(SPIN, spectrum["SHORT"], strict=True)
    )
    shells = Counter()
    for momentum in spectrum["shifted_grid"](shift, (ceiling,) * 4):
        energy = spectrum["norm_squared"](momentum)
        if energy <= ceiling:
            shells[energy] += 2
    zeros = shells.pop(F(0), 0)
    return dict(sorted(shells.items())), zeros


def balanced_five_step_gap(j, q, d):
    """Minimize the norm over five integer lifts with zero sum."""
    periods = (F(j, 5), F(j, 5), F(j, 5) + HALF + q*d,
               F(j, 5) - HALF - q*d, F(j, 5))
    residues = sorted((p % 1 for p in periods), reverse=True)
    num_lowered = sum(residues)
    assert num_lowered.denominator == 1
    return sum((r - (i < num_lowered))**2 for i, r in enumerate(residues))


def check_characters_and_spectra(spectrum):
    spectrum["check_fixed_characters"]()
    torsion = {(*coords, -sum(coords) % 5) for coords in product(range(5), repeat=4)}
    fixed = {values for values in torsion if values[1:] + values[:1] == values}
    assert fixed == {(j,) * 5 for j in range(5)}
    orbits = {min(values[i:] + values[:i] for i in range(5)) for values in torsion - fixed}
    assert len(orbits) == 124 and len(torsion - fixed) == 5 * len(orbits)
    print("5-torsion characters: 5 fixed (4 exact order 5), 124 other orbits of size 5")

    positive_shells = {
        (0, 1): {F(2): 40},
        (0, 0): {HALF: 4, F(3, 2): 12, F(5, 2): 24},
        (1, 1): {F(4, 5): 10, F(14, 5): 60},
        (1, 0): {F(3, 10): 2, F(13, 10): 12, F(23, 10): 22},
        (2, 1): {F(6, 5): 20},
        (2, 0): {F(7, 10): 6, F(17, 10): 16, F(27, 10): 20},
    }
    for j in range(5):
        inverse_class = min(j, 5-j)
        for q in CHARGES.values():
            parity = q % 2
            shells, zeros = one_weyl_shells(spectrum, j, q, HALF, F(3))
            assert shells == positive_shells[inverse_class, parity]
            assert zeros == 2 * (j == 0 and parity == 1)
            assert balanced_five_step_gap(j, q, HALF) == (0 if zeros else min(shells))
            expected_pair = {energy: 2 * amount for energy, amount in shells.items()}
            if zeros:
                expected_pair[0] = 2 * zeros
            assert spectrum["shell_counts"](j, SPIN, q, HALF, F(3)) == expected_pair

            # Check the charge and inverse-character spectra away from the half turn.
            for d in (F(49, 100), F(51, 100)):
                near, near_zeros = one_weyl_shells(spectrum, j, q, d, F(3))
                assert (near, near_zeros) == one_weyl_shells(spectrum, -j, q, d, F(3))
                if j:
                    assert not near_zeros and min(near) == balanced_five_step_gap(j, q, d)
                    assert min(near) > F(1, 5)

    for (j, parity), shells in positive_shells.items():
        zeros = 2 * (j == 0 and parity == 1)
        layers = ", ".join(f"{energy}:{count}" for energy, count in shells.items())
        print(f"one Weyl j={j} parity={parity}: zero pairs={zeros}; s:m up to 3 = {layers}")


def check_anomaly(fields):
    su5 = load_certificate(SU5)
    su5["check_group"]({"FIELDS": fields})
    fundamental = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    fundamental.append((-1,) * 4)
    ten = [tuple(a + b for a, b in zip(x, y, strict=True))
           for x, y in combinations(fundamental, 2)]
    family = ten + [tuple(-a for a in weight) for weight in fundamental]
    q_generator = (-2, -2, -2, 3)
    charge_weights = Counter(dot(weight, q_generator) for weight in family)
    assert charge_weights == {q: prod(REP_DIMENSIONS[name]) for name, q in CHARGES.items()}

    # For a trace of a k-th power, each monomial coefficient is the sum
    # of products below times the same positive multinomial coefficient.
    signed_weights = [(1, (*weight, t)) for weight in family for t in (-1, 1)]
    signed_weights += [(-2, (*weight, 0)) for weight in family]
    for degree in (1, 3, 5):
        for indices in combinations_with_replacement(range(5), degree):
            assert sum(sign * prod(weight[i] for i in indices)
                       for sign, weight in signed_weights) == 0
    print("signed trace coefficients in independent SU(5) Cartan and SU(2)_F variables vanish: 1,3,5")


def check_window(fixed):
    ball, enclose = fixed["ball"], fixed["enclose"]
    weights = {}
    for name, q in CHARGES.items():
        color, weak = REP_DIMENSIONS[name]
        weights[name] = (F(q*q*color*weak, 45), F(2*color, 3) if weak == 2 else 0,
                         F(2*weak, 3) if color == 3 else 0)

    odd, even = (
        tuple(map(sum, zip(*(weights[name] for name in CHARGES if CHARGES[name] % 2 == parity))))
        for parity in (1, 0)
    )
    assert odd == (F(8, 15), F(8, 3), F(4, 3))
    assert even == (F(32, 15), 0, F(4, 3))
    projection = (5, 3, -8)
    sm_beta = (F(41, 10), F(-19, 6), -7)
    assert dot(projection, odd) == dot(projection, even) == 0
    assert dot(projection, sm_beta) == 67

    two_pi = 2 * arb.pi()
    a0 = [2 * two_pi / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583")]
    log_ratio = two_pi * dot(projection, a0) / 67
    required = (two_pi*(a0[1] - a0[2]) - ball(F(23, 6))*log_ratio) / ball(F(4, 3))
    mu = 1000 * log_ratio.exp()
    a = (arb(2 * 10**16) / mu)**2
    enclose("mu_star [GeV]", mu, "669943233741440.89", "669943233741440.90")
    enclose("a", a, "891.21806465215654", "891.21806465215655")
    enclose("required total W_odd - W_even", required, "14.27147026", "14.27147028")

    trace_bound = 4 * (1 + 2 / (arb(1).exp() - 1))**4
    assert trace_bound < arb(100)

    def tail(gap):
        return 50 * (-(a-1)*gap).exp() / (a*gap)

    worst_shift = 6 * arb(2).sqrt() / 100
    assert ball(F(3, 10)).sqrt() - worst_shift > ball(F(1, 5)).sqrt()
    assert tail(ball(F(1, 5))) < arb("1.4e-78")
    assert tail(ball(HALF)) < arb("6e-195")
    print("all nonzero choices in |d-1/2| <= 1/100: s > 1/5, each two-copy exposure < 1.4e-78")

    for j, odd_gap, even_gap, even_multiplicity, limit in (
        (1, F(4, 5), F(3, 10), 4, "2e-117"),
        (2, F(6, 5), F(7, 10), 12, "2e-272"),
    ):
        even_lower = even_multiplicity * (-(a+1)*ball(even_gap)).exp() / (2*(a+1))
        assert tail(ball(odd_gap)) < even_lower
        assert tail(ball(even_gap)) < arb(limit)
        print(f"j=±{j}: -{limit} < W_odd^sp - W_even^sp < 0")

    worst = arb("2e-117")
    assert arb("1e-25") + worst < required
    assert 4*log_ratio - arb("1e-170") - worst > arb(108) > required
    assert 2*log_ratio - arb("1e-12") - 2*worst > arb(54) > required
    a_star = a0[2] + (7*log_ratio - ball(F(4, 3))*required) / two_pi
    even_max = arb("1e-12") + worst
    enclose("common inverse coupling with spectators",
            a_star - ball(F(8, 3))*arb(even_max/2, even_max/2)/two_pi, "38", "39")
    print("endpoint signs preserved; any trivial copy excludes the three-mode half-turn crossing")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--shells", nargs=4,
                        metavar=("J", "Q", "D", "MAX_SQUARED"),
                        help="enumerate one Weyl's tower for a rational phase and finite squared cutoff")
    args = parser.parse_args()
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name

    spectrum = load_certificate(SPECTRUM)
    if args.shells:
        character, charge, phase, ceiling = args.shells
        try:
            j, q, d, cutoff = int(character), int(charge), F(phase), F(ceiling)
        except (ValueError, ZeroDivisionError):
            parser.error("J and Q must be integers; D and MAX_SQUARED must be rational")
        if q not in CHARGES.values() or cutoff < 0:
            parser.error("Q must be one of 1,-4,2,-3,6 and MAX_SQUARED must be nonnegative")
        shells, zeros = one_weyl_shells(spectrum, j % 5, q, d, cutoff)
        print(f"zero chiral pairs per gauge multiplet: {zeros}")
        for energy, multiplicity in shells.items():
            print(f"{energy} {multiplicity}")
        return

    fields = spectrum["source_fields"]()
    assert {name: q for name, q, _ in fields if q} == CHARGES
    fixed = load_certificate(FIXED)
    fixed["main"]()
    ctx.prec, ctx.threads = 192, 1
    check_characters_and_spectra(spectrum)
    check_anomaly(fields)
    check_window(fixed)
    print("Fixed-scale eight-dimensional spectator completion replay passed.")


if __name__ == "__main__":
    main()
