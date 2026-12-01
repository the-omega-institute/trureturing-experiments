"""Replay exact lattice, Chern-class and flat-character calculations."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


REPLAY = Path(__file__).resolve().parent
ALGEBRA = "ch39-three-family-cartan-native-metric-discriminant.py"
RANK_THREE = "ch39-native-nonabelian-instanton-three-modes.py"
SOURCES = {
    ALGEBRA: "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    RANK_THREE: "36e9600ba13260732acac975469804a00a563e448d27370b227a5cc809e76490",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-rank-five-dynamical-wilson-boson.md":
        "e5ba9a11ae20d82ea2179fc6005ebe4b8ca47d98dba0123e49bfd53c1c063bc0",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
}


def check_native_metric(algebra):
    identity = algebra["IDENTITY"]
    metric = tuple(tuple(entry - Fraction(1, 5) for entry in row) for row in identity)
    determinant = algebra["determinant"](metric)
    assert determinant == Fraction(1, 5)
    assert not algebra["is_rational_square"](determinant)
    star_numerator = algebra["rational_star"](metric)
    assert all(entry.denominator == 1 for row in star_numerator for entry in row)
    assert algebra["multiply"](star_numerator, star_numerator) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    )
    reflection = (1, 0, 2, 3)
    assert algebra["parity"](reflection) == -1
    assert tuple(tuple(metric[i][j] for j in reflection) for i in reflection) == metric

    direction = (0, 0, 1, -1)
    dual = algebra["apply"](metric, direction)
    assert dual == direction
    pullback = tuple(tuple(a * b for b in dual) for a in direction)
    assert algebra["multiply"](pullback, pullback) == tuple(
        tuple(2 * entry for entry in row) for row in pullback
    )
    u = (1, 0, 0, 0, 0, 0)
    assert algebra["apply"](algebra["skew"](u), direction) == (0,) * 4
    covector_pullback = algebra["transpose"](pullback)
    assert algebra["apply"](algebra["exterior_square"](covector_pullback), u) == (0,) * 6
    print("Native metric: det=1/5, integral S with S^2=5I, orientation-reversing isometry.")
    print("Short-line P has P^2=2P and P*u=0.")


def check_rank_five_and_nahm(algebra):
    rank, complex_ch2 = 5, -3
    assert gcd(rank, abs(complex_ch2)) == 1
    assert -2 * rank * complex_ch2 == 30
    assert complex_ch2 != -1  # r v(L) - [pt] would force c1(L)=0 and ch2=-1.
    physical_ch2 = -complex_ch2
    physical_c2 = -physical_ch2
    assert (physical_ch2, physical_c2) == (3, -3)

    # Convert dx1 dz1 ... dx4 dz4 to dx1 ... dx4 dz1 ... dz4.
    poincare_order = (0, 4, 1, 5, 2, 6, 3, 7)
    poincare_top_sign = algebra["parity"](poincare_order)
    assert poincare_top_sign == 1
    assert (physical_ch2, poincare_top_sign * rank) == (3, 5)
    print("Rank five: primitive v=(5,0,-3), v^2=30. Physical (ch2,c2)=(3,-3).")
    print("Nahm in physical orientation: (rank,ch2)=(5,3) -> (3,5).")


def check_spectators():
    charges = (1, -4, 2, -3, 6, 0)
    floor = Fraction(1, 6)
    vanishing_conditions = 0
    for spin in product((0, Fraction(1, 2)), repeat=4):
        for phase in (Fraction(1, 3), Fraction(-1, 3)):
            # A twist along dx3-dx4 leaves the first component unchanged.
            first = (spin[0] + phase) % 1
            assert min(first, 1 - first) >= floor
            for charge in charges[:-1]:
                # Full character torus: construct a twist cancelling this line only.
                holonomy = tuple(-value / charge for value in (spin[0] + phase, *spin[1:]))
                spectator = (phase, 0, 0, 0)
                combined = tuple(s + charge * x + p for s, x, p in zip(spin, holonomy, spectator))
                assert all(value % 1 == 0 for value in combined)
                assert (combined[0] - 2 * phase) % 1 != 0
                vanishing_conditions += 1
    assert vanishing_conditions == 160
    print("Spectators +/-dx1/3: first-component distance >=1/6 on the short-line subtorus.")
    print("Full twist torus: 160 explicit single-line cancellations across spins, charges and lines.")


def check_square_metric_example(algebra):
    metric = ((2, 1, 0, 0), (1, 2, 0, 0), (0, 0, 2, 1), (0, 0, 1, 2))
    assert algebra["determinant"](metric) == 9
    star_numerator = algebra["rational_star"](metric)
    fluxes = ((0, 1, 0, 0, -1, 0), (0, 0, 1, 1, 1, 0), (0, -1, -1, -1, 0, 0))
    assert all(sum(column) == 0 for column in zip(*fluxes))
    for flux in fluxes:
        assert tuple(3 * value for value in algebra["apply"](star_numerator, flux)) == flux
        assert algebra["index"](flux) == 1
    print("Square-determinant comparison: det=9, integral SD line indices (1,1,1,0,0).")


def main():
    for name, digest in SOURCES.items():
        if sha256((REPLAY / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Replay source differs from recorded bytes: {name}")
    algebra = run_path(str(REPLAY / ALGEBRA))
    check_native_metric(algebra)
    check_rank_five_and_nahm(algebra)
    run_path(str(REPLAY / RANK_THREE))["main"]()
    check_spectators()
    check_square_metric_example(algebra)
    print("All exact checks passed. The report gives the analytic existence and spectral proofs.")


if __name__ == "__main__":
    main()
