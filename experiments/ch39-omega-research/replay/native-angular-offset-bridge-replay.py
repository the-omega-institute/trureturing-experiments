"""Exclude native comparison legs at a nonangular chord and angular offset."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Poly, expand, eye, simplify


SCAN = run_path(str(Path(__file__).with_name("native-angular-bridge-address-scan.py")))
N, G, X, Y = (SCAN[key] for key in ("N", "G", "X", "Y"))
FIELD = SCAN["FIELD"]
TETRAHEDRAL = SCAN["CERT"]["tetrahedral_actions"]
I = eye(3)


def affine(e):
    return Poly(e.subs(Y, 1), X, domain=FIELD)


def common_factor(equations):
    common = Poly(0, X, domain=FIELD)
    for equation in equations:
        common = common.gcd(affine(equation))
    assert not common.is_zero
    return common.sqf_part()


def check():
    counts = Counter()
    for (_, first), (_, last), native in product(SCAN["gate_rotations"](), SCAN["gate_rotations"](),
                                                TETRAHEDRAL()):
        endpoint = last * first
        if N.T * (endpoint - I) == N.T * 0:
            continue
        plane = (N.T * (first + native - I - endpoint)).nullspace()
        if len(plane) == 3:
            assert N.T * (first - I) == N.T * 0 or N.T * (endpoint - first) == N.T * 0
            counts["automatic offset implies angular chord"] += 1
            continue

        seed = X * plane[0] + Y * plane[1]
        a, c = (first - I) * seed, (endpoint - first) * seed
        chord = a + c
        aa, cc = a.dot(G * a), c.dot(G * c)
        right = expand(a.dot(G * c))
        lengths = aa - cc
        pencil = (first - native) * seed * chord.dot(G * chord) - lengths * chord
        equations = [right, *(expand(e) for e in pencil)]

        common = common_factor(equations)
        forbidden = [aa, cc, lengths, sum(chord)]
        exceptional = Poly(1, X, domain=FIELD)
        for e in forbidden:
            exceptional *= affine(e)
        assert exceptional.rem(common).is_zero
        infinity = {X: 1, Y: 0}
        if all(expand(e.subs(infinity)) == 0 for e in equations):
            assert any(expand(e.subs(infinity)) == 0 for e in forbidden)
        counts["proper offset plane"] += 1
        counts["identically right on proper plane"] += right == 0
    assert counts == {"automatic offset implies angular chord": 72, "proper offset plane": 504,
                      "identically right on proper plane": 72}
    print(dict(counts))


def check_double_angular():
    gates = dict(SCAN["gate_rotations"]())
    candidates = {}
    for (first_address, first), (last_address, last) in product(gates.items(), repeat=2):
        endpoint = last * first
        chord_height = N.T * (endpoint - I)
        if chord_height == N.T * 0:
            continue
        space = chord_height.col_join(N.T * (first - I)).nullspace()
        seed = X * space[0]
        if len(space) == 2:
            seed += Y * space[1]
        a, c = (first - I) * seed, (endpoint - first) * seed
        chord = a + c
        aa, cc = a.dot(G * a), c.dot(G * c)
        for native in TETRAHEDRAL():
            pencil = (first - native) * seed * chord.dot(G * chord) - (aa - cc) * chord
            equations = [expand(a.dot(G * c)), *(expand(e) for e in pencil)]
            parameters = []
            if len(space) == 2:
                parameters.extend((root, 1) for root in common_factor(equations).all_roots(radicals=True)
                                  if root.is_real)
            if all(e.subs({X: 1, Y: 0}) == 0 for e in equations):
                parameters.append((1, 0))
            for x, y in parameters:
                substitution = {X: x, Y: y}
                if all(simplify(e.subs(substitution)) != 0 for e in (aa, cc, aa - cc)):
                    key = first_address, last_address
                    assert key not in candidates
                    candidates[key] = native, seed.subs(substitution).applyfunc(simplify)

    groups = SCAN["address_classes"]([(h, k, None, None, None) for h, k in candidates])
    assert len(candidates) == 24 and sorted(map(len, groups)) == [6, 6, 6, 6]
    for group in groups:
        h, k = min(group)
        native, seed = candidates[h, k]
        for slot, action in (("first", native), ("last", gates[k] * gates[h] * native.T)):
            outer, middle = SCAN["length_residual"](gates[h], gates[k], slot, action, seed)
            for sign in (1, -1):
                lo, hi = SCAN["CERT"]["enclose"](sign * outer + middle)
                lo = Fraction(lo * 1000 // 1, 1000)
                hi = Fraction(-((-hi * 1000) // 1), 1000)
                assert lo * hi > 0
                print(h, k, slot, sign, lo, hi)


if __name__ == "__main__":
    check()
    check_double_angular()
