"""Exclude a native comparison leg when the strong plane is meridional."""

from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Poly, expand, eye


HERE = Path(__file__).parent
OFFSET = run_path(str(HERE / "native-angular-offset-bridge-replay.py"))
AUTOMATIC = run_path(str(HERE / "native-automatic-angular-bridge-replay.py"))
SCAN = OFFSET["SCAN"]
N, G, X, Y = (OFFSET[key] for key in ("N", "G", "X", "Y"))


def check_nonautomatic():
    count = 0
    for (_, first), (_, last), native in product(SCAN["gate_rotations"](), SCAN["gate_rotations"](),
                                                OFFSET["TETRAHEDRAL"]()):
        endpoint = last * first
        plane = (N.T * (endpoint - eye(3))).nullspace()
        if len(plane) != 2:
            continue
        seed = X * plane[0] + Y * plane[1]
        a, c = first * seed - seed, endpoint * seed - first * seed
        chord = a + c
        aa, cc = a.dot(G * a), c.dot(G * c)
        pencil = (first - native) * seed * chord.dot(G * chord) - (aa - cc) * chord
        equations = [expand(a.dot(G * c)), expand(N.dot(a.cross(c))), *(expand(e) for e in pencil)]
        common = OFFSET["common_factor"](equations)
        forbidden = (aa, cc, aa - cc)
        degeneracy = Poly(1, X, domain=OFFSET["FIELD"])
        for condition in forbidden:
            degeneracy *= OFFSET["affine"](condition)
        assert degeneracy.rem(common).is_zero
        infinity = {X: 1, Y: 0}
        if all(e.subs(infinity) == 0 for e in equations):
            assert any(expand(e.subs(infinity)) == 0 for e in forbidden)
        count += 1
    assert count == 576
    print("Nonautomatic triples excluded:", count)


def check_automatic():
    negative = AUTOMATIC["cubic_root"]()
    ratio = AUTOMATIC["RATIO"]
    parameters = {2: negative, 7: -negative, 10: ratio, 11: -ratio}
    first, endpoint = AUTOMATIC["H"], AUTOMATIC["P"]
    for index, (seed, _) in AUTOMATIC["leading_candidates"]().items():
        v = tuple(AUTOMATIC["point"](coordinate, parameters[index]) for coordinate in seed)
        x, e = AUTOMATIC["act"](first, v), AUTOMATIC["act"](endpoint, v)
        a, c = AUTOMATIC["sub"](x, v), AUTOMATIC["sub"](e, x)
        meridional = sum(AUTOMATIC["cross"](a, c))
        assert meridional.lo * meridional.hi > 0
        print("Automatic representative kernel has nonzero meridional area:", index)


if __name__ == "__main__":
    check_nonautomatic()
    check_automatic()
