"""Check robust log-overlap registration of the 30 native input directions."""

from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def reports(reference, directions):
    norm = arb(sum(coordinate**2 for coordinate in reference)).sqrt()
    return tuple(sum(a*b for a, b in zip(reference, direction, strict=True))/norm
                 for direction in directions)


def separates(values, gap):
    return all(abs(a-b)>gap for a, b in combinations(values, 2))


if __name__ == "__main__":
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    tag = run_path(str(ROOT / "native-seam-hopf-phase-tag.py"))
    pilot = run_path(str(ROOT / "native-seam-prime-23-hopf-pilot.py"))
    t = native["T"]
    factor = Poly.from_list(registry["PHASES"][0], t, domain=QQ).monic()
    root, = native["real_roots"](factor)
    _, lower, upper = root
    ctx.prec = 160
    u = arb(str(lower)).union(arb(str(upper)))
    expressions = set(permutations((1, 0, 0))) | set(permutations((-1, 0, 0)))
    for a, b in product((-1, 1), repeat=2):
        expressions.update(permutations((0, a*2*t, b*(2*t**2+t))))
    directions = sorted((tuple(Poly(c, t, domain=QQ) for c in vector) for vector in expressions),
                        key=lambda vector: tuple(str(c.as_expr()) for c in vector))
    assert set(directions) == tag["classify"](native, factor, root, 0).keys()
    directions = [tuple(pilot["evaluate"](c, u) for c in direction) for direction in directions]

    chi = 1-2*arb(-2).exp()
    assert arb(".729") < chi < arb(".730") and chi*chi > arb(".5")
    assert 2*u > arb(".75") and 2*u*u+u > arb(".65")
    for a in (1/arb(3).sqrt(), arb(".730")):
        assert arb(".75")*a+arb(".65")*((1-a*a)/2).sqrt() > arb(".730")

    first = (1, 2, 4)
    one = reports(first, directions)
    assert separates(one, arb(".001"))
    bad, good = [], []
    for index, value in enumerate(one):
        assert value > -chi or value < -chi
        (good if value > -chi else bad).append(index)
    assert len(bad) == 5

    references = [(-2*m-4*n, m, n) for m, n in product(range(-8, 9), repeat=2) if m or n]
    decoded_cases = 0
    for heard in [None, *good]:
        compatible = bad if heard is None else [*bad, heard]
        candidates = [directions[i] for i in compatible]
        for reference in references:
            values = reports(reference, candidates)
            if all(value > arb("-.728") for value in values) and separates(values, arb(".001")):
                decoded_cases += 1
                break
        else:
            raise AssertionError(f"No safe second reference for first candidate {heard}")
    assert decoded_cases == 26

    fixed = (first, (-2, -5, 3), (26, -11, -1))
    assert all(sum(a*b for a, b in zip(left, right, strict=True)) == 0
               for left, right in combinations(fixed, 2))
    assert all(separates(reports(reference, directions), arb(".001")) for reference in fixed)
    print("At error 0.0001 in the signed overlap, two adaptive or three fixed references recover all 30 directions.")
