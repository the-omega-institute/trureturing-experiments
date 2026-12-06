"""Certify the least phase tag for native one-step Hopf transport."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def reachable(native, root):
    start = native["START"]
    pending = [start]
    seen = {start}
    while pending:
        point = pending.pop()
        guards = set()
        for index, gate in enumerate(native["LETTERS"]):
            target = native["act"](gate, point)
            if native["acute"](native["overlap"](point, target), root):
                guards.add(index)
                if target not in seen:
                    seen.add(target)
                    pending.append(target)
        yield point, guards


def classify(native, factor, root, phase):
    parameter = factor.gens[0]
    multiply, conjugate = native["multiply"], native["conjugate"]
    fibres = defaultdict(dict)
    signed_count = 0
    for point, guards in reachable(native, root):
        signed_count += 1
        coordinates = (a+b*parameter if phase == 0 else a+b+(a-b)*parameter
                       for a, b in zip(*point, strict=True))
        spinor = tuple(Poly(c, parameter, domain=QQ) for c in coordinates)
        scale = next(c for c in spinor if not c.is_zero).invert(factor)
        ray = tuple((c*scale).rem(factor) for c in spinor)
        norm_inverse = native["dot"](spinor, spinor).rem(factor).invert(factor)
        numerator = multiply(multiply(spinor, native["AXIS"]), conjugate(spinor))[1:]
        hopf = tuple((c*norm_inverse).rem(factor) for c in numerator)
        members = fibres[hopf]
        assert ray not in members or members[ray] == guards
        members[ray] = guards
    assert signed_count == 144
    return fibres


def verify_fibres(fibres, expected):
    counts = Counter((len(members), len(set.intersection(*members.values())))
                     for members in fibres.values())
    assert counts == expected, counts
    return max(map(len, fibres.values()))


if __name__ == "__main__":
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    t = native["T"]
    factors = [Poly.from_list(c, t, domain=QQ).monic() for c in registry["PHASES"]]
    for _, right in native["LETTERS"]:
        rotated = native["multiply"](native["multiply"](native["conjugate"](right), native["AXIS"]), right)
        assert rotated in ((0, 0, 4, 0), (0, 0, -4, 0), (0, 0, 0, 4), (0, 0, 0, -4))
    phases = []
    for index, factor in enumerate(factors):
        root, = native["real_roots"](factor)
        fibres = classify(native, factors[0], root, index)
        assert verify_fibres(fibres, {(2, 32): 24, (4, 32): 6}) == 4
        phases.append(fibres)
    first, second = phases
    assert first.keys() == second.keys()
    assert all(first[key].keys().isdisjoint(second[key]) for key in first)
    pooled = {key: first[key] | second[key] for key in first}
    assert verify_fibres(pooled, {(4, 16): 24, (8, 32): 6}) == 8
    print("Known phase: 24 two-ray fibres and 6 four-ray fibres. Every fibre has 32 common acute gates.")
    print("Unknown phase: 24 four-ray fibres and 6 eight-ray fibres. Common acute gate counts are 16 and 32.")
