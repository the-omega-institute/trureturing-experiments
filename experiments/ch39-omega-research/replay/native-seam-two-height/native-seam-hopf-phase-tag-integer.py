"""An eight-ray fibre distinguished by one common chiral integer word."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


if __name__ == "__main__":
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    phase_tag = run_path(str(ROOT / "native-seam-hopf-phase-tag.py"))
    t = native["T"]
    rational_seeds = ((3, 8), (5, 11))
    factors = [Poly(t-QQ(n, d), t, domain=QQ) for n, d in rational_seeds]
    roots = [native["real_roots"](factor)[0] for factor in factors]
    first, second = [phase_tag["classify"](native, factors[0], root, phase)
                     for phase, root in enumerate(roots)]
    key = tuple(Poly(c, t, domain=QQ) for c in native["AXIS"][1:])
    assert len(first[key]) == len(second[key]) == 4
    assert first[key].keys().isdisjoint(second[key])
    intersection = set.intersection(*first[key].values(), *second[key].values())
    assert len(intersection) == 32
    address = min(intersection)
    left, right = native["LETTERS"][address]
    multiply, conjugate, dot = (native[name] for name in ("multiply", "conjugate", "dot"))

    def hopf(point):
        numerator = multiply(multiply(point, native["AXIS"]), conjugate(point))[1:]
        return tuple(Fraction(a, dot(point, point)) for a in numerator)

    def rule_left(point):
        return tuple(Fraction(5*a, 6) for a in multiply(left, point))

    def rule_right(point):
        return tuple(Fraction(a, 10) for a in multiply(point, conjugate(right)))

    def enabled(values):
        return all(value.denominator == 1 for value in values)

    outputs = set()
    for (n, d), root in zip(rational_seeds, roots, strict=True):
        payloads = set()
        for vertex, guards in phase_tag["reachable"](native, root):
            payload = tuple(a*d+b*n for a, b in zip(*vertex, strict=True))
            if next(a for a in payload if a) < 0 or hopf(payload) != (1, 0, 0):
                continue
            assert address in guards
            first_state = tuple(3*a for a in payload)
            left_result = rule_left(first_state)
            assert enabled(left_result) and not enabled(rule_right(first_state))
            mid_state = tuple(int(a) for a in left_result)
            right_result = rule_right(mid_state)
            assert enabled(right_result) and not enabled(rule_left(mid_state))
            final_state = tuple(int(a) for a in right_result)
            assert not enabled(rule_left(final_state)) and not enabled(rule_right(final_state))
            middle = tuple(Fraction(a, 5) for a in mid_state)
            assert all(a.denominator == 1 for a in middle)
            assert dot(payload, payload) == dot(middle, middle) == dot(final_state, final_state)
            assert 2*dot(payload, middle) == dot(payload, payload)
            assert 2*dot(middle, final_state) == dot(payload, payload)
            outputs.add(hopf(final_state))
            payloads.add(payload)
        assert len(payloads) == 4
        print(f"Seed slope {n}/{d}: {sorted(payloads)}")
    assert len(outputs) == 8
    print(f"All eight have H_i=i. Common address {address} gives eight distinct final directions.")
