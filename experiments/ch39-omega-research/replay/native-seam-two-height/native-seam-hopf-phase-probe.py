"""Check the acute phase-probe menu and sharp one-report error radii."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def certify_menu(fibres, menu):
    masks = {sum(1 << i for i in set.intersection(*members.values()))
             for members in fibres.values()}
    chosen = sum(1 << i for i in menu)
    assert all(chosen & mask for mask in masks)
    for addresses in combinations(range(64), len(menu)-1):
        candidate = sum(1 << i for i in addresses)
        assert any(not candidate & mask for mask in masks)


def certify_separation(native, factor, root, fibres, expected):
    dot = native["dot"]
    gaps = set()
    for members in fibres.values():
        for left, right in combinations(members, 2):
            denominator = (dot(left, left)*dot(right, right)).rem(factor)
            overlap = (dot(left, right)**2*denominator.invert(factor)).rem(factor)
            gaps.add((4*(1-overlap)).rem(factor))
    certify_minimum(native, root, gaps, expected)


def certify_minimum(native, root, values, expected):
    assert expected in values
    assert all(native["sign_at"](value-expected, root) == 1 for value in values - {expected})


if __name__ == "__main__":
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    tag = run_path(str(ROOT / "native-seam-hopf-phase-tag.py"))
    t = native["T"]
    factors = [Poly.from_list(co, t, domain=QQ).monic() for co in registry["PHASES"]]
    first, second = (native["real_roots"](factor)[0] for factor in factors)
    a, b = [tag["classify"](native, factors[0], root, i)
            for i, root in enumerate((first, second))]
    pooled = {direction: a[direction] | b[direction] for direction in a}
    known_gap = Poly(4-16*t**2, t, domain=QQ)
    unknown_gap = Poly(16*t-6, t, domain=QQ)
    for fibres in (a, b):
        certify_menu(fibres, (0, 5))
        certify_separation(native, factors[0], first, fibres, known_gap)
    certify_menu(pooled, (0, 12, 20, 24))
    certify_separation(native, factors[0], first, pooled, unknown_gap)
    input_gaps = {sum((x-y)**2 for x, y in zip(left, right, strict=True)).rem(factors[0])
                  for left, right in combinations(pooled, 2)}
    certify_minimum(native, first, input_gaps, unknown_gap)
    print("Known phase: two addresses and next-direction error radius sqrt(1-4*u^2).")
    print("Unknown phase: four addresses and next-direction error radius sqrt(4*u-3/2).")
    print("The sharp radius for registering the input direction is also sqrt(4*u-3/2).")
