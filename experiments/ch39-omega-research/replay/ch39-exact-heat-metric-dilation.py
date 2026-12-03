"""Replay finite rational and optional full round-S4 shell scale bounds."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, comb, floor
from pathlib import Path
from runpy import run_path


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exp_minus(x):
    """Enclose exp(-x) by alternating Taylor sums and exact squaring."""
    require(x >= 0, "negative exponential argument")
    squarings = 0
    while x > 1:
        x /= 2
        squarings += 1
    term = lower = F(1)
    for k in range(1, 16):
        term *= -x / k
        lower += term
    upper = lower - term * x / 16
    require(0 < lower <= upper, "invalid Taylor enclosure")
    return lower ** (2**squarings), upper ** (2**squarings)


def finite_trace(a, outer):
    action = [F(0), F(0)]
    ward = [F(0), F(0)]
    for t, weight in ((F(1, 2), F(1, 3)), (F(1), F(2, 3))):
        for lam2, multiplicity in outer:
            for q in (0, 1):
                u = t * lam2 / a**2
                for side, bound in enumerate(exp_minus(u + t * q)):
                    contribution = weight * multiplicity * bound
                    action[side] += contribution
                    ward[side] += 2 * u * contribution
    return action, ward


def outward(bounds, denominator):
    return floor(bounds[0] * denominator), ceil(bounds[1] * denominator)


def finite_certificate():
    outer = ((0, 2), (1, 3), (4, 1))
    s1, w1 = finite_trace(F(1), outer)
    s2, w2 = finite_trace(F(2), outer)
    gap = (s2[0] - s1[1], s2[1] - s1[0])
    bounds = {"S(1)": s1, "S(2)": s2, "W(1)": w1, "W(2)": w2,
              "S(2)-S(1)": gap}
    expected = [(496, 497), (710, 711), (341, 342), (241, 242), (213, 214)]
    require([outward(box, 100) for box in bounds.values()] == expected,
            "finite rational cells differ")
    for a in (F(1), F(2)):
        _, kernel_ward = finite_trace(a, ((0, 2),))
        _, aligned_ward = finite_trace(a, ((1, 1),))
        require(kernel_ward == [0, 0] and aligned_ward[0] > 0,
                "kernel or single aligned outer mode sign failed")
    for name, box in bounds.items():
        print(f"finite {name}: {outward(box, 100)} / 100")


SOURCE_HASHES = {
    "ch39-common-shift-higgs-frames.py":
        "6efa2e6006fadf72dd6eb5a0bcb5706899234e5fee82a6c4fc080ae1635a9acf",
    "ch39-arc-relative-determinant.py":
        "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
}


def sphere_tail(first):
    """Bound each omitted outer tail uniformly over 1 <= a <= 2."""
    c_min, c_max = F(1, 256), F(1, 32)
    # For n >= first, all three factors in this ratio bound decrease.
    ratio = (F(first + 2, first - 1) * F(first + 1, first)**2
             / (1 + c_min * (2 * first + 1)))
    require(ratio < F(1, 2), "tail ratio bound failed")
    first_heat = F(8 * comb(first + 1, 3), 2**floor(c_min * first**2))
    heat = 2 * first_heat
    ward = heat * 2 * c_max * first**2
    require(max(heat, ward) * 18 < F(1, 2**100), "uniform product tail too large")
    return heat, ward


def sphere_shell_certificate():
    from flint import arb, ctx

    directory = Path(__file__).resolve().parent
    for name, digest in SOURCE_HASHES.items():
        require(sha256((directory / name).read_bytes()).hexdigest() == digest,
                f"source digest mismatch for {name}")
    shell = run_path(str(directory / "ch39-common-shift-higgs-frames.py"))["shell"]()
    ctx.prec = 192
    last = 192
    tail = sphere_tail(last + 1)

    def ball(value):
        return arb(value.numerator) / value.denominator

    def cell(value, extra=F(0)):
        denominator = 10**6
        low = int((value.lower() * denominator).floor().unique_fmpz())
        high = int(((value + ball(extra)).upper() * denominator).ceil().unique_fmpz())
        require(high - low <= 1, "sphere result wider than one grid cell")
        return low, high

    models = (
        ("B", shell, ((23379726946, 94381959792), (379268483130, 1520545504758))),
        ("B^2", shell * shell, ((3611570034, 14571996317), (58541364299, 234670914759))),
    )
    for name, q, cells in models:
        times = (F(1, 64), F(1, 32))
        heat = [(-ball(t) * q).exp().trace() for t in times]
        require(all(z.imag.contains(0) and z.real > 0 for z in heat),
                "internal trace is not certified positive and real")
        actions = []
        for a, (expected_action, expected_ward) in enumerate(cells, start=1):
            action = arb(0)
            ward = arb(0)
            for t, z in zip(times, heat):
                u = ball(t / a**2)
                for n in range(2, last + 1):
                    term = 8 * comb(n + 1, 3) * z.real * (-u * n**2).exp() / 2
                    action += term
                    ward += 2 * u * n**2 * term
            action_cell = cell(action, 18 * tail[0])
            ward_cell = cell(ward, 18 * tail[1])
            require(action_cell == (expected_action, expected_action + 1)
                    and ward_cell == (expected_ward, expected_ward + 1)
                    and ward_cell[0] > 0, "round-S4 certificate cells differ")
            actions.append(action_cell)
            print(f"S4 {name} a={a}: S {action_cell}, W {ward_cell} / 10^6")
        gap = (actions[1][0] - actions[0][1], actions[1][1] - actions[0][0])
        require(gap[0] > 0, "round-S4 finite gap failed")
        print(f"S4 {name} S(2)-S(1): {gap} / 10^6")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sphere-shell", action="store_true", help="also replay the actual-shell S4 bounds")
    args = parser.parse_args()
    finite_certificate()
    if args.sphere_shell:
        sphere_shell_certificate()
