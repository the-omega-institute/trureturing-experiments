#!/usr/bin/env python3
"""Replay the coordinate-subgroup word temperatures and their gauge-flow tests."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

from flint import ctx


HERE = Path(__file__).resolve().parent
SOURCES = {
    "shell": ("ch39-nineteen-lattice-shells.py",
              "0e86125c3515d7faddb093857bd0dde465ef10fe619dd322b8da97fb3cce3b93"),
    "count": ("ch39-berend-c3-count-temperature.py",
              "082bf88d7fef600d180f05bd26885f43b5091070227da59d0083f0d642b10cdb"),
    "cap": ("ch39-berend-c3-minimum-count-temperature.py",
            "b3cf60e08a2dc09adcc491967b941ee57e8e9b8ae8e5982a5d6aca87adeedfce"),
    "fixed": ("ch39-c3-neutral-magnetic-radion.py",
              "9b8aad24dff3e5f433faea710f7df4cd1f422f9655debe5d90055d1c6de03702"),
}
IDENTITY = (0, 1, 2)
SWAP = (1, 0, 2)
CYCLE = (1, 2, 0)
CYCLE_SQUARED = (2, 0, 1)
GROUPS = {
    "1": (IDENTITY,),
    "C2": (IDENTITY, SWAP),
    "C3": (IDENTITY, CYCLE, CYCLE_SQUARED),
    "S3": tuple(permutations(range(3))),
}
EXPECTED = {
    "1": (19, (191, 171), (191, 171)),
    "C2": (11, (67, 55), (103, 83)),
    "C3": (7, (29, 21), (65, 57)),
    "S3": (5, (16, 10), (40, 26)),
}
COLD = F("1.297582")
PASS = F(29, 21)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load(key):
    name, digest = SOURCES[key]
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"published source digest: {name}")
    return run_path(str(path))


def move(point, perm):
    return tuple(point[i] for i in perm)


def parity(dimension, trace):
    require(dimension > trace and (dimension - trace) % 2 == 0, "positive parity dimensions")
    return (dimension + trace) // 2, (dimension - trace) // 2


def diagonal_counts(fixed, group, j):
    dimension, remainder = divmod(sum(fixed[g] ** (2 * j) for g in group), len(group))
    require(remainder == 0, "integral diagonal dimension")
    trace, remainder = divmod(
        sum(fixed[move(g, g)] ** j for g in group), len(group)
    )
    require(remainder == 0, "integral reversal trace")
    return dimension, trace


def pair_orbits(sites, group):
    return {
        frozenset((move(first, g), move(second, g)) for g in group)
        for first, second in product(sites, repeat=2)
    }


def check_c3_basis(sites, diagonal):
    cycles = sorted({tuple(sorted({move(site, g) for g in GROUPS["C3"]})) for site in sites})
    singleton, = (orbit for orbit in cycles if len(orbit) == 1)
    fixed, = singleton
    moving = [tuple(move(orbit[0], g) for g in GROUPS["C3"])
              for orbit in cycles if len(orbit) == 3]
    basis = {frozenset({(fixed, fixed)})}
    for orbit in moving:
        basis.add(frozenset((fixed, site) for site in orbit))
        basis.add(frozenset((site, fixed) for site in orbit))

    reversal = {}
    for a, b in product(range(len(moving)), repeat=2):
        for offset in range(3):
            orbit = frozenset((moving[a][i], moving[b][(i + offset) % 3]) for i in range(3))
            basis.add(orbit)
            reversal[a, b, offset] = b, a, (-offset) % 3
            require(frozenset((y, x) for x, y in orbit) ==
                    frozenset((moving[b][i], moving[a][(i - offset) % 3]) for i in range(3)),
                    "reversal of the integer orbit sums")
    require(basis == diagonal and len(basis) == 121, "complete diagonal C3 integer basis")
    fixed_offsets = sum(index == reverse for index, reverse in reversal.items())
    require(len(moving) == 6 and len(reversal) == 108 and fixed_offsets == 6,
            "six cycles, 36 offset triples and six fixed offset orbits")
    # On the sum-zero part of an offset triple, remove the trace of
    # its constant direction from the fixed-offset count.
    fixed_triples = sum(a == b for a, b in product(range(len(moving)), repeat=2))
    require(parity(2 * len(moving)**2, fixed_offsets - fixed_triples) == (36, 36),
            "extra reversal dimensions")
    print("diagonal C3: 121 orbit sums, character multiplicities 7,6,6,"
          " extra cross-character spaces 36+36, extra reversal dimensions 36+36")


def enumerate_grammar():
    sites = set(load("shell")["shell"](867))
    require(len(sites) == 19, "nineteen shell sites")
    fixed = {perm: sum(move(site, perm) == site for site in sites) for perm in GROUPS["S3"]}
    for perm, count in fixed.items():
        require({move(site, perm) for site in sites} == sites, "coordinate action on the shell")
        expected = 19 if perm == IDENTITY else 3 if move(perm, perm) == IDENTITY else 1
        require(count == expected, "coordinate fixed sites")

    cases = []
    for group_name, group in GROUPS.items():
        site_orbits = {frozenset(move(site, perm) for perm in group) for site in sites}
        b = len(site_orbits)
        require(b == F(sum(fixed[g] for g in group), len(group)), "letter orbit count")
        diagonal = pair_orbits(sites, group)
        diagonal_trace = sum(frozenset((y, x) for x, y in orbit) == orbit for orbit in diagonal)
        require((len(diagonal), diagonal_trace) == diagonal_counts(fixed, group, 1),
                "direct two-letter orbit and reversal check")
        if group_name == "C3":
            check_c3_basis(sites, diagonal)

        independent = parity(b**2 + 1, b + 1)
        diagonal_with_empty = parity(len(diagonal) + 1, diagonal_trace + 1)
        require((b, independent, diagonal_with_empty) == EXPECTED[group_name], "m=1 table")
        for projection, (r, s) in (("independent", independent), ("diagonal", diagonal_with_empty)):
            for empty, one_letter in product((False, True), repeat=2):
                even = r - 1 + int(empty) + b * one_letter
                cases.append((group_name, projection, empty, one_letter, even, s))
                print(f"m=1 {group_name} {projection} empty={int(empty)}"
                      f" length1={int(one_letter)} r={even} s={s} T={F(even, s)}")

    # The independent trace fraction is a weighted mean of b^(-j).
    # Once j=2 is included, adding longer lengths decreases the mean.
    require(min(row[0] for row in EXPECTED.values()) == 5, "independent alphabet floor")
    independent_maxima = [
        max(F(*parity(b**2 + b**4 + 1 + b * one_letter,
                      b + b**2 + 1 + b * one_letter)) for b, _, _ in EXPECTED.values())
        for one_letter in (False, True)
    ]
    require(independent_maxima == [F(11, 10), F(173, 155)], "sharp independent m>=2 maxima")

    # At j>=2 the diagonal trace over dimension is no larger than 6/361.
    # The entire short part contributes trace at most 1+19+19.
    require(max(map(len, GROUPS.values())) == 6 and max(fixed.values()) == 19,
            "diagonal group and fixed-point bound")
    for short_trace in (20, 39):
        trace_fraction = F(6, 19**2) + F(6 * short_trace, 19**4)
        require((1 + trace_fraction) / (1 - trace_fraction) < F(26, 25),
                "diagonal m>=2 uniform bound")
    require(max(*independent_maxima, F(26, 25)) < COLD, "all long-word cases are cold")
    print("all m>=2: independent T<=11/10 (with length 1: 173/155), diagonal T<26/25")
    return cases


def check_flow(cases):
    prior, cap, fixed = (load(key) for key in ("count", "cap", "fixed"))
    require(prior["COLD"] == COLD and prior["TOP"] == cap["TOP"] == fixed["TOP"],
            "original temperature cutoff and top band")
    upper28 = set(cap["ratios"](28))
    require(len(upper28) == 483 and PASS not in upper28, "published cap-28 population")
    temperatures = {F(r, s) for _, _, _, _, r, s in cases}
    standard = [case for case in cases if not case[3]]
    require([case[:4] for case in cases if F(*case[-2:]) == PASS]
            == [("C3", "independent", True, False)], "unique passing word grammar")
    require({F(*case[-2:]) for case in standard if F(*case[-2:]) > COLD and
             F(*case[-2:]) != PASS} == {F(4, 3), F(3, 2), F(20, 13), F(8, 5)},
            "complete list of non-cold standard controls")
    require(all(F(s, r) < 1 for _, _, _, _, r, s in cases), "reversed roles are cold")

    ctx.prec, ctx.threads = 160, 1
    shell, low = prior["sources"]()
    angle_box = prior["angle_model"](shell)
    flow = prior["make_flow"](low)
    for temperature in sorted(temperatures - {PASS}):
        if temperature <= COLD:
            print(f"T={temperature} cold: published full-window spread > .0035", flush=True)
            continue
        angles = angle_box(temperature)
        cut = cap["integrate"](flow, angles, cap["TOP"])
        require(cut is not None, f"T={temperature}: strict all-top all-scale cut")
        time, positive, margin = cut
        lower, _ = cap["outward"](margin, 9)
        require(margin > cap["ball"](lower) > cap["ball"](cap["TOL"]),
                f"T={temperature}: outward spread floor")
        print(f"T={temperature} angle_nano={angles} x_cut={time} positive={positive}"
              f" spread>{lower} in_cap28={temperature in upper28}", flush=True)

    ctx.prec = 192
    c5 = fixed["load"]("ch39-c5-wall-angle-all-scale.py")
    require(c5["TOP"] == fixed["TOP"] and c5["DOMAIN"][0] <= fixed["ANGLE"][0]
            < fixed["ANGLE"][1] <= c5["DOMAIN"][1] and fixed["TIME"] == F("26.65036"),
            "positive certificate domains")
    lo, hi = angle_box(PASS)
    require(fixed["ANGLE"][0] <= lo < hi <= fixed["ANGLE"][1], "T=29/21 angle enclosure")
    fixed_flow = c5["make_flow"]()
    require(fixed_flow.kk == fixed["M0"] and {field[-1] for field in fixed_flow.fields}
            == {0, fixed["MASS"]}, "positive certificate mass scales")
    mid = sum(fixed["TOP"]) / 2
    spread = max(fixed["fixed_time_flow"](fixed_flow, band)[0]
                 for band in ((fixed["TOP"][0], mid), (mid, fixed["TOP"][1])))
    require(spread < fixed["ball"](".000385307"), "T=29/21 fixed-scale pass for all top inputs")
    print(f"T={PASS} x={fixed['TIME']} enclosure={spread.str(14)} spread<.000385307")


if __name__ == "__main__":
    check_flow(enumerate_grammar())
