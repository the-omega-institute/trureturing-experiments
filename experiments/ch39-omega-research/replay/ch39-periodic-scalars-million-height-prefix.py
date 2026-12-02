"""Certify the nearest difference-clock values through height 10**6."""

import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
TOLERANCE = "ch39-periodic-scalars-actual-zero-angle-tolerance.py"
HEIGHT_LIMIT = 10**6
DENOMINATOR = 2**96
PREFIX = 1747146
RADII = ("1e-7", "5e-7", "1e-6", "2e-6")
HITS = (151487, 275144, 10993, 701454, 1478793, 1479643)
TOLERANCE_DIGEST = "3fa2480a1ee66b8faa7aa7dd3c23c34ae7d3538cc60567f4d21e96d88a918c79"


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


@cache
def count(height):
    # The cache holds only exact dyadic inputs and certified integer outputs.
    require(height.is_exact(), "strip count requires an exact height")
    result = height.zeta_nzeros().unique_fmpz()
    require(result is not None, f"inconclusive strip count at {height}")
    return int(result)


def grid_bound(value, upper):
    scaled = value * DENOMINATOR
    bound = scaled.upper().ceil() if upper else scaled.lower().floor()
    tick = bound.unique_fmpz()
    require(tick is not None, "cannot construct a dyadic bound")
    return int(tick)


def dyadic(tick):
    return arb(tick) / DENOMINATOR


def window(slope, radius, turn):
    left = (turn - radius) / slope
    right = (turn + radius) / slope
    require(right > 0 and left < HEIGHT_LIMIT, f"empty cell at turn {turn}")
    # Extra ticks give strict guards even at exact dyadic endpoints.
    outer_left = dyadic(max(0, grid_bound(left, False) - 1))
    outer_right = dyadic(min(HEIGHT_LIMIT * DENOMINATOR, grid_bound(right, True) + 1))
    require((outer_left == 0 or outer_left < left)
            and (outer_right == HEIGHT_LIMIT or right < outer_right),
            f"non-strict outer guards at turn {turn}")
    inner_left = dyadic(max(0, grid_bound(left, True) + 1))
    inner_right = dyadic(min(HEIGHT_LIMIT * DENOMINATOR, grid_bound(right, False) - 1))
    require(outer_left <= inner_left < inner_right <= outer_right
            and (left < inner_left or inner_left == 0)
            and (inner_right < right or inner_right == HEIGHT_LIMIT),
            f"invalid inner guards at turn {turn}")
    return outer_left, inner_left, inner_right, outer_right


def height_certificate(ordinal, hardy_z):
    zero = acb.zeta_zero(ordinal)
    require(zero.real == arb(1) / 2, f"critical line location for {ordinal}")
    tick = grid_bound(zero.imag, False) - 1
    last = grid_bound(zero.imag, True) + 1
    left, right = dyadic(tick), dyadic(last)
    require(left < zero.imag < right, f"zero outside dyadic guards for {ordinal}")
    counts = count(left), count(right)
    require(counts == (ordinal - 1, ordinal), f"incorrect strip counts for {ordinal}")
    require(hardy_z(left) * hardy_z(right) < 0, f"no independent sign change for {ordinal}")
    return tick, last, left.union(right)


def census(slope, hardy_z, count_only):
    radius = arb(RADII[-1])
    top = (slope * HEIGHT_LIMIT + radius).floor().unique_fmpz()
    require(top is not None and top == 8861, "cannot certify the last cell")
    require(0 < radius < arb(1) / 2
            and radius < slope * HEIGHT_LIMIT - int(top) < 1 - radius,
            "cutoff must lie strictly between the last cell and the next")
    require(count(arb(0)) == count(arb(1) / 2) == 0, "lower endpoint counts")
    cutoff = arb(HEIGHT_LIMIT)
    margin = arb(2)**-24
    require(count(cutoff - margin) == count(cutoff) == count(cutoff + margin) == PREFIX,
            "cutoff strip counts or endpoint exclusion")
    methods = Counter()
    findings = []
    for turn in range(int(top) + 1):
        left, inner_left, inner_right, right = window(slope, radius, turn)
        if not count_only and not hardy_z(left.union(right)).contains(0):
            methods["Hardy Z"] += 1
            continue
        lo, hi = count(left), count(right)
        require(lo <= hi, f"decreasing counts at turn {turn}")
        methods["strip count"] += 1
        if lo == hi:
            continue
        require(count(inner_left) == lo and count(inner_right) == hi,
                f"nonempty guard margin at turn {turn}")
        for ordinal in range(lo + 1, hi + 1):
            tick, last, height = height_certificate(ordinal, hardy_z)
            require(inner_left < height < inner_right, f"height outside cell for {ordinal}")
            phase = turn - slope * height
            require(0 < abs(phase) < radius, f"ambiguous clock distance for {ordinal}")
            findings.append((ordinal, turn, tick, last, height, phase))

    findings.sort(key=lambda row: abs(row[-1]).mid())
    require(all(abs(a[-1]) < abs(b[-1]) for a, b in zip(findings, findings[1:])),
            "inconclusive angle order")
    require(tuple(row[0] for row in findings) == HITS, "wrong ordered hit list")
    print(f"N({HEIGHT_LIMIT})={PREFIX}. Turns 0..{top}. Methods {dict(methods)}.")
    for value, size in zip(RADII, (0, 1, 2, 6), strict=True):
        radius = arb(value)
        require(all(abs(row[-1]) < radius or abs(row[-1]) > radius for row in findings),
                f"hit interval overlaps radius {value}")
        members = [row[0] for row in findings if abs(row[-1]) < radius]
        require(members == list(HITS[:size]), f"wrong nested census for radius {value}")
        print(f"|d| <= {value}: {members}")
    for ordinal, turn, tick, last, _, phase in findings:
        print(f"n={ordinal} turn={turn} height=[{tick},{last}]/2^96 "
              f"strip=({ordinal - 1},{ordinal}) d={phase.str(24)}")
    return findings


def model_verification(model, d, earlier_d):
    shifts, scalar_tail, pair_eps = model["fixed_model"]()

    # Only the doublet loss needs a numerical endpoint for this lower bound.
    losses, _ = shifts(arb(RADII[0]))
    local_floor = (arb(4) / 3 * losses[-1] - arb(3) / 2 * arb(4).log()) / (2 * arb.pi())
    require(local_floor - pair_eps > arb("2.4995"), "uniform low-angle spread bound")
    print(f"1e-7 <= |d| <= .001: Delta > 2.4995 (lower bound {local_floor.str(20)})")

    # Use the color branch at zero to enclose the common value. The original
    # matching equalities then apply this baseline to all three branches.
    source = run_path(str(HERE / model["WINDING"]))
    mu0, kk, mass = (source[key] for key in ("MATCHING_INPUT", "KK", "MASS"))
    two_pi = 2 * arb.pi()
    initial = tuple(4 * arb.pi() / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    ell = two_pi * (initial[0] - initial[1] + arb(2) / 5 * (initial[1] - initial[2]))
    ell /= arb(44) / 5
    a, c = (kk / (mu0 * ell.exp()))**2, (arb(kk) / mu0)**2
    sigma = (arb(mass) / kk)**2
    exposure = ((a * sigma).expint(1) - (c * sigma).expint(1)) / 2
    baseline = initial[2] + (7 * ell - 6 * exposure) / two_pi
    # The matching equalities absorb the unshifted H tail with coefficient at
    # most 4/3. All shifted scalar tails subtract at most 8 times scalar_tail.
    branch_error = 8 * scalar_tail / two_pi + arb("1e-7900")
    _, branches = shifts(d)
    actual = tuple(baseline + branch + arb(0, branch_error.upper()) for branch in branches)
    branch_bounds = (("32.84586410313007", "32.84586410313008"),
                     ("33.01805167803418", "33.01805167803419"),
                     ("30.36100528101411", "30.36100528101412"))
    require(all(arb(lo) < value < arb(hi)
                for value, (lo, hi) in zip(actual, branch_bounds, strict=True)),
            "inverse coupling brackets")
    require(actual[1] > actual[0] > actual[2] > arb("28.60931"), "wrong branch order")
    spread = branches[1] - branches[2] + arb(0, pair_eps.upper())
    require(arb("2.65704639702006") < spread < arb("2.65704639702008"), "spread bracket")
    _, earlier = shifts(earlier_d)
    earlier_gap = earlier[1] - earlier[2] + arb(0, pair_eps.upper())
    require(arb("3.73873528226") < earlier_gap < arb("3.73873528228"),
            "ordinal 237 pair bracket")
    print("A1 A2 A3:", ", ".join(value.str(24) for value in actual))
    print("Delta:", spread.str(24), "ordinal 237 A2-A3:", earlier_gap.str(22))
    energy_lower = arb("0.0081858")
    require(energy_lower * d*d > arb("1.3597e-16") and 105 * d*d < arb("1.745e-12"),
            "relative angle energy bracket")
    require(energy_lower * earlier_d**2 > arb("3.88e-12"), "ordinal 237 energy lower bound")
    print("relative angle energy in (1.3597e-16, 1.745e-12); "
          "ordinal 237 relative angle energy > 3.88e-12")


def theta_verification(model, u):
    theta, serre = (model["theta_namespace"](model[name]) for name in ("THETA", "SERRE"))
    x, y, steps, fixed = theta["marked_geometry"](serre)
    direction = tuple(a + b for a, b in zip(steps[0], steps[1], strict=True))
    require(direction == (1, 1, 0, 0) and fixed == (4, 3, 2, 1), "wrong marking")
    tail = theta["theta_tail"](1)
    require(0 < tail < arb("3.09e-43"), "invalid theta remainder")
    moduli = []
    for j in range(5):
        translated = tuple(u * value - arb(j * entry) / 5
                           for value, entry in zip(direction, fixed, strict=True))
        value = theta["normalized_theta"](x, y, translated, 1, (1, 1), (1, 0), tail)
        moduli.append(abs(value))
    print("theta moduli:", ", ".join(value.str(24) for value in moduli))
    require(all(modulus > arb(".079") for modulus in moduli), "theta separation")
    require(all(moduli[0] < modulus for modulus in moduli[1:]), "wrong minimum theta modulus")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count-only", action="store_true",
                        help="use strip counts on every closed window, independently of RH")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 256, 1
    angles = [(1 - arb(distance) / 1734).acos() for distance in (244, 724, 804)]
    slope = (angles[2] - angles[1]) / (2 * arb.pi())
    first_clock = (angles[1] - angles[0]) / (2 * arb.pi())
    require(slope > 0 and first_clock > 0, "invalid clock slopes")
    require(sha256((HERE / TOLERANCE).read_bytes()).hexdigest() == TOLERANCE_DIGEST,
            "wrong fixed-model source")
    model = run_path(str(HERE / TOLERANCE))
    for name, digest in model["SOURCES"].items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest,
                f"wrong SHA-256 for {name}")
    print(f"s={slope.str(30)} first clock={first_clock.str(30)}")
    findings = census(slope, model["hardy_z"], args.count_only)
    for ordinal, _, _, _, height, phase in findings:
        u = model["fraction_on_circle"](height * first_clock)
        require(0 < u < 1 and not (u - arb(1) / 2).contains(0),
                f"unstable first clock for {ordinal}")
        print(f"n={ordinal} u={u.str(24)} |d|={abs(phase).str(24)}")
    height, d = findings[0][-2:]
    u = model["fraction_on_circle"](height * first_clock)
    near_integer = model["fraction_on_circle"](findings[0][1] * first_clock / slope)
    require(u > arb(".9") and near_integer > arb(".9")
            and (u - near_integer + first_clock / slope * d).contains(0),
            "wrong lift from the zero-difference cell center")
    print("first clock at the zero-difference cell center:", near_integer.str(24))
    theta_verification(model, u)
    _, _, earlier_height = height_certificate(237, model["hardy_z"])
    earlier_d = 4 - slope * earlier_height
    require(0 < earlier_d < arb(".001"), "wrong difference-clock turn for ordinal 237")
    model_verification(model, d, earlier_d)


if __name__ == "__main__":
    main()
