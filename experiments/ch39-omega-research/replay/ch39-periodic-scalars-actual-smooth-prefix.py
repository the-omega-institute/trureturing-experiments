"""Certify the same-ordinal actual and Riemann–Siegel midpoint angle census."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
ACTUAL = "ch39-periodic-scalars-million-height-prefix.py"
TOLERANCE = "ch39-periodic-scalars-actual-zero-angle-tolerance.py"
ENERGY = "ch39-periodic-scalars-actual-zero-angle-tolerance.md"
FULL_CIRCLE = "ch39-periodic-scalars-full-circle-exclusion.md"
SMOOTH_HITS = (21304, 385187, 1146192, 1270792, 1273101, 1310510, 1568626)
DIGESTS = {
    ACTUAL: "385728d08861742fc63c8239c388ead6b658db802e87aab84709bdff04b7c198",
    TOLERANCE: "3fa2480a1ee66b8faa7aa7dd3c23c34ae7d3538cc60567f4d21e96d88a918c79",
    ENERGY: "ca90411ccbe580917c18ef4cb76d32e10ca7d987c665fe910d157b134d67ac94",
    FULL_CIRCLE: "8a412496d4ee5bce6856d5cbe2667eb99ca064822f783b7c63a8f3f0fd0ec7de",
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def verify_digests(digests):
    for name, expected in digests.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected,
                f"wrong fixed source {name}")


def phase_index(t):
    """The increasing-branch function equal to n at g_n."""
    pi = arb.pi()
    return (acb(arb(1) / 4, t / 2).lgamma().imag - t * pi.log() / 2) / pi + arb(3) / 2


def smooth_count(t):
    if t <= 10:
        return 0
    index = phase_index(t)
    value = index.floor().unique_fmpz()
    require(value is not None and value < index < value + 1,
            f"inconclusive smooth boundary count at {t}")
    return int(value)


def smooth_height(n, denominator, dyadic):
    left, right = 10 * denominator, 1000001 * denominator
    require(phase_index(dyadic(left)) < n < phase_index(dyadic(right)),
            f"missing increasing-branch bracket for {n}")
    while right - left > 1:
        middle = (left + right) // 2
        value = phase_index(dyadic(middle))
        if value < n:
            left = middle
        else:
            require(value > n, f"cannot decide midpoint bisection for {n}")
            right = middle
    return left, right, dyadic(left).union(dyadic(right))


def smooth_census(source, speed, radius):
    # theta'(t) = (Re psi(1/4+it/2)-log pi)/2 is increasing for t>0.
    derivative = (acb(arb(1) / 4, 5).digamma().real - arb.pi().log()) / 2
    require(derivative > 0 and 0 < phase_index(arb(10)) < 1,
            "invalid increasing-branch start")
    prefix, cutoff = source["PREFIX"], arb(source["HEIGHT_LIMIT"])
    require(smooth_count(cutoff) == prefix, "wrong smooth cutoff count")
    denominator, dyadic = source["DENOMINATOR"], source["dyadic"]
    for n in (1, prefix, prefix + 1):
        left, right, height = smooth_height(n, denominator, dyadic)
        if n == prefix:
            require(height < cutoff, "g_N does not lie below cutoff")
        elif n == prefix + 1:
            require(height > cutoff, "g_(N+1) does not lie above cutoff")
        print(f"g_{n} in [{left},{right}]/2^96, t={height.str(26)}")
    print("smooth index at cutoff:", phase_index(cutoff).str(26))

    last = (speed * cutoff + radius).floor().unique_fmpz()
    require(last == 8861 and radius < speed * cutoff - last < 1 - radius,
            "wrong common turn range")
    hits = {}
    for turn in range(int(last) + 1):
        outer_l, inner_l, inner_r, outer_r = source["window"](speed, radius, turn)
        start, stop = smooth_count(outer_l), smooth_count(outer_r)
        require(0 <= start <= stop <= prefix, f"invalid smooth guard counts at {turn}")
        if start != stop:
            require(smooth_count(inner_l) == start and smooth_count(inner_r) == stop,
                    f"smooth boundary ambiguity at {turn}")
        for n in range(start + 1, stop + 1):
            require(n not in hits, f"overlapping smooth cells at {n}")
            hits[n] = turn
    require(tuple(hits) == SMOOTH_HITS, "wrong smooth census")
    print(f"turns 0..{last}, smooth hits {list(hits)}")
    return hits


def clock_state(label, height_cell, speed, first_clock, fraction):
    left, right, height = height_cell
    turn = (speed * height + arb(1) / 2).floor().unique_fmpz()
    require(turn is not None, f"undecided signed representative for {label}")
    d = int(turn) - speed * height
    u = fraction(first_clock * height)
    require(0 < u < 1 and not (u - arb(1) / 2).contains(0),
            f"singular Serre first clock for {label}")
    require(0 < abs(d) < arb(1) / 2, f"ambiguous signed angle for {label}")
    print(f"{label}: t in [{left},{right}]/2^96, j={turn}, "
          f"u={u.str(23)}, d={d.str(23)}")
    return int(turn), d


def compare_guards(turns, source, speed, radius):
    for turn in sorted(turns):
        outer_l, inner_l, inner_r, outer_r = source["window"](speed, radius, turn)
        count = source["count"]
        actual_left, actual_right = count(outer_l), count(outer_r)
        require(count(inner_l) == actual_left and count(inner_r) == actual_right,
                f"actual boundary ambiguity at {turn}")
        smooth_left, smooth_right = smooth_count(outer_l), smooth_count(outer_r)
        require((smooth_count(inner_l), smooth_count(inner_r)) == (smooth_left, smooth_right),
                f"smooth boundary ambiguity at {turn}")
        # Midpoints lie in open intervals of constant counts, so S(t) is
        # evaluated away from strip-count jumps.
        t_l, t_r = (outer_l + inner_l) / 2, (inner_r + outer_r) / 2
        require(outer_l < t_l < inner_l and inner_r < t_r < outer_r,
                f"unguarded S endpoint at {turn}")
        s_l = actual_left - phase_index(t_l) + arb(1) / 2
        s_r = actual_right - phase_index(t_r) + arb(1) / 2
        actual = list(range(actual_left + 1, actual_right + 1))
        smooth = list(range(smooth_left + 1, smooth_right + 1))
        require((actual, smooth) == turns[turn], f"unexpected label block at {turn}")
        print(f"j={turn} A=({actual_left},{actual_right}) B=({smooth_left},{smooth_right}) "
              f"S=({s_l.str(16)}, {s_r.str(16)})")


def model_comparison(model, nearest):
    shifts, scalar_tail, pair_eps = model["fixed_model"]()
    source = run_path(str(HERE / model["WINDING"]))
    mu0, kk, mass = (source[key] for key in ("MATCHING_INPUT", "KK", "MASS"))
    two_pi = 2 * arb.pi()
    initial = tuple(4 * arb.pi() / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    ell = two_pi * (initial[0] - initial[1] + arb(2) / 5 * (initial[1] - initial[2]))
    ell /= arb(44) / 5
    a, c = (kk / (mu0 * ell.exp()))**2, (arb(kk) / mu0)**2
    sigma = (arb(mass) / kk)**2
    exposure = ((a * sigma).expint(1) - (c * sigma).expint(1)) / 2
    common = initial[2] + (7 * ell - 6 * exposure) / two_pi
    branch_error = 8 * scalar_tail / two_pi + arb("1e-7900")
    spreads = []
    bounds = (
        ("2.65704639702006", "2.65704639702008", "1.3597e-16", "1.745e-12"),
        ("2.74133621515554", "2.74133621515555", "3.1190e-16", "4.001e-12"),
    )
    for (label, d), (spread_lo, spread_hi, energy_lo, energy_hi) in zip(
            nearest, bounds, strict=True):
        require(0 < abs(d) < arb(".001"), f"outside low-angle model bound for {label}")
        _, branches = shifts(d)
        a1, a2, a3 = (common + branch + arb(0, branch_error.upper()) for branch in branches)
        require(a2 > a1 > a3 > arb("28.60931"), f"wrong branch order for {label}")
        spread = branches[1] - branches[2] + arb(0, pair_eps.upper())
        require(arb(".001") < arb(spread_lo) < spread < arb(spread_hi),
                f"undecided spread bracket for {label}")
        spreads.append(spread)
        energy_lower, energy_upper = arb(".0081858") * d**2, 105 * d**2
        print(f"{label}: A1={a1.str(24)}, A2={a2.str(24)}, A3={a3.str(24)}, "
              f"spread={spread.str(24)}")
        require(arb(energy_lo) < energy_lower < energy_upper < arb(energy_hi),
                f"undecided relative energy bracket for {label}")
        print(f"{label}: same-connection angle cost / M_KK^4 in ({energy_lo}, {energy_hi})")
    require(spreads[0] < spreads[1], "undecided spread ordering")


def main():
    ctx.prec, ctx.threads = 256, 1
    verify_digests(DIGESTS)
    source = run_path(str(HERE / ACTUAL))
    model = run_path(str(HERE / TOLERANCE))
    verify_digests(model["SOURCES"])
    angles = tuple((1 - arb(k) / 1734).acos() for k in (244, 724, 804))
    first_clock = (angles[1] - angles[0]) / (2 * arb.pi())
    speed = (angles[2] - angles[1]) / (2 * arb.pi())
    radius = arb("2e-6")
    require(first_clock > 0 and speed > 0, "invalid clock speeds")
    smooth = smooth_census(source, speed, radius)
    cutoff = arb(source["HEIGHT_LIMIT"])
    margin = arb(2)**-24
    require(all(source["count"](t) == source["PREFIX"]
                for t in (cutoff - margin, cutoff, cutoff + margin)),
            "incorrect actual prefix endpoint")
    actual = set(source["HITS"])
    require(actual.isdisjoint(smooth), "the angle lists overlap")
    cross = [{}, {}]
    turns = {}
    for n in sorted(actual | smooth.keys()):
        actual_cell = source["height_certificate"](n, model["hardy_z"])
        smooth_cell = smooth_height(n, source["DENOMINATOR"], source["dyadic"])
        for kind, label, cell, members in (
            (0, "gamma", actual_cell, actual),
            (1, "g", smooth_cell, smooth),
        ):
            turn, d = clock_state(f"{label}_{n}", cell, speed, first_clock,
                                  model["fraction_on_circle"])
            if n in members:
                require(arb("1e-7") < abs(d) < radius, f"wrong selected angle for {label}_{n}")
                turns.setdefault(turn, ([], []))[kind].append(n)
                cross[kind][n] = d
                if kind == 1:
                    require(turn == smooth[n], f"wrong smooth turn at {n}")
            else:
                require(abs(d) > radius, f"unexpected cross-hit for {label}_{n}")
    compare_guards(turns, source, speed, radius)
    nearest = []
    for label, distances, winner in zip(("gamma", "g"), cross, (151487, 21304), strict=True):
        d = distances[winner]
        require(all(abs(d) < abs(other) for n, other in distances.items() if n != winner),
                f"wrong nearest ordinal in {label}")
        nearest.append((f"{label}_{winner}", d))
    require(abs(nearest[0][1]) < abs(nearest[1][1]), "wrong actual/smooth angle ordering")
    model_comparison(model, nearest)
    print("both finite prefixes: no stable ordinal with spread <= .001, by full-circle exclusion")


if __name__ == "__main__":
    main()
