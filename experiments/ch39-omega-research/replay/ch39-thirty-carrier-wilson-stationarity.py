#!/usr/bin/env python3
"""Verify the signed finite winding window at six numbered zeta zeros."""

from flint import acb, arb, ctx

MAX_WINDING = 2**53
HEIGHT_DENOMINATOR = 2**192
GRID_DENOMINATOR = 2**220
RADIUS_NUMERATOR = GRID_DENOMINATOR >> 72
CARRIERS = range(2, 32)
COSINE_FLOORS = ("0.0195", "0.0315", "0.0635", "0.0123", "0.00246", "0.0390")

# Ordinal, nearest difference-clock lift, exact outer height box and its
# denominator, tight left numerator (right is left + 1), left Hardy sign,
# and the published signed difference-clock bounds in turns.
WITNESSES = (
    (11261467729, 32672857, (64865539072772435363584, 64865539072772435524394), 2**44,
     23144797744435686711892886447599730130273158513515011527094869969658, -1,
     ("2.210681e-9", "2.210682e-9")),
    (17407131733, 49436372, (98146204954838003659757, 98146204954838003820567), 2**44,
     35019736142409697052238998632201332838199129031878366799262235492596, -1,
     ("-2.221625e-9", "-2.221624e-9")),
    (8533062591, 25101755, (49834603375751943190948, 49834603375751943595951), 2**44,
     17781580671239650169755238101466796491527744634307142315232782418318, -1,
     ("6.812833e-9", "6.812835e-9")),
    (9246927185, 27092488, (53786812672752152966864, 53786812672752153371867), 2**44,
     19191776071298298437002988369067299756071489905102537035932761942161, -1,
     ("-6.815135e-9", "-6.815133e-9")),
    (1665780304, 5336817, (38545119420, 38545119421), 64,
     3780494312574752733090861461592239230552766001039208883261967689168, 1,
     ("-9.33795355399e-8", "-9.33795355397e-8")),
    (2852211511, 8877903, (32060292805, 32060292806), 32,
     6288928737689411984777715748894650354889843848222198706541840005265, -1,
     ("9.34152325953e-8", "9.34152325955e-8")),
)


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def hardy_z(height):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag
    theta -= height * arb.pi().log() / 2
    return (acb(0, theta).exp() * acb(arb(1) / 2, height).zeta()).real


def isolate_height(ordinal, outer, denominator, numerator, left_sign):
    outer_low, outer_high = (arb(value) / denominator for value in outer)
    low, high = (arb(value) / HEIGHT_DENOMINATOR for value in (numerator, numerator + 1))
    require(all(x.is_exact() for x in (outer_low, outer_high, low, high)),
            f"exact dyadic endpoints at {ordinal}")
    require(outer_low < low < high < outer_high and high - low == arb(2)**-192,
            f"nested bracket of width 2^-192 at {ordinal}")
    counts = (outer_low.zeta_nzeros(), outer_high.zeta_nzeros())
    require(all(x.is_exact() for x in counts) and counts == (ordinal - 1, ordinal),
            f"full-strip counts at {ordinal}: {counts}")
    require(left_sign * hardy_z(low) > 0 and -left_sign * hardy_z(high) > 0,
            f"strict Hardy sign change at {ordinal}")
    print(f"n={ordinal} N=({ordinal - 1},{ordinal}) Hardy signs=({left_sign:+d},{-left_sign:+d})",
          flush=True)
    return low.union(high)


def floor_sum(count, denominator, slope, offset):
    """Sum floor((slope*i + offset)/denominator) for 0 <= i < count."""
    total = 0
    while True:
        quotient, slope = divmod(slope, denominator)
        total += quotient * (count * (count - 1) // 2)
        quotient, offset = divmod(offset, denominator)
        total += quotient * count
        count, offset = divmod(slope * count + offset, denominator)
        if count == 0:
            return total
        denominator, slope = slope, denominator


def count_hits(size, denominator, slope, offset):
    """Count all (signed winding, integer) pairs in the closed rational window."""
    low, high = slope
    left, right = offset
    return (
        2 * size
        + floor_sum(size, denominator, high, right + high)
        + floor_sum(size, denominator, -low, -left - low)
        + floor_sum(size, denominator, -low, right - low)
        + floor_sum(size, denominator, high, high - left)
    )


def check_floor_sum():
    for denominator in range(1, 8):
        for size in (1, 2, 6):
            for a in range(-8, 9):
                for b in range(-8, 9):
                    expected = sum((a * i + b) // denominator for i in range(size))
                    require(floor_sum(size, denominator, a, b) == expected,
                            f"signed floor sum: {(size, denominator, a, b)}")
                    for slope, offset in (((a, a), (b, b)), ((a - 1, a + 2), (b - 2, b + 1))):
                        bound = ((abs(a) + 2) * size + abs(b) + 2) // denominator + 2
                        expected = 0
                        for winding in range(-size, size + 1):
                            if winding == 0:
                                continue
                            endpoints = [winding * endpoint for endpoint in slope]
                            expected += sum(
                                min(endpoints) + offset[0] <= integer * denominator
                                <= max(endpoints) + offset[1]
                                for integer in range(-bound, bound + 1)
                            )
                        require(count_hits(size, denominator, slope, offset) == expected,
                                f"closed signed window: {(size, denominator, slope, offset)}")

    # Exactly one sign hits at |winding|=4, on each of the two closed edges.
    for offset, short_count in (((-6, -4), 0), ((-4, -2), 2), ((2, 4), 2), ((4, 6), 0)):
        require(count_hits(3, 11, (1, 1), offset) == short_count, "short closed winding window")
        require(count_hits(4, 11, (1, 1), offset) == short_count + 1,
                "included signed terminal winding")
    print("Signed floor_sum matches brute-force lattice points, including closed endpoints.")


def outward_grid(ball):
    scaled = ball * GRID_DENOMINATOR
    return (int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz()))


def check_closed_window(slope, shift, label):
    left, right = outward_grid(shift)
    low, high = slope
    require(MAX_WINDING * (high - low) + right - left < GRID_DENOMINATOR >> 130,
            f"outward enclosure width before adding the closed radius: {label}")
    hits = count_hits(MAX_WINDING, GRID_DENOMINATOR, slope,
                      (left - RADIUS_NUMERATOR, right + RADIUS_NUMERATOR))
    require(hits == 0, f"unexpected integer hits in {label}: {hits}")


def main():
    ctx.prec, ctx.threads = 328, 1
    check_floor_sum()
    pi = arb.pi()
    theta244, theta724, theta804 = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    first_speed = (theta724 - theta244) / (2 * pi)
    difference_speed = (theta804 - theta724) / (2 * pi)
    for witness, cosine_floor in zip(WITNESSES, COSINE_FLOORS, strict=True):
        ordinal, lift, outer, denominator, numerator, left_sign, d_bounds = witness
        height = isolate_height(ordinal, outer, denominator, numerator, left_sign)
        first_clock = first_speed * height
        first_lift = first_clock.floor().unique_fmpz()
        require(first_lift is not None, f"unique first-clock lift at {ordinal}")
        u = first_clock - int(first_lift)
        d = lift - difference_speed * height
        require(arb(d_bounds[0]) < d < arb(d_bounds[1]), f"published signed angle at {ordinal}")
        require(abs(d) < arb("93.49e-9"), f"nearest difference-clock lift at {ordinal}")
        require(all(abs(u - wall) > arb("0.005") for wall in (0, arb(1) / 2, 1)),
                f"stable first clock at {ordinal}")
        slope = outward_grid(d)
        check_closed_window(slope, arb(0), f"integer turn at {ordinal}")
        weakest = arb(1)
        weakest_carrier = None
        for carrier in CARRIERS:
            phi = height * arb(carrier).log()
            cosine = abs(phi.cos())
            require(cosine > arb(cosine_floor) > arb("0.0024"), f"cosine separation at {(ordinal, carrier)}")
            lower = cosine.lower()
            if lower < weakest:
                weakest, weakest_carrier = lower, carrier
            check_closed_window(slope, phi / pi - arb(1) / 2,
                                f"quadrature at {(ordinal, carrier)}")
        print(f"n={ordinal} signed d={d.str(16)}, 0 integer and 0 quadrature hits; "
              f"smallest |cos(phi)| lower endpoint at m={weakest_carrier}: {weakest.str(12)}",
              flush=True)
    print("All 6 integer and 180 quadrature closed windows have zero hits for 1 <= |ell| <= 2^53.")
    print("Every |partial_phi J| > 0.0048 * 2^-72 * |lambda| for nonzero real lambda.")


if __name__ == "__main__":
    main()
