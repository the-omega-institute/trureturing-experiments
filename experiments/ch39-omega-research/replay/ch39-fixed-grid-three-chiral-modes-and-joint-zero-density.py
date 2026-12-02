#!/usr/bin/env python3
"""Replay the exact Haar measures and isolate both actual zero angle boxes."""

from fractions import Fraction

from flint import acb, arb, ctx


ETA = Fraction(1, 50)
ANGLE_LO = Fraction("93.34e-9")
ANGLE_HI = Fraction("93.49e-9")
STABLE_INTERVALS = ((ETA, Fraction(1, 2) - ETA), (Fraction(1, 2) + ETA, 1 - ETA))
ANGLE_INTERVALS = ((-ANGLE_HI, -ANGLE_LO), (ANGLE_LO, ANGLE_HI))
TOP_SPREAD_CAPS = tuple(map(Fraction, ("0.000463", "0.000193", "0.000465")))
FLAVOR_ERROR_CAPS = tuple(map(Fraction, ("0.000885", "0.000000157", "0.000541")))
HEIGHT_DENOMINATOR = 2**52

# Ordinal, dyadic height left numerator, nearest difference-clock integer,
# expected left Hardy sign, and strict rational u and signed d enclosures.
ZEROS = (
    (1665780304, 2712371647795049461408960, 5336817, 1,
     ("0.97213736899854510", "0.97213736899854511"),
     ("-9.33795355399e-8", "-9.33795355397e-8"), "0.0278"),
    (2852211511, 4512085085374660267600152, 8877903, -1,
     ("0.66082244122865152", "0.66082244122865153"),
     ("9.34152325953e-8", "9.34152325955e-8"), "0.1608"),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def measure(intervals):
    (left, right), (next_left, next_right) = intervals
    require(left < right < next_left < next_right, "disjoint closed intervals")
    return (right - left) + (next_right - next_left)


def check_density():
    stable_measure = measure(STABLE_INTERVALS)
    angle_measure = measure(ANGLE_INTERVALS)
    covered = stable_measure * angle_measure
    omitted = (1 - stable_measure) * angle_measure
    require(stable_measure == 1 - 4*ETA == Fraction(23, 25), "stable measure")
    require(angle_measure == Fraction("3e-10"), "two signed angle bands")
    require(covered == Fraction("2.76e-10"), "joint measure")
    require(omitted == Fraction("2.4e-11"), "measure omitted by the cutoff")
    require(ANGLE_HI < Fraction("9.35e-8") < Fraction("1e-7"), "angle domain")
    require(max(TOP_SPREAD_CAPS) == Fraction("0.000465"), "full-top cap")
    require(max(FLAVOR_ERROR_CAPS) < Fraction(1, 1000), "flavor tolerance")
    print(f"|U_eta|={stable_measure}, |I|={angle_measure}, "
          f"joint={covered}, omitted={omitted}", flush=True)


def hardy_sign(height):
    quarter = arb(1)/4
    theta = acb(quarter, height/2).lgamma().imag - height*arb.pi().log()/2
    value = (acb(0, theta).exp() * acb(2*quarter, height).zeta()).real
    require(value > 0 or value < 0, f"undecidable Hardy sign at {height}")
    return 1 if value > 0 else -1


def ball(value):
    return arb(value.numerator)/value.denominator


def encloses(bounds, value):
    lower, upper = bounds
    return ball(lower) < value < ball(upper)


def check_zeros():
    two_pi = 2*arb.pi()
    theta244, theta724, theta804 = ((1 - arb(s)/1734).acos() for s in (244, 724, 804))
    first_clock = (theta724 - theta244)/two_pi
    difference_clock = (theta804 - theta724)/two_pi
    absolute_angles = []
    for ordinal, numerator, k, left_sign, u_text, d_text, stability_text in ZEROS:
        left, right = (arb(n)/HEIGHT_DENOMINATOR for n in (numerator, numerator + 1))
        require(left.is_exact() and right.is_exact(), f"exact height endpoints at {ordinal}")
        require((left.zeta_nzeros(), right.zeta_nzeros()) == (ordinal - 1, ordinal),
                f"whole-strip ordinal count at {ordinal}")
        require((hardy_sign(left), hardy_sign(right)) == (left_sign, -left_sign),
                f"Hardy sign change at {ordinal}")
        for _ in range(16):
            midpoint = (left + right)/2
            require(midpoint.is_exact(), f"exact bisection midpoint at {ordinal}")
            if hardy_sign(midpoint) == left_sign:
                left = midpoint
            else:
                right = midpoint
        height = left.union(right)
        phase = first_clock*height
        lift = phase.floor().unique_fmpz()
        require(lift is not None, f"unique first-clock lift at {ordinal}")
        first = phase - int(lift)
        difference = k - difference_clock*height
        require(abs(difference) < arb(1)/2, f"nearest difference-clock integer at {ordinal}")

        u_bounds = tuple(map(Fraction, u_text))
        d_bounds = tuple(map(Fraction, d_text))
        stability = Fraction(stability_text)
        require(encloses(u_bounds, first), f"first-clock box at {ordinal}")
        require(encloses(d_bounds, difference), f"signed difference-clock box at {ordinal}")
        stable_left, stable_right = u_bounds
        require(stable_right - stable_left > 0 and stability > ETA
                and any(lo < stable_left < stable_right < hi for lo, hi in STABLE_INTERVALS)
                and all(stable_right < wall - stability or wall + stability < stable_left
                        for wall in (0, Fraction(1, 2), 1)), f"stable margin at {ordinal}")
        require(any(lo < d_bounds[0] < d_bounds[1] < hi for lo, hi in ANGLE_INTERVALS),
                f"strict signed angle membership at {ordinal}")
        absolute_angles.append(sorted(map(abs, d_bounds)))
        print(f"n={ordinal}: count=({ordinal - 1}, {ordinal}), "
              f"Hardy signs=({left_sign:+d}, {-left_sign:+d}), k={k}")
        print(f"  u in ({u_text[0]}, {u_text[1]}), d in ({d_text[0]}, {d_text[1]}), "
              f"stable distance>{stability_text}")

    require(absolute_angles[0][1] < absolute_angles[1][0], "strict scalar angle order")
    require(all(0 < q*lo < q*hi < Fraction(1, 2)
                for q in (1, 4, 2, 3, 6) for lo, hi in absolute_angles),
            "all five charge angles lie in the open half-turn")
    print("all five folded scalar charge angles: second ordinal > first ordinal")


def main():
    ctx.prec, ctx.threads = 192, 1
    check_density()
    check_zeros()


if __name__ == "__main__":
    main()
