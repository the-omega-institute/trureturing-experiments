#!/usr/bin/env python3
"""Certify the d-stationarity test for two interference phases at six zeta zeros."""

from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PRIME_REPLAY = "ch39-two-clocks-prime-phases.py"
PRIME_REPLAY_DIGEST = "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab"
LOWER, UPPER = "4.2566196", "33.888472"
RADIUS = "93.49e-9"
MIN_ANGLE = ("9.2702e-9", "7.3806e-8")
PRIME_CANDIDATE = 8533062591


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def clock_inputs(prime, first_speed, difference_speed):
    outer, inner = (prime["load_source"](*record) for record in prime["SOURCES"])
    hardy_sign = outer["hardy_sign"]
    rows = [
        (branch, n, k, tuple(arb(v) / inner["DYADIC_DENOMINATOR"] for v in numerators), bounds)
        for branch, _, n, k, numerators, bounds, _ in inner["WITNESSES"]
    ]
    rows.extend(("outer", n, k, tuple(map(arb, endpoints)), bounds)
                for n, k, endpoints, _, bounds, _ in outer["ZEROS"])
    for branch, n, k, count_box, bounds in rows:
        phase_box = prime["outer_phase_box"](k, bounds)
        left, right = phase_box
        prime["zero_height"](n, count_box, phase_box, hardy_sign)
        sign_left = hardy_sign(left)
        for _ in range(24):
            midpoint = (left + right) / 2
            require(midpoint.is_exact(), f"dyadic midpoint for {n}")
            if hardy_sign(midpoint) == sign_left:
                left = midpoint
            else:
                right = midpoint
        gamma = left.union(right)
        lifted_first_clock = first_speed * gamma
        lift = lifted_first_clock.floor().unique_fmpz()
        require(lift is not None, f"unique first-clock lift for {n}")
        u = lifted_first_clock - int(lift)
        d = k - difference_speed * gamma
        require(arb(bounds[0]) < d < arb(bounds[1]), f"published signed angle box for {n}")
        require((d > 0 or d < 0) and abs(d) < arb(RADIUS), f"curvature radius and nearest lift for {n}")
        require(all(abs(u - wall) > arb(".005") for wall in (0, arb(1)/2, 1)),
                f"stable first clock for {n}")
        yield branch, n, k, gamma, u, d


def decimal_bounds(ball, places):
    scale = 10**places
    scaled = ball * scale
    lo = int(scaled.lower().floor().unique_fmpz()) - 1
    hi = int(scaled.upper().ceil().unique_fmpz()) + 1
    require(arb(lo) / scale < ball < arb(hi) / scale, "strict displayed interval")
    return Decimal(lo).scaleb(-places), Decimal(hi).scaleb(-places)


def strict_interval(ball, places):
    lo, hi = decimal_bounds(ball, places)
    return f"({lo:f}, {hi:f})"


def slope_gap(required, lower, upper):
    if required < lower:
        return lower - required, 1
    if required > upper:
        return required - upper, -1
    require(lower < required < upper, "decisive comparison to both curvature bounds")
    return None, 0


def check_minimum_bounds(pi, coupling, lower, upper):
    # 8c908aef: the same winding-shell estimate at radius 4e-5.
    # Its near-shell term scales as radius squared and the far-shell bound is fixed.
    radius = arb("4e-5")
    cutoff = arb(10**6)
    near = (6 * radius**2 * 40518 * 8 * (20 * (1 + cutoff.log()) + 10 * arb(3).zeta())
            / (arb(5).sqrt() * pi**4))
    far = (arb(3) / (2 * arb(5).sqrt() * pi**6) * 2214 * 32
           * (10 / cutoff**2 + arb(5) / (2 * cutoff**4)))
    require(lower - near - far > 4, "strict convexity on the larger radius")
    force = 2 * pi * coupling
    require(arb("0.0081858") * radius > force, "positive free-phase energy outside the larger radius")
    require(lower * arb(RADIUS) > force, "unique minimum lies inside the certified small radius")
    angle_lo, angle_hi = map(arb, MIN_ANGLE)
    require(force * (pi * arb(RADIUS)).cos() / upper > angle_lo,
            "strict lower bound for minimizing angle")
    require(force / lower < angle_hi, "strict upper bound for minimizing angle")
    print(f"Free phase, fixed background: {MIN_ANGLE[0]} < |d_min| < {MIN_ANGLE[1]}", flush=True)
    return angle_lo, angle_hi


def main():
    ctx.prec, ctx.threads = 192, 1
    path = HERE / PRIME_REPLAY
    require(sha256(path.read_bytes()).hexdigest() == PRIME_REPLAY_DIGEST, "prime replay digest")
    prime = run_path(str(path))
    pi = arb.pi()
    tau = 2 * pi
    lower, upper = arb(LOWER), arb(UPPER)
    coupling = arb(10**9) / (2 * 10**16)
    theta244, theta724, theta804 = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    first_speed = (theta724 - theta244) / tau
    difference_speed = (theta804 - theta724) / tau
    print(f"Clock speeds: {strict_interval(first_speed, 19)}, {strict_interval(difference_speed, 19)}")
    angle_lo, angle_hi = check_minimum_bounds(pi, coupling, lower, upper)
    for branch, n, k, gamma, u, d in clock_inputs(prime, first_speed, difference_speed):
        require(abs(d) < angle_lo or abs(d) > angle_hi,
                f"no independently adjusted phase can give joint stationarity for {n}")
        prime_angle = gamma * arb(2).log()
        native_required = -tau * coupling * (tau * (u + d)).sin() / d
        prime_required = -tau * coupling * (prime_angle + tau * d).sin() / d
        native_gap, native_sign = slope_gap(native_required, lower, upper)
        prime_gap, prime_sign = slope_gap(prime_required, lower, upper)
        require(native_sign != 0, f"native d stationarity excluded for {n}")
        require((prime_sign == 0) == (n == PRIME_CANDIDATE), f"prime d slope comparison for {n}")
        print(f"{branch} {n}: k={k}, gamma={gamma.str(34)}, "
              f"u={strict_interval(u, 12)}, 1e9*d={strict_interval(10**9*d, 9)}")
        print(f"  required: native={strict_interval(native_required, 6)}, "
              f"prime={strict_interval(prime_required, 6)}")
        for label, gap, sign in (("native", native_gap, native_sign), ("prime", prime_gap, prime_sign)):
            if gap is not None:
                derivative_sign = sign if d > 0 else -sign
                gap_floor, _ = decimal_bounds(10**12 * abs(d) * gap, 2)
                print(f"  {label}: sgn(partial_d)={derivative_sign:+d}, "
                      f"1e12*|partial_d| > {gap_floor:f}")
        if n == PRIME_CANDIDATE:
            # The prime phase is an independent angle in turns, with no extra potential.
            prime_derivative = 2 * tau * coupling * (pi * d).sin() * (prime_angle + pi * d).cos()
            require(prime_derivative > arb("1.29e-14"), "prime-phase derivative at the sole candidate")
            print(f"  1e14*partial_prime = {strict_interval(10**14*prime_derivative, 5)}", flush=True)


if __name__ == "__main__":
    main()
