#!/usr/bin/env python3
"""Certify the finite-precision dimension bounds for the full 609 routing trace."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SOURCE = Path(__file__).with_name("ch39-finite-routed-wilson-trace.py")
SOURCE_SHA256 = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
MARKS, SENDERS, RECEIVERS = 609, 21, 29
N = SENDERS * MARKS


def ball(text):
    exact = Fraction(text)
    return arb(exact.numerator) / exact.denominator


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check_reading(label, value, lower, upper):
    require(ball(lower) < value < ball(upper), f"{label} outside ({lower}, {upper}): {value}")
    print(f"{label} in ({lower}, {upper})")


def check_strict_lower(label, value, lower):
    require(value > ball(lower), f"{label} failed strict lower bound {lower}: {value}")
    print(f"{label} > {lower} (Arb {value.str(22)})")


def main():
    ctx.prec, ctx.threads = 160, 1
    require(sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA256, "pinned finite trace SHA-256")
    source = run_path(str(SOURCE))
    require((source["SENDERS"], source["RECEIVERS"]) == (SENDERS, RECEIVERS), "routing dimensions")
    require(N == 12789 and source["LAMBDA"] == Fraction("5e-8"), "marked normalization and tilt scale")
    trace = source["trace"]

    angle = ball("6.899e-9")
    lam = ball("5e-8")
    x = 2 * (arb.pi() * angle).sin() / lam
    y = x / 2
    half_tilt_angle = (lam * y / 2).asin() / arb.pi()
    check_reading("x", x, "0.8669539086846392742100646", "0.8669539086846392742100648")
    check_reading("y", y, "0.4334769543423196371050322", "0.4334769543423196371050324")
    check_reading("t(y), nanocycles", 10**9 * half_tilt_angle,
                  "3.4494999999999997974472249", "3.4494999999999997974472250")
    log_x, response_x, _ = trace(MARKS, x)
    log_y, response_y, _ = trace(MARKS, y)
    check_reading("L(x)", log_x, "0.1953715098792954264638099", "0.1953715098792954264638101")
    check_reading("L(y)", log_y, "0.0597046086723629677543926", "0.0597046086723629677543928")
    check_reading("R(x)", response_x, "0.3999544770513636218742966", "0.3999544770513636218742968")
    check_reading("R(y)", response_y, "0.2248746905998215834756782", "0.2248746905998215834756784")

    log_ten = arb(10).log()
    epsilon = ball("0.001")
    response_change = response_x - response_y
    two_forces = N * y * (response_change - 2 * epsilon) / log_ten
    two_logs = N * (log_x - 2 * log_y - 3 * epsilon) / log_ten
    one_log_and_force = N * (x * response_x - log_x - (x + 1) * epsilon) / log_ten
    error_19 = (response_change - arb(19).log() / (N * y)) / 2
    check_strict_lower("log10 D, two forces", two_forces, "416.70936")
    check_strict_lower("19-state maximum force error", error_19, "0.08727432")
    check_strict_lower("log10 D, two log traces", two_logs, "405.24659")
    check_strict_lower("log10 D, log trace and force at x", one_log_and_force, "830.37190")


if __name__ == "__main__":
    main()
