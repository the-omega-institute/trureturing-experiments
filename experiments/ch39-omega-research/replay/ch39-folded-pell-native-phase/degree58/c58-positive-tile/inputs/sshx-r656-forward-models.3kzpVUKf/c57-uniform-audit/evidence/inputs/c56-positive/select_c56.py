"""Portable interval-name selector for the positive degree-56 witness."""

from fractions import Fraction as Q
from itertools import count, product
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "inputs/r652"))
import derive_c55 as trace

Native, I2 = trace.r623_audit.Native, trace.r623_audit.I2
log_interval = trace.r623_audit.log_interval
Interval = runpy.run_path(str(trace.MODEL / "inputs/interval.py"))["Interval"]
ATTACHMENT = bytes([0, 10, 0, 0, 0] + [8] * 52 + [1, 37])
PHASE_JET = tuple(map(Q, json.loads(
    (HERE / "inputs/r653/exact-c56.json").read_bytes()
)["frontier"]["Y28_low_to_high"]))


def polynomial(coefficients, eta):
    value = Interval(0)
    for coefficient in reversed(coefficients):
        value = value * eta + Interval(coefficient)
    return value


def log_bounds(value, terms):
    if value < 1:
        lower, upper = log_bounds(1 / value, terms)
        return -upper, -lower
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    if value < 1 << exponent:
        exponent -= 1
    lower, upper = log_interval(value / (1 << exponent), terms)
    if exponent:
        log2_lower, log2_upper = log_interval(Q(2), terms)
        lower += exponent * log2_lower
        upper += exponent * log2_upper
    return lower, upper


def round_out(value, grid):
    lower = (grid * value.lower) // 1
    upper = -((-grid * value.upper) // 1)
    return Interval(Q(lower, grid), Q(upper, grid))


def phase_enclosure(rows, eta, bits):
    """Enclose the phase by rounding outward after each physical row."""
    one, two, half = map(Interval, (1, 2, Q(1, 2)))
    state = tuple(map(Interval, (1, 0, Q(4, 5), Q(3, 5), 0)))
    keep = one - eta
    grid = 1 << bits
    for row in rows:
        p, q, u, v, t = state
        if row == "2":
            v, t = keep * v, keep * t
        else:
            sign = Interval(1 if row == "0" else -1)
            sheet = half * eta * (p - q)
            axis = half * eta * (v - sign * t)
            p, q = p - sheet, q + sheet
            u, v, t = keep * u, v - axis, t + sign * axis
        plus = p * p + half * (u * u + v * v)
        minus = q * q + half * t * t
        norm = plus + minus
        if norm.lower <= 0:
            return None
        state = tuple(round_out(value / norm, grid)
                      for value in (plus, minus, two * p * u, two * p * v, two * q * t))
    _, _, u, v, _ = state
    if min(u.lower, v.lower) <= 0:
        return None
    ratio = v / u
    return Interval(log_bounds(ratio.lower, bits)[0], log_bounds(ratio.upper, bits)[1])


def select(enclose_eta, native, phase_jet=PHASE_JET):
    """Return a native word given nested positive-defect enclosures.

    enclose_eta(bits) returns rational endpoints at width at most 2**-bits.
    This is a finite search within the proved sufficiently-small regime.
    """
    for bits in count(16, 16):
        lower, upper = enclose_eta(bits)
        if 0 < lower <= upper < 1 and Q(153, 5) * upper / lower < Q(92, 3):
            break
    maximum_length = Q(153, 5) // lower
    unit = lower**29
    best = None
    for size in range(maximum_length - len(ATTACHMENT) + 1):
        for prefix in product(range(64), repeat=size):
            if native.trace(prefix)[0] != I2:
                continue
            word = bytes(prefix) + ATTACHMENT
            end, rows = native.trace(word)
            assert end in native.positive
            for precision in count(bits, 16):
                eta = Interval(*enclose_eta(precision))
                phase = phase_enclosure(rows, eta, precision)
                if phase is not None:
                    deficit = polynomial(phase_jet, eta) - phase
                    if deficit.upper - deficit.lower <= unit / 2:
                        break
            if deficit.lower >= unit / 2 and (best is None or deficit.upper < best[0]):
                best = deficit.upper, word
    if best is None:
        raise ValueError("No qualifying word at the supplied defect")
    return best[1]
