"""Replay the single-chart density bounds from the pinned triple JSON stdout."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
import sys


COMMIT = "6389f53789bf6c134d7a56dc4dbccfd5ea3fc121"
STDOUT_SHA256 = "e48353c1e300541270462a705028eb766a06d01622158e0482e55cab70d99991"
SCALE = 10**12


def load_interval(ticks):
    lo, hi = ticks
    assert type(lo) is int and type(hi) is int and lo <= hi
    return Fraction(lo, SCALE), Fraction(hi, SCALE)


def encode(interval):
    lo, hi = interval
    return [floor(lo * SCALE), ceil(hi * SCALE)]


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def subtract(left, right):
    return left[0] - right[1], left[1] - right[0]


def multiply(left, right):
    products = [x * y for x in left for y in right]
    return min(products), max(products)


def divide(left, right):
    lo, hi = right
    assert lo * hi > 0
    return multiply(left, (1 / hi, 1 / lo))


def det2(row_a, row_b):
    a, b = row_a
    c, d = row_b
    return subtract(multiply(a, d), multiply(b, c))


def det3(row_a, row_b, row_c):
    a, b, c = row_a
    d, e, f = row_b
    g, h, i = row_c
    return add(
        subtract(multiply(a, det2((e, f), (h, i))),
                 multiply(b, det2((d, f), (g, i)))),
        multiply(c, det2((d, e), (g, h))),
    )


def replay(raw):
    digest = sha256(raw).hexdigest()
    if digest != STDOUT_SHA256:
        raise ValueError(f"Pinned triple stdout SHA-256 mismatch: {digest}")
    record = json.loads(raw)
    assert record["format"] == "ch39-two-target-full-gauge-triple-reference-domain/v1"
    assert record["certified"] is True
    assert record["targets"] == [99596, 4194321]
    assert record["fixed_actual_reference"] == 132
    assert record["fixed_strength"] == "0.77845"

    # Columns are w, L, t, u, v. Rows 2–4 are F, G, first minus second.
    jacobian = record["jacobian_e12"]
    f, g, mismatch = [[load_interval(entry) for entry in row] for row in jacobian[2:]]
    gauge_wt = det2((f[0], f[2]), (g[0], g[2]))
    gauge_wL = det2(f[:2], g[:2])
    second_dL_dt = divide(subtract((0, 0), gauge_wt), gauge_wL)
    assert gauge_wt[1] < 0 and gauge_wL[1] < 0 and second_dL_dt[1] < 0

    bounds = record["third_residual_when_w_L_match"]
    preconditioned = load_interval(bounds["det_d_second_gauge_and_third_residuals_d_t_u_v_e12"])
    direct = det3(f[2:], g[2:], mismatch[2:])
    assert preconditioned[1] < 0 and direct[1] < 0
    assert direct[0] <= preconditioned[0] <= preconditioned[1] <= direct[1]

    # The output uses second minus the fixed first coupling, reversing the sign.
    output_det = divide(subtract((0, 0), preconditioned), gauge_wt)
    coefficient = divide((4, 4), subtract((0, 0), output_det))
    assert output_det[1] < 0
    assert Fraction("111.84") < coefficient[0] <= coefficient[1] < Fraction("172.16")

    return {
        "certificate_commit": COMMIT,
        "certificate_stdout_sha256": digest,
        "gauge_det_w_t_e12": encode(gauge_wt),
        "gauge_det_w_L_e12": encode(gauge_wL),
        "second_root_dL_dt_from_minors_e12": encode(second_dL_dt),
        "mismatch_det_t_u_v_preconditioned_e12": encode(preconditioned),
        "mismatch_det_t_u_v_direct_e12": encode(direct),
        "output_det_w_inverse_alpha_e12": encode(output_det),
        "single_original_turn_chart_coefficient_e12": encode(coefficient),
        "one_doubled_turn_chart_or_four_original_charts_coefficient_e12": encode(
            multiply((4, 4), coefficient)),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("certificate", nargs="?", type=Path,
                        help="Original JSON stdout file. Reads stdin when omitted.")
    path = parser.parse_args().certificate
    raw = path.read_bytes() if path is not None else sys.stdin.buffer.read()
    try:
        result = replay(raw)
    except ValueError as error:
        parser.exit(1, f"{error}\n")
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
