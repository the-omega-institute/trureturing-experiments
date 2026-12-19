#!/usr/bin/env python3
"""Integer certificate for a TV-radius continuation of the pinned R115 policy."""
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

SHOTS = 279
RADIUS_GRID = 10**12
OLD_RADIUS = 49_224_000
RISK_GRID = 10**14
OLD_UPPER = 4_999_993_124_419
THRESHOLD = RISK_GRID // 20
MIN_AT_OLD_RADIUS = 6 * RADIUS_GRID // 125 - OLD_RADIUS
THRESHOLD_COUNT = 8
REPLAY = Path(__file__).resolve().parent
ENDPOINTS = (49_230_159, 49_230_160)


def check_switched_anchor():
    capture_dir = REPLAY / "phase-r115-switched-captures"
    source = REPLAY / "flat-product-phase-switched-policy.cpp"
    capture = capture_dir / "switched.txt"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == (
        "3f2b6bc9ac4c8db896b304ccd1be84ff2d4273a2b528b12eb160bff26c0b9493"
    )
    assert hashlib.sha256(capture.read_bytes()).hexdigest() == (
        "6d7fe2b81024b514ad311b6f4636054cabc0497c829bb72c9fa50b428a2cc35c"
    )
    assert (capture_dir / "switched-build.exit").read_bytes() == b"0\n"
    assert (capture_dir / "switched.exit").read_bytes() == b"0\n"
    row = capture.read_text().splitlines()[-1].split()
    assert row[0] == "joint_tv" and row[-1] == "strict_pass=1"
    assert row[2] == f"raw_tv={OLD_RADIUS}/{RADIUS_GRID}"
    assert row[3] == f"risk=[4999993124140,{OLD_UPPER}]/{RISK_GRID}"


def right_tail(plus, minus, zero):
    """Numerator of P(sum of 279 iid steps > 8), with row denominator RADIUS_GRID."""
    law = [1]
    for _ in range(SHOTS):
        nxt = [0] * (len(law) + 2)
        for index, weight in enumerate(law):
            nxt[index] += minus * weight
            nxt[index + 1] += zero * weight
            nxt[index + 2] += plus * weight
        law = nxt
    assert sum(law) == RADIUS_GRID**SHOTS
    return sum(law[SHOTS + THRESHOLD_COUNT + 1:])


def certificate(endpoint, old_tail):
    increase = endpoint - OLD_RADIUS
    mass = MIN_AT_OLD_RADIUS
    assert 0 < increase < mass
    # These inequalities give {likelihood > alpha} = {net step count > 8}.
    assert SHOTS * increase * (mass + increase) < mass**2
    alpha_num = (mass + increase)**THRESHOLD_COUNT
    alpha_den = mass**THRESHOLD_COUNT
    zero = RADIUS_GRID - 2 * mass
    new_tail = right_tail(mass + increase, mass - increase, zero)
    path_den = RADIUS_GRID**SHOTS
    call_num = alpha_den * new_tail - alpha_num * old_tail
    assert call_num >= 0
    risk_num = alpha_num * OLD_UPPER * path_den + RISK_GRID * call_num
    risk_den = alpha_den * path_den
    upper = (risk_num + risk_den - 1) // risk_den
    return {
        "endpoint_raw_tv": str(Fraction(endpoint, RADIUS_GRID)),
        "endpoint_grid_numerator": endpoint,
        "radius_grid": RADIUS_GRID,
        "delta_raw_tv": str(Fraction(increase, RADIUS_GRID)),
        "alpha": str(Fraction(alpha_num, alpha_den)),
        "count_threshold": THRESHOLD_COUNT,
        "reference_tail_below_base_upper": RISK_GRID * old_tail < OLD_UPPER * path_den,
        "risk_upper_grid_numerator": upper,
        "risk_grid": RISK_GRID,
        "strict_exact_pass": risk_num < THRESHOLD * risk_den,
        "strict_rounded_pass": upper < THRESHOLD,
        "old_path_tail_numerator_sha256": hashlib.sha256(str(old_tail).encode()).hexdigest(),
        "new_path_tail_numerator_sha256": hashlib.sha256(str(new_tail).encode()).hexdigest(),
        "unrounded_risk_grid_num_sha256": hashlib.sha256(str(risk_num).encode()).hexdigest(),
        "unrounded_risk_grid_den_sha256": hashlib.sha256(str(risk_den).encode()).hexdigest(),
    }


def check_rows():
    source = REPLAY / "flat-product-phase-product-converse.py"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == (
        "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397"
    )
    physical = run_path(str(source))
    registry = physical["REGISTRY"]
    settings = physical["EDGE_SETTINGS"]
    minimum = Fraction(1)
    raw_minimum = Fraction(1)
    row_count = projection_count = 0
    for fixture in physical["FIXTURES"]:
        x, y, c, z = fixture
        signs = (x, y, x * c, y * c, c, z)
        state = physical["density"](fixture)
        for setting in product(range(5), repeat=2):
            relevant = [e for e, edge in enumerate(registry) if settings[edge] == setting]
            raw = []
            for alice, bob in product(*(physical["basis"](s) for s in setting)):
                av, ae, sa = alice
                bv, be, sb = bob
                edge = (ae, be)
                label = 0
                if edge in settings and settings[edge] == setting:
                    e = registry.index(edge)
                    label = -(e + 1) * sa * sb * signs[e]
                raw.append((label, physical["born"](state, av, bv)))
            assert len(raw) == 25 and sum(p for _, p in raw) == 1
            raw_minimum = min(raw_minimum, min(p for _, p in raw))
            for live in product((False, True), repeat=len(relevant)):
                kept = {e + 1 for e, enabled in zip(relevant, live) if enabled}
                projected = defaultdict(Fraction)
                for label, p in raw:
                    projected[label if abs(label) in kept else 0] += p
                expected = {0: 1 - Fraction(20, 125) * len(kept)}
                for e in kept:
                    expected[e], expected[-e] = Fraction(14, 125), Fraction(6, 125)
                assert projected == expected
                minimum = min(minimum, min(projected.values()))
                projection_count += 1
            row_count += 1
    assert (row_count, projection_count) == (400, 512)
    assert raw_minimum == Fraction(3, 125)
    assert minimum - Fraction(OLD_RADIUS, RADIUS_GRID) == Fraction(MIN_AT_OLD_RADIUS, RADIUS_GRID)
    return {
        "rows": row_count,
        "projection_cases": projection_count,
        "minimum_nominal_projected_mass": str(minimum),
        "minimum_nominal_raw_mass": str(raw_minimum),
    }


def enumerate_call(new_radius):
    """Evaluate the positive part directly over multinomial counts."""
    a = MIN_AT_OLD_RADIUS
    d = new_radius - OLD_RADIUS
    alpha_num = (a + d)**THRESHOLD_COUNT
    alpha_den = a**THRESHOLD_COUNT
    middle = RADIUS_GRID - 2 * a
    powers = [[base**n for n in range(SHOTS + 1)] for base in (a, a + d, a - d, middle)]
    old, plus, minus, zero = powers
    call = old_tail = new_tail = 0
    for i in range(SHOTS + 1):
        choose_plus = comb(SHOTS, i)
        for j in range(SHOTS - i + 1):
            multiplicity = choose_plus * comb(SHOTS - i, j)
            p = old[i + j]
            q = plus[i] * minus[j]
            difference = alpha_den * q - alpha_num * p
            assert (difference > 0) == (i - j > THRESHOLD_COUNT)
            if difference > 0:
                common = multiplicity * zero[SHOTS - i - j]
                call += common * difference
                old_tail += common * p
                new_tail += common * q
    assert call == alpha_den * new_tail - alpha_num * old_tail
    reference_term = Fraction(alpha_num * OLD_UPPER, alpha_den * RISK_GRID)
    exact_upper = reference_term + Fraction(call, alpha_den * RADIUS_GRID**SHOTS)
    upper = -(-exact_upper.numerator * RISK_GRID // exact_upper.denominator)
    assert (upper < THRESHOLD) == (exact_upper < Fraction(1, 20))
    return {
        "endpoint_grid_numerator": new_radius,
        "risk_upper_grid_numerator": upper,
        "strict_exact_pass": exact_upper < Fraction(1, 20),
        "old_path_tail_numerator_sha256": hashlib.sha256(str(old_tail).encode()).hexdigest(),
        "new_path_tail_numerator_sha256": hashlib.sha256(str(new_tail).encode()).hexdigest(),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_switched_anchor()
    physical = check_rows()
    mass = MIN_AT_OLD_RADIUS
    old_tail = right_tail(mass, mass, RADIUS_GRID - 2 * mass)
    endpoints = [certificate(endpoint, old_tail) for endpoint in ENDPOINTS]
    for result in endpoints:
        independent = enumerate_call(result["endpoint_grid_numerator"])
        assert all(result[key] == value for key, value in independent.items())
    assert [result["risk_upper_grid_numerator"] for result in endpoints] == [
        4_999_999_999_404, 5_000_000_000_521
    ]
    assert [result["strict_exact_pass"] for result in endpoints] == [True, False]
    print(json.dumps({"physical": physical, "continuation": endpoints}, indent=2))
