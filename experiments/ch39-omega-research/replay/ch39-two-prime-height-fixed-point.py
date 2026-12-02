"""Scan both signs of the two-prime Wilson window and exclude low-error zeta heights."""

import json

import numpy as np
from flint import acb, arb, ctx

ctx.prec = 240
PI = arb.pi()
HEIGHT = 10**10
K_MAX = 88612072
CHUNK = 2**20
MODULUS = 2**64
D_MIN = arb("6.790266e-9")
D_MAX = arb("6.790273e-9")
D_CENTER = (D_MIN + D_MAX) / 2
D_RADIUS = (D_MAX - D_MIN) / 2
DELTA = (1 - arb(804) / 1734).acos() - (1 - arb(724) / 1734).acos()
SPEED = DELTA / (2 * PI)
RATES = tuple(arb(p).log() / DELTA for p in (2, 3))
CUTOFF = arb("0.001")  # radians


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(value):
    return int(value.unique_fmpz())


def ticks(value, scale):
    """Return outward-rounded integer endpoints in units of 1/scale."""
    scaled = value * scale
    return integer(scaled.lower().floor()), integer(scaled.upper().ceil())


def nearest_integer(value):
    return integer((value + arb(1) / 2).floor())


def fixed_word(value):
    scaled = value * MODULUS
    rounded = nearest_integer(scaled)
    require(abs(scaled - rounded) < arb(1) / 2, "fixed-point rounding")
    return np.uint64(rounded % MODULUS)


def phase(k, d, sign, rate):
    return rate * k + (arb(1) / 2 - rate) * d + arb(sign) / 4


def scan(sign):
    rates = tuple(fixed_word(a) for a in RATES)
    offsets = tuple(fixed_word(phase(0, sign * D_CENTER, sign, a)) for a in RATES)
    limits = tuple(
        np.uint64(integer((
            MODULUS * (CUTOFF / (2 * PI) + abs(arb(1) / 2 - a) * D_RADIUS)
            + arb(K_MAX + 1) / 2
        ).upper().ceil()))
        for a in RATES
    )
    require(0 < min(limits) <= max(limits) < 2**63, "circular cutoff")
    candidates = []
    for start in range(0, K_MAX + 1, CHUNK):
        end = min(K_MAX + 1, start + CHUNK)
        winds = np.arange(start, end, dtype=np.uint64)
        keep = np.ones(len(winds), dtype=np.bool_)
        for rate, offset, limit in zip(rates, offsets, limits):
            residues = winds * rate + offset
            distances = np.minimum(residues, -residues)
            keep &= distances <= limit
        candidates.extend(map(int, winds[keep]))
    return candidates


def principal_phases(k, sign):
    signed_box = sign * D_MIN.union(D_MAX)
    windings = [
        nearest_integer(phase(k, sign * D_CENTER, sign, rate)) for rate in RATES
    ]
    errors = [
        phase(k, signed_box, sign, rate) - winding
        for rate, winding in zip(RATES, windings)
    ]
    require(all(abs(error) < arb(1) / 2 for error in errors), "principal phase lift")
    return windings, errors


def verify_rank(k, sign, competitors):
    """Return the two extrema of the full, feasible d-interval for a ranked k."""
    require(k in competitors, "ranked candidate is in the scan")
    windings, errors = principal_phases(k, sign)
    active = 0 if abs(errors[0]) > abs(errors[1]) else 1
    require(abs(errors[active]) > abs(errors[1 - active]), "unique active prime")
    require(abs(errors[active]) > 0, "the active affine error must keep its sign")
    endpoints = [
        abs(phase(k, sign * endpoint, sign, RATES[active]) - windings[active])
        for endpoint in (D_MIN, D_MAX)
    ]
    best_index = 0 if endpoints[0] < endpoints[1] else 1
    best, worst = endpoints[best_index], endpoints[1 - best_index]
    require(best < worst and 2 * PI * worst < CUTOFF, "strict endpoint bounds")
    for other in competitors:
        if other != k:
            _, other_errors = principal_phases(other, sign)
            require(any(abs(error) > worst for error in other_errors), "strict rank")
    best_d = sign * (D_MIN, D_MAX)[best_index]
    height = (k - best_d) / SPEED
    return {
        "k": k,
        "sign": sign,
        "active_prime": (2, 3)[active],
        "phase_windings": windings,
        "minimizing_abs_d_endpoint": ("low", "high")[best_index],
        "min_turn_ticks_1e20": ticks(best, 10**20),
        "max_turn_ticks_1e20": ticks(worst, 10**20),
        "min_radian_ticks_1e20": ticks(2 * PI * best, 10**20),
        "height_at_min_ticks_1e15": ticks(height, 10**15),
        "center_turn_ticks_1e20": [
            ticks(abs(phase(k, sign * D_CENTER, sign, rate) - winding), 10**20)
            for rate, winding in zip(RATES, windings)
        ],
    }


def certify_nonzeros(candidates):
    # Partial summation at N bounds zeta on every radius-1/8 disk.
    n = HEIGHT + 2
    power = (arb(n).log() * 5 / 8).exp()
    bound = 10**7
    require(1 + (arb(8) / 5 + 1 + arb(8) / 3) * power < bound,
            "partial summation bound")
    cauchy_radius = arb(1) / 8
    height_radius = D_RADIUS / SPEED
    require(0 < height_radius < arb("4e-13") < cauchy_radius,
            "height interval within disk")
    variation = bound * height_radius / (cauchy_radius - height_radius)
    rows = []
    for sign, winds in candidates.items():
        for k in winds:
            center = (k - sign * D_CENTER) / SPEED
            require(2 < center < HEIGHT - 1, "height cutoff and Cauchy disk")
            modulus = abs(acb(arb(1) / 2, center).zeta())
            margin = modulus - variation
            require(margin > 0, f"zeta exclusion at sign={sign}, k={k}")
            signed_box = sign * D_MIN.union(D_MAX)
            rows.append({
                "sign": sign,
                "k": k,
                "height_ticks_1e15": ticks((k - signed_box) / SPEED, 10**15),
                "zeta_modulus_lower_ticks_1e12": ticks(margin, 10**12)[0],
            })
    return rows


def energy_floor(epsilon):
    m0 = 2 * 10**16
    lam = arb(10**9) / m0
    temperature = arb(29) / 21
    require(0 < PI * D_MIN < PI * D_MAX < PI / 2, "monotone sine")
    s = 2 * (PI * D_MIN).sin() / (temperature * lam)
    # The maximum error supplies one of the two equal-weight cosine losses.
    return m0**4 * temperature * lam**2 * (1 - (-2 * s).exp()) / 76 * (
        2 * (epsilon / 2).sin() ** 2
    )


def main():
    require(0 < SPEED and 0 < D_MIN < D_MAX < 1, "signed winding range")
    require(integer((HEIGHT * SPEED + D_MAX).floor()) == K_MAX - 1, "last winding")
    candidates = {sign: scan(sign) for sign in (-1, 1)}
    negative = verify_rank(32639868, -1, candidates[-1])
    next_negative = verify_rank(12473149, -1, [
        k for k in candidates[-1] if k != negative["k"]
    ])
    positive = verify_rank(71207352, 1, candidates[1])
    require(next_negative["max_turn_ticks_1e20"][1] < positive["min_turn_ticks_1e20"][0],
            "rank across signed branches")
    floor = arb(negative["min_turn_ticks_1e20"][0]) / 10**20
    require(floor > arb("0.00010074") and 2 * PI * floor > arb("0.0006329"),
            "minimum phase floor")
    excluded = certify_nonzeros(candidates)
    require(len(candidates[-1]) == 11 and len(candidates[1]) == 9, "candidate counts")
    require(all(row["zeta_modulus_lower_ticks_1e12"] > 0 for row in excluded),
            "reported modulus bounds must be positive")
    print(json.dumps({
        "checked_k_per_sign": K_MAX + 1,
        "ranked_intervals": [negative, next_negative, positive],
        "excluded_zeta_intervals": excluded,
        "actual_zero_phase_floor_rad": "0.001",
        "continuous_energy_floor_ticks_1e32": ticks(energy_floor(2 * PI * floor), arb(10)**-32),
        "actual_zero_energy_floor_ticks_1e32": ticks(energy_floor(CUTOFF), arb(10)**-32),
    }, indent=2))


if __name__ == "__main__":
    main()
