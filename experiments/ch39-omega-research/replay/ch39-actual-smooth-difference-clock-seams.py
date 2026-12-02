"""Certify difference-clock distances and seam counts for 72,152 paired heights."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

from flint import acb, arb, ctx


COUNT = 72152
HEIGHT_SCALE = 2**80
PHASE_SCALE = 2**96
CATALOG = "ch39-prime-two-zero-heights.u96be"
ACTUAL_DIGEST = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
SMOOTH_DIGEST = "188d2ef22545068bf946fdf5d1ac937e7901913a241235c0de4fb78e4c6aa201"
EVENT = Struct(">Ib")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(value):
    result = value.unique_fmpz()
    require(result is not None, f"ambiguous integer: {value}")
    return int(result)


def bounds(value, scale):
    scaled = value * scale
    return integer(scaled.lower().floor()), integer(scaled.upper().ceil())


def interval(lower, upper, scale):
    return (arb(lower) / scale).union(arb(upper) / scale)


def height_endpoints(code):
    return arb(2 * code - 1) / (2 * HEIGHT_SCALE), arb(2 * code + 1) / (2 * HEIGHT_SCALE)


def height_ball(code):
    return arb(code, arb(1) / 2) / HEIGHT_SCALE


def actual_codes():
    data = Path(__file__).with_name(CATALOG).read_bytes()
    require(len(data) == 12 * COUNT and sha256(data).hexdigest() == ACTUAL_DIGEST,
            "wrong actual-height catalog")
    codes = [int.from_bytes(data[i:i + 12], "big") for i in range(0, len(data), 12)]
    require(all(b - a > 1 for a, b in zip(codes, codes[1:])), "overlapping height cells")
    require(0 < height_endpoints(codes[0])[0] and height_endpoints(codes[-1])[1] < 56000,
            "actual heights outside (0, 56000)")
    require(integer(arb(56000).zeta_nzeros()) == COUNT, "wrong cutoff count")
    for n in (1, 12, 34, 64, COUNT):
        zero = acb.zeta_zero(n)
        left, right = height_endpoints(codes[n - 1])
        require(zero.real == arb(1) / 2 and left < zero.imag < right,
                f"independent height check at {n}")
    return codes


def smooth_codes():
    pi = arb.pi()
    log_pi = pi.log()

    def theta(t):
        return acb(arb(1) / 4, t / 2).lgamma().imag - t * log_pi / 2

    def derivative(t):
        return (acb(arb(1) / 4, t / 2).digamma().real - log_pi) / 2

    # The real digamma series makes derivative(t) increasing for t > 0.
    require(derivative(arb(14)) > 0 and theta(arb(14)) < -pi / 2
            and theta(arb(56001)) > (COUNT - arb(3) / 2) * pi,
            "invalid increasing branch")
    two_pi = 2 * pi
    inv_e = (-arb(1)).exp()
    digest = sha256()
    for n in range(1, COUNT + 1):
        target = (n - arb(3) / 2) * pi
        # Use the existing smooth-count control's Lambert W seed and Newton steps.
        # The estimate proposes a cell. Its exact dyadic faces certify the root.
        y = n - arb(11) / 8
        t = two_pi * y / (y * inv_e).lambertw()
        for _ in range(3):
            t = (t - (theta(t) - target) / derivative(t)).mid()
        code = integer((t * HEIGHT_SCALE + arb(1) / 2).floor())
        left, right = height_endpoints(code)
        require(14 < left < right < 56001 and theta(left) < target < theta(right),
                f"uncertified smooth height at {n}")
        digest.update(code.to_bytes(12, "big"))
        yield code
    require(digest.hexdigest() == SMOOTH_DIGEST, "wrong smooth-height digest")


def fractional(value, seam):
    turn = integer((value - seam).floor())
    phase = value - turn
    require(seam < phase < seam + 1, "phase enclosure touches a fixed seam")
    return turn, phase


def collect_pairs():
    slope = ((1 - arb(804) / 1734).acos() - (1 - arb(724) / 1734).acos()) / (2 * arb.pi())
    require(slope > 0, "nonpositive difference-clock slope")
    zero, half = arb(0), arb(1) / 2
    radius = arb(2) / 25
    endpoints, errors, window = [], [], Counter()
    at_zero, at_half = 0, 0
    for n, (actual, smooth) in enumerate(zip(actual_codes(), smooth_codes(), strict=True), 1):
        delta = slope * interval(actual - smooth - 1, actual - smooth + 1, HEIGHT_SCALE)
        error = abs(delta)
        require(0 < error < half, f"ambiguous short arc at {n}")
        error_lo, error_hi = bounds(error, PHASE_SCALE)
        errors.append((error_lo, error_hi, n))

        a, b = slope * height_ball(actual), slope * height_ball(smooth)
        a_turn, a_phase = fractional(a, zero)
        b_turn, b_phase = fractional(b, zero)
        a_half_turn, a_centered = fractional(a, -half)
        b_half_turn, b_centered = fractional(b, -half)
        at_zero += a_turn != b_turn
        at_half += a_half_turn != b_half_turn

        start, stop = (b_phase, a_phase) if delta > 0 else (a_phase, b_phase)
        endpoints.append((*bounds(start, PHASE_SCALE), n, 1))
        endpoints.append((*bounds(stop, PHASE_SCALE), n, -1))

        # The chart centered at zero gives the actual circular distance to zero.
        d_actual, d_smooth = abs(a_centered), abs(b_centered)
        require((d_actual < radius or d_actual > radius)
                and (d_smooth < radius or d_smooth > radius),
                f"ambiguous circular-window label at {n}")
        window[d_actual < radius, d_smooth < radius] += 1
        if n == 12:
            example = (abs(a_phase - b_phase), abs(a_centered - b_centered),
                       error, a_phase, b_phase)
    return endpoints, errors, (at_zero, at_half), window, example


def sweep(endpoints, at_zero):
    endpoints.sort()
    require(len(endpoints) == 2 * COUNT and 0 < endpoints[0][0]
            and endpoints[-1][1] < PHASE_SCALE, "endpoint count or zero-seam guard")
    edges = [(0, 0, 0, 0), *endpoints, (PHASE_SCALE, PHASE_SCALE, 0, 0)]
    count, integral_lo, integral_hi = at_zero, 0, 0
    half_count = None
    witnesses = {}
    min_gap = endpoints[0][0] + PHASE_SCALE - endpoints[-1][1]
    order_digest = sha256()
    for left, right in zip(edges, edges[1:]):
        _, left_hi, n, change = left
        right_lo = right[0]
        gap = right_lo - left_hi
        require(gap > 0, f"endpoint order unresolved after ordinal {n}")
        count += change
        require(0 <= count <= COUNT, "invalid coverage count")
        witnesses.setdefault(count, (left_hi + right_lo) // 2)
        integral_lo += count * gap
        integral_hi += count * (right[1] - left[0])
        if left_hi < PHASE_SCALE // 2 < right_lo:
            half_count = count
        if n:
            order_digest.update(EVENT.pack(n, change))
            if right[2]:
                min_gap = min(min_gap, gap)
    require(count == at_zero, "cover count did not close")
    return witnesses, half_count, (integral_lo, integral_hi), min_gap, order_digest.hexdigest()


def report():
    ctx.prec, ctx.threads = 160, 1
    endpoints, errors, (at_zero, at_half), window, example = collect_pairs()
    witnesses, half_count, integral, min_gap, digest = sweep(endpoints, at_zero)
    require(half_count == at_half, "direct half-seam count differs from sweep")

    errors.sort(reverse=True)
    first, second = errors[:2]
    require(first[0] > second[1] and second[0] > max(error[1] for error in errors[2:]),
            "unresolved first or second place")
    total = sum(error[0] for error in errors), sum(error[1] for error in errors)
    require(integral[0] <= total[1] and total[0] <= integral[1],
            "sweep integral and direct sum disagree")
    total_ball = interval(*total, PHASE_SCALE)

    # All printed intervals are outward integer endpoints in units of 10^-23.
    scale = 10**23
    smallest, largest = min(witnesses), max(witnesses)
    return {
        "pairs": COUNT,
        "actual_height_sha256": ACTUAL_DIGEST,
        "smooth_height_sha256": SMOOTH_DIGEST,
        "decimal_interval_scale": scale,
        "largest_circle_errors": [
            {"ordinal": n, "interval": bounds(interval(lo, hi, PHASE_SCALE), scale)}
            for lo, hi, n in (first, second)
        ],
        "ordinal_12": {
            key: bounds(value, scale) for key, value in
            zip(("zero_seam_gap", "half_seam_gap", "circle_error",
                 "actual_phase", "smooth_phase"), example, strict=True)
        },
        "seams": {
            "endpoint_count": len(endpoints),
            "event_order_sha256": digest,
            "cyclic_gap_lower_bound_ticks": min_gap,
            "tick_denominator": PHASE_SCALE,
            "minimum": smallest,
            "minimum_witness_tick": witnesses[smallest],
            "maximum": largest,
            "maximum_witness_tick": witnesses[largest],
            "half": at_half,
            "zero": at_zero,
            "haar_mean": bounds(total_ball, scale),
            "haar_mean_from_sweep": bounds(interval(*integral, PHASE_SCALE), scale),
        },
        "mean_circle_error": bounds(total_ball / COUNT, scale),
        "circle_window_radius_2_over_25_at_zero": {
            "both": window[True, True],
            "actual_only": window[True, False],
            "smooth_only": window[False, True],
            "neither": window[False, False],
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
