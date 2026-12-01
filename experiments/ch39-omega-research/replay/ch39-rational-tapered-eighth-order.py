"""用同编号定点高度和有理区间重放 T=32768 的七、八阶跳比。"""

from argparse import ArgumentParser
from bisect import bisect_right
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial, isqrt, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
BASELINE = "63eb2367"
ACTUAL = "ch39-prime-two-zero-heights.u96be"
ACTUAL_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
SMOOTH_SHA = "188d2ef22545068bf946fdf5d1ac937e7901913a241235c0de4fb78e4c6aa201"
TOTAL, COUNT, T = 72152, 39424, 32768
WORD_BYTES, SOURCE_BITS, HEIGHT_BITS = 12, 80, 24
CHANNELS = range(2, 65)
DEGREES = (7, 8)
REPORT_SCALE = 10**12
WINDOW_BOUNDS = (Q(15, 8), 15, 30, 60, 30, 0)
FACTORIALS = tuple(factorial(k) for k in range(9))


def generate_smooth(path):
    """重建公开 80 位平滑目录。此入口需要 python-flint。"""
    from flint import arb, ctx

    ctx.prec, ctx.threads = 192, 1
    midpoints = run_path(str(HERE / "ch39-smooth-midpoints-global-shell.py"))
    rounded_height = run_path(str(HERE / "ch39-catalog-smooth-gauge-comparison-count.py"))[
        "rounded_height"
    ]
    smooth = midpoints["control"]["smooth"]
    codes = [rounded_height(midpoints["first_midpoint"](), 1)]
    for n in range(2, TOTAL + 1):
        codes.append(rounded_height(smooth(n), n))
    raw = b"".join(code.to_bytes(WORD_BYTES, "big") for code in codes)
    assert sha256(raw).hexdigest() == SMOOTH_SHA, "平滑目录摘要不一致"
    assert arb(T).zeta_nzeros().unique_fmpz() == COUNT, "实际零点数不一致"
    with path.open("xb") as output:
        output.write(raw)
    print(SMOOTH_SHA, path)


def read_column(path, digest):
    raw = path.read_bytes()
    assert len(raw) == TOTAL * WORD_BYTES and sha256(raw).hexdigest() == digest, path
    shift = 1 << (SOURCE_BITS - HEIGHT_BITS)
    unit = 1 << HEIGHT_BITS
    codes = []
    for start in range(0, (COUNT + 1) * WORD_BYTES, WORD_BYTES):
        word = int.from_bytes(raw[start:start + WORD_BYTES], "big")
        center = (word + shift // 2) // shift
        # 原 80 位闭格必须完整落入该低位闭格。
        assert 2 * abs(word - center * shift) + 1 <= shift, (path, len(codes) + 1)
        codes.append(center)
    assert all(a < b for a, b in zip(codes, codes[1:]))
    assert 1 < 2 * codes[0]
    assert 2 * codes[-2] + 1 < 2 * T * unit < 2 * codes[-1] - 1
    return codes[:-1], (codes[0], codes[-2], codes[-1])


def prepare_pairs(actual, smooth):
    """预备整系数和位移绝对矩。四次窗系数的公共分母为 (T*unit)^4。"""
    unit = 1 << HEIGHT_BITS
    height_limit = T * unit
    rows = []
    moments = [0] * 9
    for gamma, g in zip(actual, smooth, strict=True):
        delta = gamma - g
        product = g * (height_limit - g)
        window = (
            30 * product**2,
            60 * product * (height_limit - 2 * g) * delta,
            30 * (height_limit**2 - 6 * product) * delta**2,
            60 * (2 * g - height_limit) * delta**3,
            30 * delta**4,
        )
        window_prefix = [0]
        for coefficient in window:
            window_prefix.append(window_prefix[-1] + coefficient)
        eighth = []
        eighth_only = []
        signed_power, abs_power = 1, 1
        for k in range(9):
            # 实部中的 i^k 符号为 +,-,-,+，奇 k 读取正弦。
            phase_sign = -1 if k % 4 in (1, 2) else 1
            signed = phase_sign * signed_power
            coefficient = window_prefix[min(4, 8 - k) + 1]
            eighth.append(signed * (coefficient - (window[0] if k == 0 else 0)))
            if k >= 4:
                eighth_only.append(signed * window[8 - k])
            moments[k] += abs_power
            signed_power *= delta
            abs_power *= abs(delta) + 1
        rows.append((g, eighth, eighth_only))
    return rows, [Q(moment, unit**k) for k, moment in enumerate(moments)]


def sum_moments(rows, freq, cosine, table, scale):
    unit = 1 << HEIGHT_BITS
    full = [0] * 9
    eighth_only = [0] * 5
    for g, weights, added_weights in rows:
        phase = g * freq // unit
        c = cosine(phase, table)
        s = cosine(phase - scale // 4, table)
        for k, weight in enumerate(weights):
            full[k] += weight * (s if k % 2 else c)
        for j, weight in enumerate(added_weights):
            eighth_only[j] += weight * (s if j % 2 else c)
    seventh = full[:4] + [a - b for a, b in zip(full[4:], eighth_only, strict=True)]
    return {7: seventh[:8], 8: full}


def enclosure_error(degree, log_hi, phase_error, moments):
    """窗系数变化、位移变化与相位变化所致未归一化误差。"""
    epsilon = Q(1, 2 << HEIGHT_BITS)
    error = Q(0)
    for j in range(5):
        window_bound = Q(WINDOW_BOUNDS[j], T**j)
        for k in range(max(0, 1 - j), degree - j + 1):
            weight = log_hi**k / FACTORIALS[k]
            moment = moments[j + k]
            term = window_bound * weight
            # 相位表误差与起点高度变化，分别作用于同一三角项。
            error += (phase_error + log_hi * epsilon) * term * moment
            # u=g/T 的变化乘以 W^(j+1)/j!。
            error += epsilon * (j + 1) * Q(WINDOW_BOUNDS[j+1], T**(j+1)) * weight * moment
            # 每一项的位移幂 j+k 至少为一。
            error += 2 * epsilon * (j + k) * term * moments[j + k - 1]
    return error


def product_bounds(a, b):
    products = [x * y for x in a for y in b]
    return min(products), max(products)


def outward_grid(bounds):
    lo, hi = bounds
    return [(lo * REPORT_SCALE).__floor__(), (hi * REPORT_SCALE).__ceil__()]


def decode(channel, degree, reading, boundaries, lower_boundaries):
    lo, hi = reading
    candidate = bisect_right(lower_boundaries, lo)
    assert 0 < candidate < len(boundaries), (channel, degree, outward_grid(reading))
    margin = min(lo - boundaries[candidate - 1][1], boundaries[candidate][0] - hi)
    assert margin > 0, (channel, degree, candidate, outward_grid(reading))
    return candidate, (margin * REPORT_SCALE).__floor__()


def receive(smooth_path):
    base = run_path(str(HERE / "ch39-rational-lcm-jump-receiver.py"))
    pi = base["pi_interval"]()
    scale, period = base["S"], base["PERIOD"]
    log_bounds, cosine = base["log_bounds"], base["cosine"]
    table = base["cosine_table"](pi)
    actual, actual_edges = read_column(HERE / ACTUAL, ACTUAL_SHA)
    smooth, smooth_edges = read_column(smooth_path, SMOOTH_SHA)
    rows, absolute_moments = prepare_pairs(actual, smooth)

    # 线性插值余项、表值和插值舍入，以及每单位高度的周频舍入与相位取整。
    phase_error = (2 * pi[1] / period)**2 / 8 + Q(4, scale) + 2 * pi[1] * Q(T + 1, scale)
    unit = 1 << HEIGHT_BITS
    boundaries = [log_bounds(Q(2 * j + 1, 2)) for j in range(66)]
    lower_boundaries = [lo for lo, _ in boundaries]
    results = {}
    for m in CHANNELS:
        log_lo, log_hi = log_bounds(Q(m))
        turns_lo, turns_hi = log_lo / (2 * pi[1]), log_hi / (2 * pi[0])
        freq = round(scale * (turns_lo + turns_hi) / 2)
        assert max(abs(Q(freq, scale) - x) for x in (turns_lo, turns_hi)) <= Q(1, scale)
        root = isqrt(m * scale**2)
        normal = (2 * pi[0] * root / (T * scale), 2 * pi[1] * (root+1) / (T * scale))
        # 将对数区间向外放大到二进制格，缩小后续幂运算的分母。
        lam_lo = Q((log_lo * scale).__floor__(), scale)
        lam_hi = Q((log_hi * scale).__ceil__(), scale)
        sums = sum_moments(rows, freq, cosine, table, scale)
        results[m] = {}
        for degree, coefficients in sums.items():
            low = high = Q(0)
            for k, coefficient in enumerate(coefficients):
                term = Q(-coefficient, scale * (T * unit)**4 * unit**k * FACTORIALS[k])
                a, b = base["interval"]["times"](term, (lam_lo**k, lam_hi**k))
                low += a
                high += b
            error = enclosure_error(degree, lam_hi, phase_error, absolute_moments)
            bounds = product_bounds(normal, (low - error, high + error))
            decoded, margin = decode(m, degree, bounds, boundaries, lower_boundaries)
            results[m][degree] = {
                "decoded": decoded,
                "log_interval_1e12": outward_grid(bounds),
                "log_margin_lower_1e12": margin,
            }

    # 跳比只用于已完成的盲读计分。
    previous = 1
    failures = {degree: [] for degree in DEGREES}
    for m, readings in results.items():
        current = lcm(previous, m)
        jump = current // previous
        previous = current
        for degree in DEGREES:
            if readings[degree]["decoded"] != jump:
                failures[degree].append(m)
        readings["lcm_jump"] = jump
    assert not failures[8] and failures[7], failures
    return {
        "baseline": BASELINE,
        "cutoff": T,
        "pairs": len(rows),
        "source_fraction_bits": SOURCE_BITS,
        "source_sha256": {"actual": ACTUAL_SHA, "smooth": SMOOTH_SHA},
        "height_fraction_bits": HEIGHT_BITS,
        "height_edge_codes_first_last_inside_first_outside": {
            "actual": actual_edges, "smooth": smooth_edges,
        },
        "correct": {degree: len(CHANNELS) - len(failures[degree]) for degree in DEGREES},
        "failed_m": failures,
        "min_log_margin_lower_1e12": {
            degree: min(row[degree]["log_margin_lower_1e12"] for row in results.values())
            for degree in DEGREES
        },
        "channels": results,
    }


def main():
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用区间和摘要断言。")
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("generate-smooth", help="重建 80 位平滑高度目录")
    generate.add_argument("output", type=Path)
    replay = commands.add_parser("receive", help="仅用标准库重放接收器")
    replay.add_argument("smooth", type=Path)
    args = parser.parse_args()
    if args.command == "generate-smooth":
        generate_smooth(args.output)
    else:
        print(json.dumps(receive(args.smooth), indent=2))


if __name__ == "__main__":
    main()
