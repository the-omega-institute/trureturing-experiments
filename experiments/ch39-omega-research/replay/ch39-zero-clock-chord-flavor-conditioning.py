"""第 39 章共同弦响应的有理复算及可选的实际零点区间复算。"""

import argparse
import hashlib
import io
import json
import runpy
from contextlib import redirect_stdout
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path


DIRECTORY = Path(__file__).resolve().parent
ONE = (Q(1), Q(0))
NATIVE_SCRIPT = "ch39-native-five-link-coupled-seven-weight-obstruction.py"
NATIVE_HASH = "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55"
ZERO_SCRIPT = "ch39-two-actual-zeros-finite-dirichlet-count.py"
ZERO_HASH = "9b399338658c1347e560eaa5d153dbc228f433443c85499694596a50bd944e20"
ZERO_STDOUT_HASH = "cf02014b8cf1582eb5802783c0ff0e58f10734ee9aa05ccd3e2c1b576f7fb7ae"


def load_fixed(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"固定复算文件摘要不符 {path}")
    return runpy.run_path(str(path))


def multiply(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def conjugate(z):
    return z[0], -z[1]


def power(z, m):
    result = ONE
    for _ in range(abs(m)):
        result = multiply(result, z)
    return conjugate(result) if m < 0 else result


def cayley(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def response(z, coefficients):
    return sum(a * 2 * (1 - power(z, m)[0]) for m, a in coefficients)


def discriminants(weights):
    w1, w2, w3 = weights
    total = sum(weights)
    pairs = w1 * w2 + w2 * w3 + w1 * w3
    spread_squared = sum(w * w for w in weights) - pairs
    heron = 4 * pairs - total * total
    assert total * total - 4 * spread_squared == 3 * heron

    # M 为迹内积，检查 det(K - lambda M) 的三个系数。
    k11, k12, k22 = w1 + w3, w3, w2 + w3
    m11, m12, m22 = 2, 1, 2
    characteristic = (
        k11 * k22 - k12 * k12,
        -m11 * k22 - m22 * k11 + 2 * m12 * k12,
        m11 * m22 - m12 * m12,
    )
    assert characteristic == (pairs, -2 * total, 3)
    return spread_squared, heron


def check_chords():
    units = (ONE, (Q(-1), Q(0)), (Q(0), Q(1)), cayley(Q(1, 2)), cayley(Q(-2, 3)))
    responses = (
        ((0, Q(7)),),
        ((1, Q(1)),),
        ((2, Q(3, 2)), (-4, Q(1, 3))),
        ((1, Q(2, 3)), (3, Q(1, 5)), (-5, Q(7, 11))),
    )
    patterns = set()
    for z1, z2 in product(units, repeat=2):
        phases = z1, z2, conjugate(multiply(z1, z2))
        assert multiply(multiply(*phases[:2]), phases[2]) == ONE
        for coefficients in responses:
            weights = tuple(response(z, coefficients) for z in phases)
            common_gcd = gcd(*(abs(m) for m, a in coefficients if a > 0 and m))
            assert all(w >= 0 for w in weights)
            for z, w in zip(phases, weights):
                assert (w == 0) == (power(z, common_gcd) == ONE)
            spread_squared, heron = discriminants(weights)
            zero_lines = weights.count(0)
            patterns.add(zero_lines)
            assert heron >= 0 and (heron == 0) == (zero_lines > 0)
            assert zero_lines in (0, 1, 3)
            if zero_lines == 1:
                assert len({w for w in weights if w}) == 1
            if sum(weights):
                w1, w2, w3 = weights
                ratio = (w1 + w3) / (w2 + w3)
                # The two roots of t^2-3t+1 are the endpoints.
                assert ratio * ratio - 3 * ratio + 1 < 0
                if zero_lines == 1:
                    assert ratio == (Q(1, 2), Q(2), Q(1))[weights.index(0)]
                assert (spread_squared == 0) == (w1 == w2 == w3)
    assert patterns == {0, 1, 3}
    return len(units) ** 2 * len(responses)


def check_near_sharp():
    maximum_harmonic = 5
    bits = 12
    grid = 2**bits
    step = Q(1, maximum_harmonic * grid)
    direction = Q((isqrt(5 * grid**2) - grid) // 2, grid)
    p = cayley(direction * step)
    q = cayley(step)
    phases = conjugate(multiply(p, q)), p, q
    assert multiply(multiply(*phases[:2]), phases[2]) == ONE

    decimal = 10**15
    root_floor = isqrt(5 * decimal**2)
    sharp_lower = Q(3 * decimal + root_floor, 2 * decimal)
    sharp_upper = sharp_lower + Q(1, 2 * decimal)
    assert sharp_lower * sharp_lower - 3 * sharp_lower + 1 < 0
    assert sharp_upper * sharp_upper - 3 * sharp_upper + 1 > 0
    loss = Q(8, grid**2)
    ratios = []
    for m in range(1, maximum_harmonic + 1):
        w1, w2, w3 = (response(z, ((m, Q(1)),)) for z in phases)
        ratio = (w1 + w3) / (w2 + w3)
        assert sharp_upper - loss < ratio < sharp_lower
        ratios.append(ratio)
    scale = 10**12
    return {
        "cayley_direction": str(direction),
        "cayley_step": str(step),
        "harmonics": [1, maximum_harmonic],
        "strict_gap_upper": str(loss),
        "minimum_ratio_floor_e12": int(min(ratios) * scale),
    }


def check_clock_frequencies():
    radii = (244, 724, 804)
    factors = (4, 28, 12)
    squareclasses = (49166, 2534, 14874)
    for d, factor, squareclass in zip(radii, factors, squareclasses):
        cosine_numerator = 1734 - d
        assert (1734**2 - cosine_numerator**2) == factor**2 * squareclass
        assert (2 * cosine_numerator) % 1734 != 0
    for exponents in product((0, 1), repeat=3):
        if any(exponents):
            value = prod(d**e for d, e in zip(squareclasses, exponents))
            assert isqrt(value)**2 != value
    return squareclasses


def check_native_orbits():
    native = load_fixed(DIRECTORY / NATIVE_SCRIPT, NATIVE_HASH)
    source = load_fixed(native["SOURCE"], native["SOURCE_HASH"])
    native["check_seven_weights"]()
    metric, inverse, star = native["check_native_metric"](source)
    witness = native["check_counterexample"](source, metric, inverse, star)
    assert witness["line_indices"] == (0, 0, 3)
    assert witness["stress_contraction"] == ((5, 0), (0, 1))

    partitions = {}
    for first, second, third in product(range(4), repeat=3):
        if first >= second >= third and first + second + third == 3:
            p12 = third - first - second
            partitions[(first, second, third)] = 4 * first * second - p12**2
    assert partitions == {(3, 0, 0): -9, (2, 1, 0): -1, (1, 1, 1): 3}
    gram = ((4, -3), (-3, 2))
    null_a, null_b = (1, 1), (-1, -2)
    assert source["apply"](gram, null_a) == (1, -1)
    assert source["apply"](gram, null_b) == (2, -1)
    assert sum(a * b for a, b in zip(null_b, source["apply"](gram, null_a))) == 1
    assert all(sum(a * b for a, b in zip(v, source["apply"](gram, v))) == 0
               for v in (null_a, null_b))

    # Primitive null forms paired by one would split the even cotangent lattice.
    split_determinants = {d for d in range(1, 6) if 5 % d == 0 and d % 4 in (0, 3)}
    assert not split_determinants
    primitive_pairing = {d for d in range(1, 4) if 3 % d == 0 and d != 1}
    assert primitive_pairing == {3}
    possible_ratios = {Q(5, r * r) for r in range(1, 6) if 5 % r == 0}
    assert possible_ratios == {Q(1, 5), Q(5)}
    return {
        "sorted_line_indices": [0, 0, 3],
        "primitive_null_pairing": 3,
        "diagonal_ratios_on_null_pair": ["1/5", "5"],
    }


def check_actual_zeros():
    from flint import arb, ctx

    certificate = load_fixed(DIRECTORY / ZERO_SCRIPT, ZERO_HASH)
    stream = io.StringIO()
    with redirect_stdout(stream):
        certificate["main"]()
    raw = stream.getvalue()
    assert hashlib.sha256(raw.encode()).hexdigest() == ZERO_STDOUT_HASH
    data = json.loads(raw)
    ctx.prec = 160
    ctx.threads = 1
    base, left, right = ((1 - arb(d) / 1734).acos() for d in (244, 724, 804))
    alpha, beta = left - base, right - base
    expected = {99596: (9962, 9964), 4194321: (9522, 9524)}
    results = {}
    denominator = data["denominator"]
    for pair in data["pairs"]:
        index = pair["index"]
        lo, hi = (pair[end]["word"] for end in ("lower", "upper"))
        assert lo < hi
        height = arb(lo + hi, hi - lo) / (2 * denominator)
        w1, w2, w3 = (2 * (1 - (height * angle).cos())
                      for angle in (alpha, beta, alpha + beta))
        assert all(weight > 0 for weight in (w1, w2, w3))
        interval = expected[index]
        ratio = (w1 + w3) / (w2 + w3)
        assert arb(interval[0]) / 10000 < ratio < arb(interval[1]) / 10000
        results[index] = interval
    assert results == expected
    return results


def main():
    if not __debug__:
        raise SystemExit("复算须启用 assert，请移除 -O。")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--actual-zeros", action="store_true", help="用 Arb 重放两枚实际零点")
    args = parser.parse_args()
    result = {
        "rational_chord_checks": check_chords(),
        "near_sharp": check_near_sharp(),
        "clock_squareclasses": check_clock_frequencies(),
        "native_orbits": check_native_orbits(),
    }
    if args.actual_zeros:
        result["actual_zero_ratio_open_bounds_e4"] = check_actual_zeros()
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
