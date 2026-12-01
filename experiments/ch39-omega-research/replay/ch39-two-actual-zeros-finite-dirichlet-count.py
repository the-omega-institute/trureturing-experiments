#!/usr/bin/env python3
"""Certify two zero indices using finite sums and Arb ball arithmetic."""
import json
from math import comb, factorial

from flint import acb, arb, ctx, fmpq

CANDIDATES = (
    (99596, 82079084621952334, 16),
    (4194321, 2459232038261879530, 20),
)
DENOMINATOR = 2**40
EM_ORDER = 32
STIRLING_ORDER = 4
MOMENT_DEGREE = 24
MAX_DEPTH = 60
SCALE = 10**12


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bernoulli_numbers(order):
    values = [fmpq(1)]
    for n in range(1, order + 1):
        total = sum(comb(n + 1, k) * value for k, value in enumerate(values))
        values.append(-total / (n + 1))
    return values


def along_horizontal(t, bernoulli, pi):
    """Construct an evaluator of zeta(1/2 + w + i*t) for 0 <= w <= 3/2."""
    cutoff_ball = (t / pi).ceil().unique_fmpz()
    require(cutoff_ball is not None, "cannot certify the Euler–Maclaurin cutoff")
    cutoff = int(cutoff_ball)
    require((cutoff - 1) * pi < t < cutoff * pi, "cutoff ceiling is ambiguous")

    blocks = []
    factorials = [factorial(j) for j in range(MOMENT_DEGREE + 1)]
    start = 1
    while start < cutoff:
        log_start = arb(start).log()
        moments = [acb(0) for _ in factorials]
        for n in range(start, min(2 * start, cutoff)):
            n_ball = arb(n)
            log_n = n_ball.log()
            term = acb(0, -t * log_n).exp() / n_ball.sqrt()
            moments[0] += term
            offset = log_start - log_n
            for j in range(1, len(moments)):
                term *= offset
                moments[j] += term
        coefficients = [value / divisor for value, divisor in zip(moments, factorials)]
        blocks.append((log_start, coefficients))
        start *= 2

    n_ball = arb(cutoff)
    log_n = n_ball.log()
    root_n = n_ball.sqrt()
    at_half = acb(0, -t * log_n).exp() / root_n
    em_coefficients = [
        arb(bernoulli[k] / (factorial(k) * cutoff ** (k - 1)))
        for k in range(2, 2 * EM_ORDER + 1, 2)
    ]
    # The explicit tail bound at every sigma in [1/2, 2].
    rising_abs = arb(1)
    for j in range(2 * EM_ORDER):
        rising_abs *= abs(acb(2 + j, t))
    em_error = (
        4 * rising_abs * root_n
        / (cutoff ** (2 * EM_ORDER) * (2 * pi) ** (2 * EM_ORDER)
           * (arb(2 * EM_ORDER) - arb(1) / 2))
    )
    # Lagrange remainder for exp(x), x in [-3 log(2)/2, 0].
    next_degree = MOMENT_DEGREE + 1
    moment_error = (
        2 * root_n * (3 * arb(2).log() / 2) ** next_degree / factorial(next_degree)
    )
    radius = (em_error + moment_error).upper()
    error = acb(arb(0, radius), arb(0, radius))

    def evaluate(w):
        total = acb(0)
        for log_start, coefficients in blocks:
            polynomial = coefficients[-1]
            for value in reversed(coefficients[:-1]):
                polynomial = polynomial * w + value
            total += (-w * log_start).exp() * polynomial

        s = acb(w + arb(1) / 2, t)
        tail = cutoff / (s - 1) + arb(1) / 2
        rising = s
        for k, coefficient in enumerate(em_coefficients, 1):
            tail += coefficient * rising
            if k < EM_ORDER:
                rising *= (s + 2 * k - 1) * (s + 2 * k)
        return total + at_half * (-w * log_n).exp() * tail + error

    return cutoff, em_error, moment_error, evaluate


def theta(t, bernoulli, pi):
    """Enclose the continuous Riemann–Siegel theta using Stirling's formula."""
    y = t / 2
    z = acb(arb(1) / 4, y)
    value = (z - arb(1) / 2) * z.log() - z
    for k in range(1, STIRLING_ORDER + 1):
        value += arb(bernoulli[2 * k] / (2 * k * (2 * k - 1))) / z ** (2 * k - 1)
    order = 2 * STIRLING_ORDER
    # Integrate max(x, y)^(-order) on the positive real axis.
    radius = abs(arb(bernoulli[order])) * y ** (1 - order) / (order - 1)
    return value.imag - y * pi.log() + arb(0, radius.upper())


def horizontal_argument(evaluate, at_half):
    right = arb(3) / 2
    at_two = evaluate(right)
    require(at_two.real > 0, "right endpoint is not enclosed in the right half-plane")

    def visit(lo, hi, at_lo, at_hi, depth):
        rotate = at_hi.mid().conjugate()
        projected = (evaluate(lo.union(hi)) * rotate).real
        if projected > 0:
            left_value = at_lo * rotate
            right_value = at_hi * rotate
            require(left_value.real > 0 and right_value.real > 0,
                    "rotated endpoints are not enclosed in the right half-plane")
            increment = left_value.arg() - right_value.arg()
            return increment, 1, depth, (projected / abs(rotate)).lower()

        require(depth < MAX_DEPTH, f"cannot cover horizontal segment {lo}..{hi}")
        mid = (lo + hi) / 2
        at_mid = evaluate(mid)
        upper = visit(mid, hi, at_mid, at_hi, depth + 1)
        lower = visit(lo, mid, at_lo, at_mid, depth + 1)
        return (
            upper[0] + lower[0],
            upper[1] + lower[1],
            max(upper[2], lower[2]),
            min(upper[3], lower[3]),
        )

    increment, segments, depth, min_modulus = visit(arb(0), right, at_half, at_two, 0)
    return at_two.arg() + increment, segments, depth, min_modulus


def scaled_interval(value, scale=SCALE):
    scaled = value * scale
    return [
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
    ]


def certify_endpoint(word, bernoulli, pi):
    t = arb(word) / DENOMINATOR
    cutoff, em_error, moment_error, evaluate = along_horizontal(t, bernoulli, pi)
    at_half = evaluate(arb(0))
    phase = theta(t, bernoulli, pi)
    hardy = acb(0, phase).exp() * at_half
    require(hardy.imag.contains(0), "Hardy value enclosure does not meet the real axis")
    require(not hardy.real.contains(0), "Hardy sign is unresolved")
    argument, segments, depth, min_modulus = horizontal_argument(evaluate, at_half)
    count_ball = 1 + (phase + argument) / pi
    integer = count_ball.unique_fmpz()
    require(integer is not None, "the count enclosure does not isolate one integer")
    count = int(integer)
    return {
        "word": word,
        "cutoff": cutoff,
        "em_error_upper_e24": scaled_interval(em_error, 10**24)[1],
        "moment_error_upper_e24": scaled_interval(moment_error, 10**24)[1],
        "hardy_sign": 1 if hardy.real > 0 else -1,
        "hardy_e12": scaled_interval(hardy.real),
        "argument_e12": scaled_interval(argument),
        "count_e12": scaled_interval(count_ball),
        "count": count,
        "segments": segments,
        "max_depth": depth,
        "modulus_lower_e12": scaled_interval(min_modulus)[0],
    }


def main():
    ctx.prec = 128
    ctx.threads = 1
    pi = arb.pi()
    bernoulli = bernoulli_numbers(2 * max(EM_ORDER, STIRLING_ORDER))
    pairs = []
    for label, word, radius_bits in CANDIDATES:
        offset = DENOMINATOR >> radius_bits
        lower = certify_endpoint(word - offset, bernoulli, pi)
        upper = certify_endpoint(word + offset, bernoulli, pi)
        require(lower["hardy_sign"] * upper["hardy_sign"] == -1,
                f"no certified sign change in the bracket for {label}")
        require(upper["count"] - lower["count"] == 1,
                f"the bracket for {label} does not contain exactly one zero")
        require(upper["count"] == label, f"count differs from the candidate label {label}")
        pairs.append({"index": upper["count"], "lower": lower, "upper": upper})
    print(json.dumps({"denominator": DENOMINATOR, "pairs": pairs}, sort_keys=True))


if __name__ == "__main__":
    main()
