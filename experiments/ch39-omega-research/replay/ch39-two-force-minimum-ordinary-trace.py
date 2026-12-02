#!/usr/bin/env python3
"""Certify the least ordinary trace dimension for the two routed force windows."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


TRACE_NAME = "ch39-finite-routed-wilson-trace.py"
TRACE_COMMIT = "bf4922b2fe6b0678582e2cfc31143713e67ac0ae"
TRACE_DIGEST = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
MARKS = 609
N = 21 * MARKS


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def certify(trace_source):
    require(sha256(trace_source.read_bytes()).hexdigest() == TRACE_DIGEST,
            f"need the published trace source from {TRACE_COMMIT}")
    published = run_path(str(trace_source))
    x = published["tilt"]("6.899")
    y = x / 2
    require(y > 0, "positive tilt")
    trace = published["trace"]
    _, force_x, _ = trace(MARKS, x)
    _, force_y, _ = trace(MARKS, y)

    w = N * y * (force_x - force_y - arb(2) / 1000)
    require(w > 0, "positive force separation after both tolerances")
    s = (w + 1).exp()
    b = w * s
    c0 = w * (w + 1)**2
    k = (b + c0).floor().unique_fmpz()
    require(k is not None, "ball must determine a unique integer floor")
    k = int(k)
    fraction = b + c0 - k
    require(arb(".07148") < fraction < arb(".07149"), f"fractional part isolation: {fraction}")
    excess = k - b
    delta = excess / b
    require(0 < delta < arb("1e-410"), "entropy slack range")

    # If U(n,u) >= w and b <= n <= k, then h(w/u) <= delta.
    # On [1/2,2], h(t) = t-1-log(t) >= (t-1)^2/8.
    # Monotonicity outside that interval and the endpoint bounds force t inside.
    radius = arb("1e-203")
    require(delta < arb(1) / 32 and 8 * delta < radius**2, "localization of w/u")
    u_lo = w / (1 + radius)
    u_hi = w / (1 - radius)
    m_lo, m_hi = arb(1) / 1000, arb(1) / 500
    require(m_lo < 1 / (1 + u_hi) and 1 / (1 + u_lo) < m_hi, "maximal Gibbs weight")
    require(1 / b < m_lo / 16, "uniform tail coordinate is small")
    entropy_penalty = 2 * (1 - m_hi) * (m_lo / 16)**2
    require(entropy_penalty > delta, "a large tail coordinate would exhaust entropy slack")

    # Bound the entire rectangle (n,u) using monotonicity of the individual factors.
    require(b > u_hi > u_lo > 0, "positive tail logarithms")
    b0_lo = u_lo**2 * (b / u_hi).log() / (k + u_hi**2)
    b0_hi = u_hi**2 * (k / u_lo).log() / b
    convexity = 2 * arb(8).log() - 3 - 2 * b0_hi
    require(convexity > 0, "strict Jensen convexity through a tail ratio of 1/8")
    lower_margin = s * b0_lo - (u_hi / (1 + u_hi)) * excess / w
    require(lower_margin > arb(".0000744"), "all dimensions through k+1 excluded")

    # One upper level and k+1 copies of a lower level at dimension k+2.
    # At log(s) gap in Ny units, the response difference is strictly large enough.
    c = excess + 1
    ratio = c / s
    upper_margin = c - c0 - (2 * w**2 + 2 * w + 1) * ratio - w * ratio**2
    require(upper_margin > arb(".9285"), "strict two-level force separation at k+2")

    dimension = str(k + 2)
    require(len(dimension) == 421, "dimension has 421 decimal digits")
    return {
        "working_precision_bits": ctx.prec,
        "source_commit": TRACE_COMMIT,
        "N": N,
        "routed_force_x": force_x.str(24),
        "routed_force_x_over_2": force_y.str(24),
        "w": w.str(24),
        "fractional_part_b_plus_c0": fraction.str(24),
        "relative_entropy_slack_bound": delta.str(12),
        "scaled_exclusion_margin": lower_margin.str(16),
        "two_level_polynomial_margin": upper_margin.str(16),
        "minimum_dimension": dimension,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=1690)
    parser.add_argument("--trace-source", type=Path, default=Path(__file__).with_name(TRACE_NAME))
    args = parser.parse_args()
    if args.bits < 1690:
        parser.error("--bits must be at least 1690")
    ctx.prec = args.bits
    print(json.dumps(certify(args.trace_source), indent=2))


if __name__ == "__main__":
    main()
