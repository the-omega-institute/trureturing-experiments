"""Certify the (342,-295) coefficients of the unit shell trace and its normalized trace."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, gcd, isqrt
from pathlib import Path
from runpy import run_path

MODEL_PIN = "69c3f377f149f229e72fe2b2f954897c12823cca"
SOURCE = "ch39-shell-clock-holonomy.py"
MODEL_INPUTS = {SOURCE: "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"}

INNER = (6, 7, 8)
NEUTRAL = (0, 0)
INCOMING = (1, 0)
TAGGED = (0, -1)
PAIRS, TAGS = 342, 295
NEUTRAL_STEPS = PAIRS - TAGS
LENGTH = 2 * PAIRS


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - 3 * b * d, a * d + b * c


def tight_graph(edges):
    degrees = Counter(source for source, _ in edges)
    tight = {}
    for (source, target), (first, second, ray) in edges.items():
        budget = 1 + (target in INNER) - (source in INNER)
        assert 2 * first <= budget and 2 * second <= budget
        if 2 * first != budget:
            continue
        charge = first, second
        if charge != INCOMING:
            assert source in INNER and target not in INNER
            assert charge in (NEUTRAL, TAGGED)
        else:
            assert source not in INNER and target in INNER
        tight[source, target] = charge, ray

    # Every outer vertex on a saturated closed walk has a saturated edge into INNER.
    outer = {source for (source, _), (charge, _) in tight.items() if charge == INCOMING}
    assert outer == set(range(6))
    active = {*INNER, *outer}
    tight = {(i, j): entry for (i, j), entry in tight.items() if {i, j} <= active}
    assert len(tight) == 18
    assert {degrees[i] for i in INNER} == {18}
    assert {degrees[i] for i in outer} == {10}
    return degrees, outer, tight


def check_transfer(tight, outer):
    norms = {NEUTRAL: 51987, INCOMING: 903, TAGGED: 4773}
    for charge, (a, b) in tight.values():
        assert a * a + 3 * b * b == norms[charge]
    # The direct two-edge integer products differ from the primitive numerators
    # by the displayed positive factors. The corresponding norms agree.
    bases = {NEUTRAL: (53, 2, 129, 2821), TAGGED: (16, -1, 129, 259)}
    for charge, (real, imag, factor, norm) in bases.items():
        assert norms[charge] * norms[INCOMING] == factor**2 * norm
        assert real**2 + 3 * imag**2 == norm
        got = {}
        for i in INNER:
            for j in INNER:
                for o in outer:
                    back = tight.get((i, o))
                    entry = tight.get((o, j))
                    if back is None or entry is None or back[0] != charge or entry[0] != INCOMING:
                        continue
                    assert (i, j) not in got
                    got[i, j] = multiply(back[1], entry[1])
        expected = {}
        for k, i in enumerate(INNER):
            expected[i, INNER[(k + 1) % 3]] = factor * real, factor * imag
            expected[i, INNER[(k - 1) % 3]] = factor * real, -factor * imag
        assert got == expected
    return bases


def directed_trace(tight, starts, flat=False):
    """Count both starting parities directly on directed edges with integer weights."""
    outgoing = defaultdict(list)
    for (i, j), (charge, ray) in tight.items():
        outgoing[i].append((j, int(charge == NEUTRAL), (1, 0) if flat else ray))
    inner_sum = (0, 0)
    outer_sum = (0, 0)
    for root in starts:
        at = {(root, 0): (1, 0)}
        root_is_inner = root in INNER
        for step in range(1, LENGTH + 1):
            after = {}
            returns = (step + root_is_inner) // 2
            lower = max(0, returns - TAGS)
            for (i, neutral), value in at.items():
                for j, increment, ray in outgoing[i]:
                    count = neutral + increment
                    if lower <= count <= NEUTRAL_STEPS:
                        u, v = multiply(value, ray)
                        a, b = after.get((j, count), (0, 0))
                        after[j, count] = a + u, b + v
            at = after
        a, b = at[root, NEUTRAL_STEPS]
        if root_is_inner:
            inner_sum = inner_sum[0] + a, inner_sum[1] + b
        else:
            outer_sum = outer_sum[0] + a, outer_sum[1] + b
    return inner_sum, outer_sum


def enclose(numerator, denominator, radicand, left, right):
    # Both comparisons become integer comparisons after squaring positive sides.
    square = denominator**2 * radicand
    assert 0 < left < right
    assert left.numerator**2 * square < (numerator * left.denominator)**2
    assert (numerator * right.denominator)**2 < right.numerator**2 * square


def certify_frequency():
    # Use the positive half-angle formula and alternating arctangent series.
    def atan_partial(x, terms):
        return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms))

    scale = 10**24
    angles = {}
    for chord in (244, 724, 804):
        lower = isqrt(chord * scale**2 // (3468 - chord))
        angles[chord] = (
            2 * atan_partial(Fraction(lower, scale), 32),
            2 * atan_partial(Fraction(lower + 1, scale), 33),
        )

    # log(19) = 4 log(2) + log(19/16). The positive log-series tail is
    # bounded by the first omitted numerator times a geometric sum.
    log_lower = log_upper = Fraction()
    for weight, x in ((4, Fraction(1, 3)), (1, Fraction(3, 35))):
        partial = 2 * sum(x**(2*k+1) / (2*k+1) for k in range(32))
        log_lower += weight * partial
        log_upper += weight * (partial + 2*x**65 / (65 * (1 - x*x)))

    weights = ((724, PAIRS), (804, -TAGS), (244, TAGS - PAIRS))
    lower = sum(weight * angles[chord][int(weight < 0)] for chord, weight in weights) - log_upper
    upper = sum(weight * angles[chord][int(weight > 0)] for chord, weight in weights) - log_lower
    assert Fraction("0.000037720006") < lower < upper < Fraction("0.000037720007")
    assert 4096 * upper < Fraction("0.154502")
    return ["0.000037720006", "0.000037720007"]


def certificate():
    source = Path(__file__).with_name(SOURCE)
    if sha256(source.read_bytes()).hexdigest() != MODEL_INPUTS[SOURCE]:
        raise ValueError("pinned shell input changed")
    shell = run_path(str(source))
    sites, edges, _ = shell["build"]()
    assert len(sites) == 19 and len(edges) == 270 and gcd(PAIRS, TAGS) == 1
    degrees, outer, tight = tight_graph(edges)
    bases = check_transfer(tight, outer)
    starts = sorted(outer | set(INNER))

    # Eigenvalues of the two integer circulants in the basis 1, zeta, zeta^2.
    eigenvalues = [(2*a, -a-3*b, -a+3*b) for a, b, _, _ in bases.values()]
    trace_numerator = sum(a**NEUTRAL_STEPS * b**TAGS for a, b in zip(*eigenvalues))
    inner_numerator = comb(PAIRS, NEUTRAL_STEPS) * trace_numerator
    expected_ray_sum = inner_numerator * 129**PAIRS, 0
    assert directed_trace(tight, starts) == (expected_ray_sum, expected_ray_sum)

    flat_inner = comb(PAIRS, NEUTRAL_STEPS) * (2**PAIRS + 2)
    assert directed_trace(tight, starts, flat=True) == ((flat_inner, 0), (flat_inner, 0))

    norm_neutral, norm_tagged = (entry[3] for entry in bases.values())
    radicand = 13 * 31 * 37
    assert norm_neutral * norm_tagged == 7**2 * radicand
    raw_denominator = 7 * norm_neutral**(NEUTRAL_STEPS // 2) * norm_tagged**(TAGS // 2)
    degree_divisor = len(sites) * (degrees[INNER[0]] * degrees[min(outer)])**PAIRS
    unnormalized = Fraction(2 * inner_numerator, raw_denominator)
    normalized = unnormalized / degree_divisor
    intervals = (("5.13419e160", "5.13420e160"), ("1.34437e-612", "1.34438e-612"))
    for value, (left, right) in zip((unnormalized, normalized), intervals):
        enclose(value.numerator, value.denominator, radicand, Fraction(left), Fraction(right))
    flat_normalized = Fraction(2 * flat_inner, degree_divisor)

    return {
        "source": MODEL_PIN,
        "address": [PAIRS, -TAGS],
        "shortest_edges": LENGTH,
        "frequency_error_interval_vs_log19": certify_frequency(),
        "inner_vertex_order": INNER,
        "active_outer_vertices": sorted(outer),
        "inner_degree": degrees[INNER[0]],
        "outer_degree": degrees[min(outer)],
        "two_step_circulants": {
            name: {"forward_ray": entry[:2], "norm": entry[3], "integer_eigenvalues": values}
            for name, entry, values in zip(("neutral", "minus_804"), bases.values(), eigenvalues)
        },
        "coefficient_convention": "Each rational below multiplies 1/sqrt(radicand).",
        "radicand": radicand,
        "raw_coefficient": [str(unnormalized.numerator), str(unnormalized.denominator)],
        "normalized_coefficient": [str(normalized.numerator), str(normalized.denominator)],
        "coefficient_intervals": intervals,
        "normalized_divisor": "19 * 180^342",
        "directed_edge_replay": {
            "integer_ray_sum_for_each_start_parity": str(expected_ray_sum[0]),
            "imaginary_ray_sum_for_each_start_parity": expected_ray_sum[1],
            "raw_count_if_berry_factors_are_set_to_one": str(2 * flat_inner),
            "normalized_count_if_berry_factors_are_set_to_one": [
                str(flat_normalized.numerator), str(flat_normalized.denominator)
            ],
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(certificate(), indent=2))
