"""Recompute the pinned Chapter 39 physical mass mixture using directed balls."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import ModuleType
from urllib.request import urlopen

from flint import acb, arb, arb_poly, ctx
from sympy import Poly


UPSTREAM = "de55a9686a50625afd4bd8f6bf9575b09f3d7bc6"
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
SOURCE_DIR = "standalone/ch39-signed-gauge-physical-all-ordinates"
FILES = {
    "replay.py": "067d7ea025d15ca8307b6987367032dd4fbd1178ebe4b2911a5480d2b7e1e6af",
    "zeros.py": "aa3a04f88e0d4fe3212be35898480a8f5e8283f8643ec038e92104faaac6546f",
}
PREFIX_CUTOFF, PREFIX_COUNT = 40_000, 49_395
TAIL_CUTOFF, TOTAL_COUNT = 80_000, 107_614
SUPPORT = (4847, 18139)
PROJECTION = (Fraction(1), -Fraction(109, 268), -Fraction(159, 268))


def load_upstream(pins):
    sources = {}
    for name, digest in FILES.items():
        relative = f"{SOURCE_DIR}/{name}"
        if pins is None:
            with urlopen(f"{RAW}/{UPSTREAM}/{RESEARCH}/{relative}", timeout=30) as response:
                raw = response.read()
        else:
            raw = (pins / UPSTREAM / relative).read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f"Source digest mismatch: {UPSTREAM}:{relative}")
        sources[name] = compile(raw, f"{UPSTREAM}:{relative}", "exec")

    # The checked upstream replay imports the checked zero generator.
    zeros = ModuleType("zeros")
    exec(sources["zeros.py"], vars(zeros))
    sys.modules["zeros"] = zeros
    upstream = {"__name__": "_pinned_replay"}
    exec(sources["replay.py"], upstream)
    return upstream, zeros


def inputs(upstream, pins):
    load = upstream["load"]
    anchor = load(upstream["ANCHOR"], pins)
    selector = load(anchor["SELECTOR"], pins)
    joint = load(anchor["JOINT"], pins)
    regge = load(upstream["REGGE"], pins)
    sources = {name: load(pin, pins) for name, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](sources)
    chord = sources["chords"]
    numerator, denominator = chord["response"](3).as_numer_denom()
    ball = upstream["ball"]
    num, den = [arb_poly([ball(Fraction(x)) for x in reversed(Poly(p, chord["U"]).all_coeffs())])
                for p in (numerator, denominator)]
    assert regge["MP"] == "1.22089e19"
    assert Fraction(3, 4) - Fraction(23, 67) == -PROJECTION[1]
    assert sum(PROJECTION) == 0
    # At fixed central inputs log(v/g_low) = const - (1+63/67) z,
    # with z = const - (804/42) log(epsilon).
    assert (1 + Fraction(63, 67)) * Fraction(804, 42) == Fraction(260, 7)
    factor = 4 * arb.pi() / (3 * arb(5).sqrt() * arb(regge["MP"])**2)
    mass_factor = (4 * arb.pi()).sqrt()
    shift = ball(upstream["SHIFT"])
    eps_low = gauge.epsilon_at(1 - Fraction(2, 4 * 14**2 + 1))
    eps_range = eps_low.union(gauge.epsilon[1])
    max_v, _, _, _, _, r, sigma = anchor["matching_inputs"](
        gauge, eps_range, joint["L"], joint["W"])

    def reference(gamma):
        u = 1 - 2 / (4 * gamma**2 + 1)
        epsilon = num(u) / den(u)
        g, _, time = gauge.high_side(epsilon)
        v = 1000 * time.exp()
        b = factor * (v / g)**2 * (gamma**2 + shift)
        return b, v * mass_factor

    terms, quadratic, linear = anchor["fixed_cubic"](selector, sources["graph"], sources["shell"]["Shell"](sources["graph"]))
    assert tuple(terms) == upstream["CHARGES"] == (-4, 6, 1)
    angles = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    freqs = [angle - angles[0] for angle in angles[1:]]
    return selector, terms, quadratic, linear, freqs, reference, max_v * mass_factor, r + 3 * sigma / 4


def phases(charge, gamma, freqs):
    return tuple(acb(0, charge * gamma * freq).exp() for freq in freqs)


def ordinate_boxes(zeros):
    assert zeros.HEIGHT == PREFIX_CUTOFF and zeros.COUNT == PREFIX_COUNT
    count, previous = 0, arb(14)
    for first, rows in zeros.ordinate_blocks():
        assert first == count + 1
        for endpoints in rows:
            gamma = zeros.height_box(*endpoints)
            assert previous < gamma < PREFIX_CUTOFF
            count += 1
            previous = gamma
            yield count, gamma
    assert count == PREFIX_COUNT


def extra_ordinate_boxes(zeros):
    with ctx.workprec(96):
        zeros.count_at(arb(TAIL_CUTOFF), TOTAL_COUNT)
        zeros.count_at(arb(TAIL_CUTOFF) + arb(1) / 1024, TOTAL_COUNT)
    previous = arb(PREFIX_CUTOFF)
    for start in range(PREFIX_COUNT + 1, TOTAL_COUNT + 1, zeros.BLOCK):
        with ctx.workprec(96):
            size = min(zeros.BLOCK, TOTAL_COUNT - start + 1)
            roots = acb.zeta_zeros(start, size)
            assert len(roots) == size
            block = []
            for ordinal, zero in enumerate(roots, start):
                assert zero.real == arb(1) / 2 and zero.imag.is_finite()
                gamma = zeros.height_box(*zeros.ticks(zero.imag))
                assert gamma.contains(zero.imag) and previous < gamma < TAIL_CUTOFF
                if not block:
                    separator = ((previous.upper() + gamma.lower()) / 2).mid()
                    assert previous < separator < gamma
                    zeros.count_at(separator, start - 1)
                previous = gamma
                block.append((ordinal, gamma))
        yield from block


def projected_log(logs):
    return sum(value * weight.numerator / weight.denominator
               for value, weight in zip(logs, PROJECTION, strict=True))


def witness(ordinal, original, selector, terms, quadratic, linear, freqs, reference):
    gamma = acb.zeta_zero(ordinal)
    assert gamma.real == arb(1)/2 and original.contains(gamma.imag)
    gamma = gamma.imag
    b, ceiling = reference(gamma)
    selector["SPECTRAL_PLACES"] = 18
    unit = 10**selector["SPECTRAL_PLACES"]
    eigenvalues = []
    for q, matrix_terms in terms.items():
        third, second, first = selector["differences"](matrix_terms, *phases(q, gamma, freqs))
        result, _ = selector["positive_spectrum"](third + quadratic*second + linear*first)
        eigenvalues.append([(arb(int(lo))/unit).union(arb(int(hi))/unit)
                            for lo, hi in (row["ticks"] for row in result["positive_eigenvalue_brackets"])])
    lambdas = [eigenvalue for sector in eigenvalues for eigenvalue in sector]
    smallest = min(lambdas, key=lambda x: x.lower())
    largest = max(lambdas, key=lambda x: x.upper())
    assert all(smallest is value or smallest < value for value in lambdas)
    assert all(largest is value or largest > value for value in lambdas)
    lower_s = 1000 / smallest
    upper_s = ceiling / largest
    # Round to the nearest integer GeV after balancing the two log margins.
    s = int(((lower_s * upper_s).sqrt().mid() + arb(1)/2).floor().unique_fmpz())
    assert lower_s < s < upper_s
    masses = [s * eigenvalue for eigenvalue in lambdas]
    assert all(1000 < mass < ceiling for mass in masses)
    f = projected_log(sum(lam.log() for lam in sector) / 3 for sector in eigenvalues)
    return b, f, gamma, ceiling, lower_s, upper_s, s, masses


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs at <commit>/<research-relative path>")
    args = parser.parse_args()

    ctx.prec, ctx.threads = 224, 1
    upstream, zeros = load_upstream(args.pins)
    setup = inputs(upstream, args.pins)
    selector, terms, quadratic, linear, freqs, reference, ceiling, target = setup
    determinants = [upstream["KrylovDeterminant"](row) for row in terms.values()]
    points, boxes = {}, {}
    last_b = arb(0)

    def measure(ordinal, gamma, b):
        assert last_b < b
        absolute = [abs(det.evaluate(*phases(q, gamma, freqs)))
                    for q, det in zip(terms, determinants, strict=True)]
        assert all(value > 0 for value in absolute), ordinal
        if ordinal in SUPPORT:
            for q, det_value in zip(terms, absolute, strict=True):
                direct = abs(upstream["full_det"](selector, terms[q], *phases(q, gamma, freqs)))
                assert direct > 0 and direct.overlaps(det_value), (ordinal, q)
        return b, projected_log(value.log() / 3 for value in absolute)

    for ordinal, gamma in ordinate_boxes(zeros):
        b, _ = reference(gamma)
        points[ordinal] = measure(ordinal, gamma, b)
        boxes[ordinal] = gamma
        last_b = b
    left, right = SUPPORT
    high = sorted(points, key=lambda n: points[n][1].upper(), reverse=True)[:3]
    assert all(points[a][1] > points[b][1] for a, b in zip(high, high[1:]))
    assert all(points[high[-1]][1] > f for n, (_, f) in points.items() if n not in high)
    witnesses = {}
    for n in sorted({104, 18139, left, right, *high}):
        data = witness(n, boxes[n], selector, terms, quadratic, linear, freqs, reference)
        assert data[0].overlaps(points[n][0]) and data[1].overlaps(points[n][1])
        witnesses[n] = data
    b1, f1 = witnesses[left][:2]
    b2, f2 = witnesses[right][:2]
    assert b1 < 1 < b2
    slope = (f2-f1)/(b2-b1)
    intercept = f1 - slope*(b1-1)
    assert slope > 0

    def slack_at(b, f):
        return intercept + slope*(b-1) - f

    slack, nearest = min(
        ((slack_at(b, f), n) for n, (b, f) in points.items() if n not in (left, right)),
        key=lambda row: row[0].lower(),
    )
    assert slack > 0, (nearest, slack)
    first = PREFIX_COUNT + 1
    extra_max = None
    extra_min = None
    last = first-1
    for ordinal, gamma in extra_ordinate_boxes(zeros):
        b, _ = reference(gamma)
        b, f = measure(ordinal, gamma, b)
        last_b, last = b, ordinal
        margin = slack_at(b, f)
        assert margin > 0, (ordinal, margin)
        if extra_min is None or margin.lower() < extra_min[1].lower():
            extra_min = ordinal, margin
        if extra_max is None or f.upper() > extra_max[1].upper():
            extra_max = ordinal, f
    assert last == TOTAL_COUNT
    assert extra_max[1].upper() < f2.lower()
    tail_b, _ = reference(arb(TAIL_CUTOFF))
    mass_cap = (ceiling/1000).log()
    tail_line = intercept + slope*(tail_b-1)
    assert tail_line > mass_cap
    newton_cap = upstream["ball"](upstream["NEWTON_TOL"])
    unit_mean_gap = target - intercept
    newton_gap = unit_mean_gap - slope * newton_cap
    assert unit_mean_gap > arb("4.01104") and newton_gap > arb("4.01103")
    enc = upstream["enclosure"]
    w_right = (1-b1)/(b2-b1)
    w_left = 1-w_right
    assert 0 < w_left < 1 and 0 < w_right < 1
    assert (w_left*b1 + w_right*b2).contains(1)
    assert (w_left*f1 + w_right*f2).overlaps(intercept)
    b104, f104 = witnesses[104][:2]
    w104 = (b2-1)/(b2-b104)
    assert 0 < w104 < 1
    result = {
        "evidence": "conditional written proof with directed Arb enclosures",
        "ordinals_checked_through_height": {PREFIX_CUTOFF: first-1, TAIL_CUTOFF: last},
        "support_ordinals": [left, right],
        "weights_ticks_1e-12": [enc(w_left, 12), enc(w_right, 12)],
        "maximum_E_f_ticks_1e-10": enc(intercept, 10),
        "supporting_slope_ticks_1e-10": enc(slope, 10),
        "prefix_minimum_slack_ordinal": nearest,
        "prefix_minimum_slack_ticks_1e-8": enc(slack),
        "extension_smallest_slack_lower_endpoint_ordinal": extra_min[0],
        "extension_slack_uniform_lower_bound_ticks_1e-8": enc(extra_min[1])[0],
        "extension_largest_f_upper_endpoint_ordinal": extra_max[0],
        "extension_f_uniform_upper_bound_ticks_1e-8": enc(extra_max[1])[1],
        "mass_log_cap_ticks_1e-8": enc(mass_cap),
        "tail_supporting_line_at_cutoff_ticks_1e-8": enc(tail_line),
        "target_pair_ticks_1e-8": enc(target),
        "projected_mean_gauge_gap_strict_lower_bound_ticks_1e-8": enc(unit_mean_gap)[0],
        "projected_mean_gauge_gap_at_Newton_cap_strict_lower_bound_ticks_1e-8": enc(newton_gap)[0],
        "largest_prefix_f_ordinals_in_order": high,
        "comparison_mixture_104_and_right": {
            "weights_ticks_1e-12": [enc(w104, 12), enc(1-w104, 12)],
            "E_f_ticks_1e-10": enc(w104*f104 + (1-w104)*f2, 10),
        },
        "charge_order": list(terms),
        "mass_margin_definition": ["log(m / 1000 GeV)", "log(sqrt(4*pi) * v / m)"],
        "mass_witnesses": {},
        "original_unification_questions_solved": 0,
    }
    for n, (b, f, gamma, ceiling_n, lo, hi, s, masses) in witnesses.items():
        result["mass_witnesses"][n] = {
            "height_ticks_1e-12": enc(gamma, 12),
            "b_ticks_1e-12": enc(b, 12),
            "f_ticks_1e-10": enc(f, 10),
            "ceiling_GeV": enc(ceiling_n, 0),
            "admissible_s_open_interval_endpoint_boxes_GeV": [enc(lo, 0), enc(hi, 0)],
            "s_GeV": s,
            "masses_GeV_ticks_1e-3": [enc(m, 3) for m in masses],
            "log_margin_pairs_ticks_1e-8": [
                [enc((m/1000).log()), enc((ceiling_n/m).log())] for m in masses
            ],
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
