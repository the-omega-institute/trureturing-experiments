"""Exact closed x2 cover at trial 1429/100. See wide-tail.md."""

import json
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path

CANONICAL_SHA256 = "b0b2f1d0921d437520ada91c0fab8f6e35d0b0b4823049cd163f26edebb3041e"

if not __debug__:
    raise SystemExit("Run with assertions enabled")

# Evaluate the exact bytes that were hashed, without writing a bytecode cache.
canonical_path = Path(__file__).with_name("replay.py")
canonical_bytes = canonical_path.read_bytes()
if sha256(canonical_bytes).hexdigest() != CANONICAL_SHA256:
    raise SystemExit("Unexpected canonical marginal-cap replay.py SHA-256")
canonical = {"__name__": "canonical_marginal_cap"}
exec(compile(canonical_bytes, str(canonical_path), "exec"), canonical)
M, TRIAL, K, BETA, FIFTH = (canonical[key] for key in ("M", "TRIAL", "K", "BETA", "FIFTH"))
budget, defect, elementary, intervals, pooled_cap, rectangle, roots, score = (
    canonical[key] for key in (
        "budget", "defect", "elementary", "intervals", "pooled_cap", "rectangle", "roots", "score"
    )
)

Y = Q(59, 200), Q(61, 200)
Z = Q(11, 200), Q(13, 200)
TAIL = Q(3, 25), Q(137, 1000)
LOW_JOIN, HIGH_JOIN = Q(9921, 10000), Q(1991, 2000)
LOW_PANELS = (
    (Q(".96"), Q(".99"), (".018", ".027", ".04", ".065", ".1", ".2")),
    (Q(".99"), Q(".992"), (".022", ".025", ".027", ".032", ".04", ".05", ".065", ".08", ".1", ".15", ".2")),
    (Q(".992"), LOW_JOIN, (".022", ".025", ".027", ".032", ".04", ".05", ".065", ".08", ".1", ".15", ".2")),
)
MIDDLE_RADII = tuple(map(Q, (".04", ".065", ".10", ".15", ".20", ".25")))
BISECTION_SCALES = (1, 2, 90, 90, 3, 3)


def score_bounds(y, z_low, top1, top2, fourth, fifth):
    """Upper bounds on Haar slack and the marginal radicand at zero derivative credit."""
    def packet(lat):
        squares = (top1, top2, M - lat + z_low - top1 - top2 - fourth - fifth, fourth, fifth)
        assert 1 >= squares[0] >= squares[1] >= squares[2] >= squares[3] >= squares[4] >= 0
        return squares

    slope = 2 * (top1 + top2 + fourth + fifth) - 4 + K * elementary(
        (top1, top2, fourth, fifth), 3
    )
    assert slope > 0
    lo, hi = y
    low_score, high_score = score(packet(lo)), score(packet(hi))
    assert low_score - high_score == slope * (hi - lo)
    vertex = min(hi, max(lo, Q(12, 25) * slope))
    slack = budget(vertex) - low_score + slope * (vertex - lo)
    radicand = Q(3, 2) * hi**2 + Q(18, 25) * (budget(hi) - high_score)
    return slack, radicand


def restrict_order(cell):
    y, z, (a, b), (r, s), (f, g), (p, q) = cell
    if b < r or g < p:
        return None
    return y, z, (max(a, r), b), (r, min(s, b)), (max(f, p), g), (p, min(q, g))


def spectra(cell):
    y, z, (a, b), (r, s), (f, g), (p, q) = cell
    lower = (a, r, M - y[1] + z[0] - b - s - g - q, f, p)
    upper = (b, s, M - y[0] + z[1] - a - r - f - p, g, q)
    assert 1 >= a >= r >= lower[2] >= f >= p > 0
    assert lower[2] <= upper[2] <= 1
    return lower, upper


def mass_caps(lower):
    a, r, *tails = lower
    pair = min(rectangle(a, r, True), 2 * (2 - a - r))
    cross = tuple(rectangle(a, x, True) + rectangle(r, x, True) for x in tails)
    return pair, *cross


def even_derivative(lo, hi, caps, radii):
    """R421 weighted derivative floor, with the canonical capped mass dual."""
    a, r, t, f, g = lo
    omega = a * r * g
    weights = (prod(lo[2:]), r * f * g, r * t * g, r * t * f)
    assert all(0 <= w <= omega for w in weights)
    savings = tuple(omega - w for w in weights)
    base = omega * (TRIAL - 5) + sum(w * (1 - x) for w, x in zip(weights[1:], hi[2:], strict=True))
    derivative = max(0, base - sum(v * cap for v, cap in zip(savings, caps, strict=True)))
    d_max = 2 - a - r
    for h in radii:
        a_to_r = (1 + h + a) / (2 * (1 + h - r))
        r_to_a = (1 + h + r) / (2 * (1 + h - a))
        pair_cost = a_to_r + r_to_a
        cross_costs = tuple((1 + h + r) / (2 * (1 + h - x)) for x in lo[2:])
        pooled = 8 + 4 * d_max / h
        derivative = max(derivative, base - pooled_cap(savings, (pair_cost, *cross_costs), caps, pooled))
    return derivative, base, savings


def charged_tail(lo, k, *, strengthened):
    a, r, *tails = lo
    h = k**2 - 1
    rho = roots(tails[-1])[0] / k
    if strengthened:
        factor = 3 + (roots(1 + rho**2)[1] - rho)**2
    else:
        factor = 3 + 1 / (1 + 2 * rho)
    costs = tuple(k * (k + roots(r)[0]) / (2 * (k**2 - x)) for x in tails)
    return costs, factor * (2 + (2 - a - r) / h)


def charged_upper(caps, costs, energy):
    return 2 + caps[0] + pooled_cap((Q(1, 2),) * 3, costs, caps[1:], energy)


def comparison(slack, radicand, derivative, upper_trace):
    credit = BETA * derivative
    if slack < credit:
        label = "score" if credit == 0 else "derivative"
        return label, credit - slack
    radicand -= Q(18, 25) * credit
    deficit = 2 * M - upper_trace
    gap = deficit**2 - radicand
    if deficit > 0 and gap > 0:
        return "marginal", gap
    return None, gap


def low_cell(cell, radii):
    lo, hi = spectra(cell)
    slack, _ = score_bounds(cell[0], cell[1][0], *hi[:2], *lo[3:])
    if slack < 0:
        return "score", -slack
    derivative, _, _ = even_derivative(lo, hi, mass_caps(lo), radii)
    gap = BETA * derivative - slack
    return ("derivative" if gap > 0 else None), gap


def low_panel(start, stop, radii):
    stack = [((Y, Z, (start, Q(1)), (start, stop), TAIL, TAIL), 0)]
    counts = Counter()
    while stack:
        box, depth = stack.pop()
        cell = restrict_order(box)
        if cell is None:
            counts["order"] += 1
            continue
        label, gap = low_cell(cell, radii)
        if label is not None:
            assert gap > 0
            counts[label] += 1
            continue
        assert depth < 47, (box, gap)
        axis = max(range(6), key=lambda j: (box[j][1] - box[j][0]) * BISECTION_SCALES[j])
        lo, hi = box[axis]
        assert lo < hi
        mid = (lo + hi) / 2
        for half in ((mid, hi), (lo, mid)):
            stack.append((box[:axis] + (half,) + box[axis+1:], depth + 1))
    return dict(counts)


def middle_cell(heads):
    cell = (Y, Z, heads, (LOW_JOIN, HIGH_JOIN), TAIL, TAIL)
    lo, hi = spectra(cell)
    slack, radicand = score_bounds(Y, Z[0], *hi[:2], *lo[3:])
    caps = mass_caps(lo)
    derivative, base, savings = even_derivative(lo, hi, caps, MIDDLE_RADII)
    costs, energy = charged_tail(lo, Q(211, 200), strengthened=True)
    derivative = max(derivative, base - savings[0] * caps[0] - pooled_cap(savings[1:], costs, caps[1:], energy))
    return comparison(slack, radicand, derivative, charged_upper(caps, costs, energy))


def high_cover():
    count = 0
    minimum = None
    for y, z, fourth, fifth in product(intervals(Y, 8), intervals(Z, 8), intervals(TAIL, 8), intervals(TAIL, 8)):
        cell = restrict_order((y, z, (HIGH_JOIN, Q(1)), (HIGH_JOIN, Q(1)), fourth, fifth))
        if cell is None:
            continue
        lo, hi = spectra(cell)
        _, radicand = score_bounds(y, z[0], *hi[:2], *lo[3:])
        costs, energy = charged_tail(lo, Q(21, 20), strengthened=False)
        deficit = 2 * M - charged_upper(mass_caps(lo), costs, energy)
        gap = deficit - roots(radicand)[1]
        assert gap > Q(14, 100000) and deficit > 0
        assert deficit**2 - radicand > Q(11, 100000)
        minimum = gap if minimum is None else min(minimum, gap)
        count += 1
    assert count == 2752
    return count, minimum


def main():
    assert min(defect((1,) * j + (FIFTH,) * (5 - j)) for j in range(6)) > budget(Y[0])
    for j in range(6):
        vertex = (1,) * j + (0,) * (5 - j)
        assert defect(vertex) >= 2 * elementary(vertex, 4) - 4 * elementary(vertex, 5)
    score_cutoff = LOW_PANELS[0][0]
    slack, _ = score_bounds(Y, Z[0], Q(1), score_cutoff, TAIL[0], TAIL[0])
    assert slack < 0
    assert all(left[1] == right[0] for left, right in zip(LOW_PANELS, LOW_PANELS[1:]))
    assert LOW_PANELS[-1][1] == LOW_JOIN < HIGH_JOIN < 1
    low = [low_panel(start, stop, tuple(map(Q, radii))) for start, stop, radii in LOW_PANELS]
    split = (LOW_JOIN + 1) / 2
    lower_label, lower_gap = middle_cell((LOW_JOIN, split))
    upper_label, upper_gap = middle_cell((split, Q(1)))
    assert lower_label == "derivative" and lower_gap > Q(1, 1000)
    assert upper_label == "marginal" and upper_gap > Q(9, 500)
    high_count, high_gap = high_cover()
    print(json.dumps({
        "closed_x2_cover": ((0, LOW_JOIN), (LOW_JOIN, HIGH_JOIN), (HIGH_JOIN, 1)),
        "r421": {"score_gap": -slack, "panel_leaf_counts": low},
        "r424": {"x1_split": split, "haar_gap": lower_gap, "squared_trace_gap": upper_gap},
        "r422": {"cells": high_count, "trace_gap": high_gap},
    }, default=str, sort_keys=True))


if __name__ == "__main__":
    main()
