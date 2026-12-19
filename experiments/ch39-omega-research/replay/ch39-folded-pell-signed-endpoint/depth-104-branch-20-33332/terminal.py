"""Independent terminal arithmetic for explicit words only."""
from fractions import Fraction as Q


def screen(word, terminal_tag, tau, exact_j, threshold, chart):
    assert chart.follow(word) == terminal_tag
    lower, upper = tau
    box = chart.I.make
    retention = box(1 - upper, 1 - lower)
    e = box(lower / (2 - lower), upper / (2 - upper))
    ratio = box(Q(3, 4))
    transverse = (box(0),) * 3
    for row in word:
        gain, transverse, *_ = chart.row_data(row, ratio, transverse, retention, e)
        ratio *= gain
    k, t, _ = transverse
    normalization = (1-k) / (1+t).sq()
    direct = 4*(1+ratio).sq() / (1+ratio.sq()) * normalization
    factor = 8 - 4*(ratio - 1).sq() / (1 + ratio.sq())
    regrouped = factor * normalization

    # Both expressions enclose the same terminal score.
    enclosure = chart.intersect(direct, regrouped)
    r_lo, r_hi = chart.as_bounds(ratio)
    h_lo, h_hi = chart.as_bounds(enclosure)
    ratio_gap = max(exact_j[0] - r_hi, r_lo - exact_j[1])
    score_margin = threshold - h_hi
    return {
        "word": word,
        "terminal_tag": terminal_tag,
        "ratio": list(map(str, (r_lo, r_hi))),
        "direct_score": list(map(str, chart.as_bounds(direct))),
        "regrouped_score": list(map(str, chart.as_bounds(regrouped))),
        "score_intersection": list(map(str, (h_lo, h_hi))),
        "exact_J_separation": str(ratio_gap),
        "threshold_minus_score_upper": str(score_margin),
        "excludes_strict_excess": ratio_gap > 0 or score_margin >= 0,
    }
