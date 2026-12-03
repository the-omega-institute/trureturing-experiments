"""Certify a bound on the middle charge after subtracting any log-linear charge scaling."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path

from flint import acb, arb, ctx
from replay import MEAN_CAP, read_source


def check(source, pins, blocks):
    a = arb(4).log() / arb(6).log()
    t = a + source.ball(Fraction(23, 67))
    absolute = source.load(source.ANCHOR, pins)
    joint = source.load(absolute["JOINT"], pins)
    gauge = joint["Gauge"]({name: source.load(pin, pins) for name, pin in joint["PINS"].items()})
    selector, terms, _, limits, tail, window = source.gauge_inputs(pins)
    assert source.ball(Fraction(window["model"]["absolute_induced_Newton_cap_enclosure"][1], 10**15)) < source.ball(MEAN_CAP - 1)
    dets = [source.KrylovDeterminant(term) for term in terms]

    def target(start):
        e = gauge.epsilon_at(1 - Fraction(2, 4 * start**2 + 1)).union(gauge.epsilon[1])
        _, _, _, _, _, r, sigma = absolute["matching_inputs"](gauge, e, joint["L"], joint["W"])
        return r + t*sigma

    target_finite = target(14)
    mean_cap = source.ball(MEAN_CAP)
    shift = source.ball(source.SHIFT)
    angles = [(1 - arb(d)/1734).acos() for d in (244, 724, 804)]
    frequencies = [theta - angles[0] for theta in angles[1:]]
    tail_margin = target(source.HEIGHT) - tail[2]*67/90 + tail[1]*(source.HEIGHT**2 + shift) - mean_cap
    floor = arb(5)/2
    assert tail_margin > floor
    minimum = None
    smallest_other = None
    seen = 0
    for first, rows in blocks:
        assert first == seen + 1
        for ordinal, pair in enumerate(rows, first):
            gamma = source.height_box(*pair)
            logs = []
            for q, det, ts in zip(source.CHARGES, dets, terms, strict=True):
                z, w = [acb(0, q*gamma*freq).exp() for freq in frequencies]
                value = det.evaluate(z,w)
                if ordinal in (1, 6001, source.COUNT):
                    assert (value-source.full_det(selector, ts, z, w)).contains(0)
                assert abs(value) > 0
                logs.append(abs(value).log()/3)
            x,e,c = logs
            margin = target_finite - (x-a*e-(1-a)*c) + limits[1]*(gamma**2+shift) - mean_cap
            assert margin > floor, ordinal
            if minimum is None or margin.lower() < minimum[1].lower():
                if minimum is not None:
                    smallest_other = minimum[1].lower()
                minimum = ordinal, margin
            elif smallest_other is None or margin.lower() < smallest_other:
                smallest_other = margin.lower()
        seen += len(rows)
    assert seen == source.COUNT and minimum[0] == 6001
    assert smallest_other > minimum[1] and tail_margin > minimum[1]
    norm = sum(abs(arb(l)/804 - t*w/12) for l,w in zip(joint["L"],joint["W"],strict=True))
    assert floor/norm > arb("1.23")
    # Ratio for one positive quadratic denominator 1+y*q^2 at q=1,4,6.
    y = (35*a-15)/(540-560*a)
    log_excess = a*(1+36*y).log() + (1-a)*(1+y).log() - (1+16*y).log()
    assert 35*a-15 > 0 and 560*a-540 < 0
    assert 10*log_excess < floor < 11*log_excess
    assert (floor-10*log_excess)/norm > arb("0.0125")
    enc = source.enclosure
    return {"height_cut":source.HEIGHT,"positive_ordinates":seen,"weight_log4_over_log6":enc(a),
            "interval_tick":"1e-8","finite_minimum_ordinal":minimum[0],"finite_minimum":enc(minimum[1]),
            "smallest_other_lower_endpoint":enc(smallest_other),"physical_tail_bound":enc(tail_margin),
            "uniform_strict_margin":"5/2","projection_l1":enc(norm),"log_convex_component_floor":enc(floor/norm),
            "one_denominator_maximum_location":enc(y),"one_denominator_maximum_log_excess":enc(log_excess),
            "ten_denominator_component_floor":enc((floor-10*log_excess)/norm),
            "minimum_denominator_count_not_excluded_by_this_test":11}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The interval checks require Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--pins", type=Path)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    ref = read_source(args.source)
    print(json.dumps(check(ref, args.pins, ref.ordinate_blocks()), indent=2))
