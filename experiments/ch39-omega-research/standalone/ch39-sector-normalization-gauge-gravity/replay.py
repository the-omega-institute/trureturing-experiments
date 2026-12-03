"""Enclose the sector normalization required by the common shell gauge and gravity model."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import ModuleType
from urllib.request import urlopen

from flint import acb, arb, ctx

SOURCE_COMMIT = "de55a9686a50625afd4bd8f6bf9575b09f3d7bc6"
SOURCE_DIR = "experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates"
SOURCE_HASHES = {
    "zeros": "aa3a04f88e0d4fe3212be35898480a8f5e8283f8643ec038e92104faaac6546f",
    "replay": "067d7ea025d15ca8307b6987367032dd4fbd1178ebe4b2911a5480d2b7e1e6af",
}
SECTOR_WEIGHT = Fraction(4, 9)
SLOPE = Fraction(13, 15)
MEAN_CAP = Fraction(100_000_044, 100_000_000)
PUBLISHED_FLOOR = Fraction(38755, 10000)


def read_source(directory):
    for name, digest in SOURCE_HASHES.items():
        if directory is None:
            url = f"https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/{SOURCE_COMMIT}/{SOURCE_DIR}/{name}.py"
            with urlopen(url, timeout=45) as response:
                data = response.read()
        else:
            data = (directory / f"{name}.py").read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"Unexpected hash for {name}.py")
        module = ModuleType(f"_reference_{name}")
        module.__file__ = f"{SOURCE_DIR}/{name}.py"
        if name == "zeros":
            sys.modules["zeros"] = module
        exec(compile(data, module.__file__, "exec"), module.__dict__)
    return module


def check(source, pins, blocks):
    absolute = source.load(source.ANCHOR, pins)
    joint = source.load(absolute["JOINT"], pins)
    inputs = {key: source.load(pin, pins) for key, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](inputs)
    selector, terms, _, limits, tail, window = source.gauge_inputs(pins)
    dets = [source.KrylovDeterminant(terms_q) for terms_q in terms]
    theta = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    frequencies = [theta[1] - theta[0], theta[2] - theta[0]]
    a, s, mean_cap, floor = map(source.ball, (SECTOR_WEIGHT, SLOPE, MEAN_CAP, PUBLISHED_FLOOR))
    t = SECTOR_WEIGHT + Fraction(23, 67)
    projection = [Fraction(l, 804) - t * Fraction(w, 12)
                  for l, w in zip(joint["L"], joint["W"], strict=True)]
    assert projection == [Fraction(i, 54) for i in (-10, -33, 43)]
    assert sum(map(abs, projection)) == Fraction(43, 27)
    assert 1 + Fraction(window["model"]["absolute_induced_Newton_cap_enclosure"][1], 10**15) < MEAN_CAP
    shift = source.ball(source.SHIFT)

    def target_above(height):
        epsilon = gauge.epsilon_at(1 - Fraction(2, 4 * height**2 + 1)).union(gauge.epsilon[1])
        _, _, _, _, _, r, sigma = absolute["matching_inputs"](gauge, epsilon, joint["L"], joint["W"])
        return r + source.ball(t) * sigma

    target = target_above(14)
    tail_target = target_above(source.HEIGHT)
    # The pinned cap is (90/67)*log(sqrt(4*pi)*v/(1000 GeV)).
    tail_mass_span = tail[2] * 67 / 90
    bare_at_cut = tail[1] * (source.HEIGHT**2 + shift)
    tail_margin = tail_target - tail_mass_span + s * (bare_at_cut - mean_cap)
    assert tail_margin > floor
    seen = 0
    worst, second_lower = None, None
    for first, rows in blocks:
        assert first == seen + 1
        for ordinal, endpoints in enumerate(rows, first):
            gamma = source.height_box(*endpoints)
            bare = limits[1] * (gamma**2 + shift)
            logs = []
            for q, ts, det in zip(source.CHARGES, terms, dets, strict=True):
                z, w = [acb(0, q * gamma * freq).exp() for freq in frequencies]
                value = det.evaluate(z, w)
                if ordinal in (1, 4847, source.COUNT):
                    assert (value - source.full_det(selector, ts, z, w)).contains(0)
                assert abs(value) > 0
                logs.append(abs(value).log() / 3)
            x, e, c = logs
            margin = target - (x - a * e - (1 - a) * c) + s * (bare - mean_cap)
            assert margin > floor, (ordinal, margin)
            if worst is None or margin.lower() < worst[1].lower():
                if worst is not None:
                    second_lower = worst[1].lower()
                worst = ordinal, margin
            elif second_lower is None or margin.lower() < second_lower:
                second_lower = margin.lower()
        seen += len(rows)
    assert seen == source.COUNT == 49_395 and worst[0] == 4847
    assert second_lower > worst[1] and tail_margin > worst[1]
    encode = source.enclosure
    component = floor * 27 / 43
    ratio = floor.exp()
    bare_needed = mean_cap + floor / s
    assert component > source.ball("2.433") and ratio > source.ball("48.2") and bare_needed > source.ball("5.47")
    return {
        "height_cut": source.HEIGHT, "positive_ordinates_below_cut": seen,
        "sector_weights_X_E_C": ["1", "-4/9", "-5/9"],
        "gauge_projection": [str(k) for k in projection],
        "bare_slope": str(SLOPE), "reference_bare_mean": str(MEAN_CAP),
        "all_following_intervals_in_ticks_of": "1e-8",
        "gauge_target": encode(target), "bare_at_tail_cut": encode(bare_at_cut),
        "tail_mass_log_span_cap": encode(tail_mass_span),
        "tail_margin_lower_estimate_enclosure": encode(tail_margin), "worst_finite_ordinal": worst[0],
        "worst_finite_margin_enclosure": encode(worst[1]), "smallest_other_lower_endpoint": encode(second_lower),
        "uniform_margin_floor": str(PUBLISHED_FLOOR), "component_floor_from_margin": encode(component),
        "sector_ratio_floor_from_margin": encode(ratio), "bare_mean_floor_if_common_and_gauge_matched": encode(bare_needed),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The interval checks require Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="local directory of the two immutable reference scripts")
    parser.add_argument("--pins", type=Path, help="local immutable input hierarchy for the reference scripts")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    reference = read_source(args.source)
    print(json.dumps(check(reference, args.pins, reference.ordinate_blocks()), indent=2))
