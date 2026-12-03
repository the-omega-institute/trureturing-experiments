"""Compare the two prime-selected vacua throughout the four common low-energy input bands."""
import argparse
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SENSITIVITY = "ch39-outer-zeros-shared-low-energy-inputs.py"


def certify(sources):
    ctx.prec, ctx.threads = 160, 1
    v = run_path(str(sources / SENSITIVITY))
    records = json.loads((HERE / "ch39-equal-prime-thermal-crossings.json").read_bytes())[:2]
    if [r["ordinal"] for r in records] != [4677296508, 5172506638]:
        raise ValueError("input zero records")
    angle = [arb(r["angle_ticks"][0]).union(arb(r["angle_ticks"][1])) * 10**9 / r["ticks_per_turn"]
             for r in records]
    require = v["require"]
    box, ticks = v["box"], v["ticks"]
    angle_box = ("2.230", "2.241")
    x = box(*angle_box)
    require(all(x.contains(a) for a in angle), "ground-state angular boxes")
    # The finite angle, time window and integrator settings are explicit inputs of this replay.
    v["evolve"].__globals__.update(CENTER=Fraction("26.6246"), HALF_WIDTH=Fraction(1, 24), ANGLE=angle_box)
    outer = v["load"](v["OUTER"])
    prior = run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow, fixed = prior["setup"]()
    baseline = run_path(str(sources / "ch39-fixed-mass-split-wilson-crossings.py"))
    require(tuple(map(tuple, flow.fields)) == baseline["FIELDS"], "same two-scale field table")
    require((flow.mu0, flow.kk) == (1000, 2*10**16), "same threshold scales")
    eps, tails = v["tail_bounds"](flow, fixed)
    gauge_boxes = (("0.467426", "0.467480"), ("0.63808", "0.63814"), v["COLOR"])
    inverse = tuple(4 * arb.pi() / box(*band)**2 for band in gauge_boxes)
    state = (*(v["dot"](row, inverse) for row in fixed["ROWS"]), 2 * box(*v["TOP"]).log())
    # The Taylor remainders see a first-exit tube on every time step.
    # Accumulate a bound on the full-flow slope ratio throughout the physical window.
    jets = v["jets"]
    physical_start = (arb(v["MU"][0]) / flow.mu0).log()
    disturbance = v["symmetric"](eps)
    slope_upper = arb(0)

    def jets_with_ratio(flow, time, state_box, masses, degree, varied):
        nonlocal slope_upper
        result = jets(flow, time, state_box, masses, degree, varied)
        if degree == v["ORDER"] + 1 and not time < physical_start:
            dp, dq = (result[j][1] + disturbance for j in (3, 4))
            require(dp < 0, "full-flow denominator over physical step")
            slope_upper = max(slope_upper, abs(dq / dp).upper())
        return result

    v["evolve"].__globals__["jets"] = jets_with_ratio
    whole, rate, err = v["evolve"](flow, v["mass_data"](flow, x), state, eps, True)
    gap = angle[1] - angle[0]
    diff = gap * rate + v["symmetric"](6 * err)
    require(gap > 0 and not diff.contains(0), "full-flow residual ordering")
    require(0 < slope_upper < 2 and rate > 0, "whole-window ratio and angle transversality")
    spread_floor = abs(diff) / (2 * (1 + slope_upper))
    return dict(physical_slope_ratio_upper_ticks=ticks(slope_upper)[1],
                worst_spread_lower_ticks=ticks(spread_floor)[0],
                maximum_common_crossing_angle_gap_ticks_1e18=ticks(6 * err / rate, 10**18)[1],
                tick_denominator=v["TICKS"], physical_window_gev=v["MU"],
                initial_gauge_boxes=gauge_boxes, initial_top=v["TOP"],
                angle_domain_nanoturns=angle_box, ordinals=[r["ordinal"] for r in records],
                angle_difference_ticks=ticks(gap), heat_tail=tails, whole_rectangle=whole,
                signed_residual_second_minus_first_ticks=ticks(diff),
                sensitivity_source_sha256=sha256((sources / SENSITIVITY).read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=HERE)
    print(json.dumps(certify(parser.parse_args().sources), indent=2))
