"""Classify all low-height equal-prefix clock survivors under shared low-energy inputs."""
import argparse
from contextlib import redirect_stdout
from itertools import combinations
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path
import sys
from flint import arb, ctx

HERE = Path(__file__).resolve().parent


def certify(sources):
    census = json.loads((HERE / "ch39-equal-label-zero-census.json").read_bytes())
    rows = [r for part in census["parts"] for r in part["survivors"]]
    if len(rows) != 3 or not all(r["whole_clock_box"] and r["strict_inside"] for r in rows):
        raise ValueError("expected three certified clock survivors")
    enclose = run_path(str(HERE / "ch39-square-clock-witness.py"))["enclose"]
    obs = [enclose(r["ordinal"], r["winding"], 21, {2: 3, 3: 5}[r["prime_count"]], r["sign"])
           for r in rows]
    ctx.prec, ctx.threads = 160, 1
    cert = json.loads((HERE / "ch39-equal-prime-common-gauge-inputs.json").read_bytes())
    den = cert["tick_denominator"]
    shared = cert["whole_rectangle"]
    rate = arb(shared["truncated_angle_derivative_ticks"][0]) / den
    ratio = arb(cert["physical_slope_ratio_upper_ticks"]) / den
    err = arb(shared["full_residual_error_upper_ticks"]) / den
    v = run_path(str(sources / "ch39-outer-zeros-shared-low-energy-inputs.py"))
    ticks, box, ball = v["ticks"], v["box"], v["ball"]
    v["evolve"].__globals__.update(CENTER=Fraction("26.6246"), HALF_WIDTH=Fraction(1, 24),
                                   ANGLE=cert["angle_domain_nanoturns"])
    outer = v["load"](v["OUTER"])
    prior = run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow, fixed = prior["setup"]()
    eps, _ = v["tail_bounds"](flow, fixed)
    angles = {}
    for rec in obs:
        a, b = rec["angle_ticks"]
        ang = arb(a).union(arb(b))*10**9 / rec["ticks_per_turn"]
        if not box(*cert["angle_domain_nanoturns"]).contains(ang):
            raise ValueError("angular comparison domain")
        n = rec["ordinal"]
        angles[n] = ang
        # Solve on the two g3 faces, uniformly over the closed top band.
        ys = box(*cert["initial_top"])
        residuals = []
        for g in cert["initial_gauge_boxes"][2]:
            state = v["initial_state"](fixed["ROWS"], ball(g), ys)
            _, residual = v["evolve"](flow, v["mass_data"](flow, ang), state, eps, False)
            residuals.append(residual)
        if not (residuals[0] * residuals[1] < 0):
            raise ArithmeticError("g3 faces fail to enclose the exact crossing")
        rec["g3_face_residual_ticks"] = [ticks(r) for r in residuals]
        state = v["initial_state"](fixed["ROWS"], ball("1.0583"), ball("0.8616"))
        _, middle = v["evolve"](flow, v["mass_data"](flow, ang), state, eps, False)
        rec["central_D12_root_spread_upper_ticks"] = ticks(abs(middle))[1]
    pairs = []
    for i, j in combinations(angles, 2):
        gap = abs(angles[i] - angles[j])
        separation = rate * gap - 2 * err
        bound = separation / (2 * (1 + ratio))
        if not bound > 0:
            raise ArithmeticError("common-input overlap")
        pairs.append(dict(ordinals=[i,j],angle_gap_nanoturn_ticks=ticks(gap),
                          shared_worst_spread_lower_ticks=ticks(bound)[0]))
    return dict(tick_denominator=den, height_ceiling=2000000000,
                central_gauges=[*v["GAUGE"], "1.0583"], central_top="0.8616",
                observations=obs, pairs=pairs,
                three_way_mismatch_lower_ticks=max(r["shared_worst_spread_lower_ticks"] for r in pairs),
                three_way_mismatch_upper_ticks=max(r["central_D12_root_spread_upper_ticks"] for r in obs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=HERE)
    print(json.dumps(certify(parser.parse_args().sources), indent=2))
