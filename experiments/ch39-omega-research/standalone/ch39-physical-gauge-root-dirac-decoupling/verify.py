"""Check the archived and refined replays against the specified branch and events."""
from decimal import Decimal
import json
from math import isclose
from pathlib import Path
import sys

from replay import ABSOLUTE, SEED, UNIT


def load(path):
    return json.loads(Path(path).read_text())


def near_numbers(a, b, *, rtol=0., atol=0.):
    return all(isclose(x, y, rel_tol=rtol, abs_tol=atol) for x, y in zip(a, b, strict=True))


def check(primary, refined, certificate):
    assert certificate["root_center_decimal"] == list(SEED)
    assert Decimal("74360441291581.58") < Decimal(UNIT) < Decimal("74360441291581.59")
    assert primary["ODE_method"] != refined["ODE_method"]
    assert refined["ODE_rtol"] <= primary["ODE_rtol"]/10
    summary = {}
    for side, by_side in primary["paths"].items():
        a = by_side["continuation"]
        b = refined["paths"][side]["continuation"]
        assert len(b)-1 >= 2*(len(a)-1)
        for data, path in ((primary, a), (refined, b)):
            assert data["seed_commit"] == ABSOLUTE[0]
            assert data["seed_angles_rad"] == list(SEED) and data["seed_mass_unit_GeV"] == UNIT
            assert path[0]["eta"] == 0 and path[-1]["eta"] == 1
            assert [Decimal(entry) for entry in path[0]["angles_rad"]] == list(map(Decimal, SEED))
            assert path[0]["inside_mass_window"] and not path[-1]["inside_mass_window"]
            assert all(int(lo) <= mass <= int(hi) for (lo, hi), mass in zip(
                (interval for sector in certificate["selected_masses_GeV"] for interval in sector),
                path[0]["masses_GeV"], strict=True
            ))
            assert all(all(product < 0 for product in row["signed_determinant_products"]) for row in path)
            assert max(abs(residual) for row in path for residual in row["residual_Y"]) < 3e-9
            assert all(min(row["masses_GeV"]) > 1000 for row in path)
            assert all(row["above_v"] == ["X2", "X3", "E3", "C3"] for row in path)
            assert path[-1]["above_ceiling"] == ["X3", "E3"]
            assert data["paths"][side]["min_sampled_scaled_jacobian_singular_value"] > 0.1
            assert max(item for item in data["paths"][side]["endpoint_gauge_readouts"]
                       ["max_alpha_by_gauge_component_sampled"]) < 0.1
        for data in (primary, refined):
            events = data["paths"][side]["events"]
            assert [(event["mass"], event["boundary"], event["direction"]) for event in events] == [
                ("E3", "sqrt(4pi)*v", "up"), ("X3", "sqrt(4pi)*v", "up")
            ]
            for event in events:
                lo, hi = event["sample_bracket"]
                assert lo < event["eta"] < hi
                assert isclose(event["mass_GeV"], data["mass_window_GeV"][1], rel_tol=2e-9)
                assert max(map(abs, event["residual_Y"])) < 3e-9

        common_nodes = {row["eta"]: row for row in b}
        max_relative_mass_change = 0.
        for first in a:
            second = common_nodes[first["eta"]]
            assert near_numbers(first["scaled_point"], second["scaled_point"], atol=1e-7)
            max_relative_mass_change = max(max_relative_mass_change, *(
                abs(x/y-1) for x, y in zip(first["masses_GeV"], second["masses_GeV"], strict=True)
            ))
        assert max_relative_mass_change < 1e-7
        events_a = by_side["events"]
        events_b = refined["paths"][side]["events"]
        max_eta_change = max(abs(x["eta"]-y["eta"]) for x, y in zip(events_a, events_b, strict=True))
        assert max_eta_change < 1e-7
        gauge_a = by_side["endpoint_gauge_readouts"]
        gauge_b = refined["paths"][side]["endpoint_gauge_readouts"]
        pair_a, pair_b = gauge_a["gauge_pair_crossings"], gauge_b["gauge_pair_crossings"]
        assert len(pair_a) == len(pair_b) == 3
        for x, y in zip(pair_a, pair_b, strict=True):
            assert x["pair"] == y["pair"]
            assert isclose(x["scale_GeV"], y["scale_GeV"], rel_tol=1e-7)
            assert max(y["Y"])-min(y["Y"]) > 0.03
        if side == "two-sided":
            for gauge, path in ((gauge_a, a), (gauge_b, b)):
                assert near_numbers(gauge["boundary_Q_minus_run_Y"], path[-1]["residual_Y"], atol=3e-11)
                assert max(map(abs, gauge["backward_at_v_minus_low_state"])) < 1e-8
        summary[side] = {
            "common_nodes": len(a),
            "maximum_relative_mass_change": max_relative_mass_change,
            "maximum_absolute_crossing_weight_change": max_eta_change,
        }
    return summary


if __name__ == "__main__":
    print(json.dumps(check(*(load(path) for path in sys.argv[1:])), indent=2))
