"""Replay the larger slack band adjoining the low-q rectangle."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import pairwise, product
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

RECTANGLE_PINS = {
    "verify_rectangle.py": "7b9eb11d620939ac0cca3aa34116457a4ed706482783a6fa9f2bde57c036d358",
    "exact-rectangle.json": "4e02dd420420e654b97219c59b1c3a5b531597c11019ca5208688877d02470d0",
}
SLACK = (F(1, 16000), F(1, 8000))
TAIL = F(9, 200)
DEPTH = 7
WEAKEST = (43505633, "00010")
TREE_SHA256 = "b853291bb651d7aa6f06fdaba6daf2eef6509de7f148bc42d0668d64a34d2f92"


def band_guards(base, core, box):
    (yl, yu), (fl, fu), (ql, qu), (ll, lu) = box
    ymin, ymax, fmax, qmin, qmax = base["DOMAIN"]
    a, b, gamma, h = (core[name] for name in ("A", "B", "G", "H"))
    mark = base["MARK"]
    assert ymin < yl < yu < ymax and 0 <= fl < fu <= fmax and qmin <= ql < qu <= qmax
    assert 0 < ll < lu and 2 * lu < yl
    assert 2 * mark < 1
    assert b - gamma * yu**2 > 0 and 0 < core["rho"](yl) <= core["rho"](yu)

    entry = 1 - fu - qu
    shifted_b = (ql / (1 - fl), qu / (1 - fu))
    capacity = 1 - shifted_b[1]
    strict_trace = (entry - a - yu) / 2
    assert 0 < shifted_b[0] <= shifted_b[1] < 1
    assert min(entry, capacity, strict_trace) > 0

    z_upper, delta_upper, spread_upper = 2 * lu, lu, 5 * lu / 4
    remainder_lo, remainder_hi = h - yu, h - yl + z_upper
    r3_lo, r3_hi = remainder_lo - fu, remainder_hi - fl
    assert 0 <= fl < fu < min(F(1, 20), r3_lo)
    assert delta_upper < r3_lo <= r3_hi < mark < 1 - delta_upper
    assert mark + r3_hi < 1

    # Use the marked F4 identity and r3 >= delta/4 in its upper bound.
    scalar_lo = gamma * yl**2 - b + 2 * mark * remainder_lo + 2 * fl * r3_lo
    scalar_hi = (gamma * yu**2 - b + 5 * spread_upper / 6
                 + 2 * mark * remainder_hi + 2 * fu * remainder_hi + 2 * delta_upper)
    defect_upper = -2 * scalar_lo
    error = core["hi"](2 * yu * z_upper)
    trace_lo = 3 - a + yl / 24 - error
    trace_hi = 3 - a + z_upper + yu / 24 + error
    trace_margins = trace_lo - (2 + 2 * TAIL), (3 + TAIL) - trace_hi
    margin = 2 * TAIL * (trace_lo - 2 - TAIL) - defect_upper
    coefficient = 2 - 4 / (3 + 4 / TAIL)
    rho = F(5, 54) * coefficient
    ratio = rho / core["rho"](yu)
    assert trace_lo <= trace_hi and min(trace_margins) > 0
    assert scalar_lo <= scalar_hi < 0 and defect_upper > 0 and margin > 0 and ratio > 1

    return dict(
        Delta_upper=spread_upper, R_closed=(remainder_lo, remainder_hi),
        coefficient_on_e4=coefficient, delta_upper=delta_upper, entry_cap_margin=entry,
        latitude_defect_upper=defect_upper, latitude_trace_closed=(trace_lo, trace_hi),
        latitude_trace_error_upper=error, latitude_trace_margins=trace_margins,
        majorization_margin=margin, marked_scalar_lower=scalar_lo, marked_scalar_upper=scalar_hi,
        r3_closed=(r3_lo, r3_hi), ratio=ratio, rho=rho, shifted_b_closed=shifted_b,
        shifted_deficit_capacity_lower=capacity, strict_trace_lower=strict_trace,
        tail_sum_strict_upper=TAIL, z_upper=z_upper,
    )


def paired_guards(core, box, guards):
    (yl, yu), _, _, (_, lu) = box
    xi, excess, eta = F(1, 200), F(2, 25), lu / 2
    factor = 2 * (1 + eta / xi) / (2 + xi - eta)
    # r3 + f = R + delta uses the joint bound throughout the f interval.
    joint_lower = guards["R_closed"][0]
    top_cap = 2 + factor * (4 - 2 * joint_lower + 4 * xi)
    spread = yu + lu / (2 * yl)
    gap = 2 * (3 - core["A"] + yl / 4) - top_cap
    after_debit = gap - excess / 4
    radicand = F(15, 4) * spread * excess - F(15, 16) * excess**2
    margin = after_debit**2 - radicand
    assert 0 < excess < 2 * spread and 0 < eta < 2 + xi
    assert after_debit > 0 and radicand > 0 and margin > 0
    weight = (1 - lu) * guards["r3_closed"][0]
    credit = core["rho"](yl) * weight * excess / 4
    assert weight > 0 and credit > 0
    return dict(
        bottom_excess_strict_lower=excess, cap_factor_upper=factor, eta_upper=eta,
        first_minor_weight_lower=weight, gap_after_linear_debit=after_debit, gap_lower=gap,
        r3_plus_f_lower=joint_lower, radius_squared=xi, side_spread_upper=spread,
        signed_floor_credit=credit, squared_contradiction_margin=margin, top_sum_cap=top_cap,
    )


def band_leaves(base, core, connected, box, bounds, credit):
    check = base["leaf_checker"](core, connected, box, bounds, credit)
    rows = base["adaptive_rows"](check, base["PAIRED"], DEPTH)
    cover, _ = base["summarize"](connected, rows, base["PAIRED"])
    base["expect_cover"](cover, WEAKEST, 17, 0, DEPTH, TREE_SHA256)
    assert cover["weakest_bracket"] == (WEAKEST[0], WEAKEST[0] + 1)
    nodes = check.cache_info().misses
    assert nodes == 2 * len(rows) - 1 == 33
    controls = {}
    for name, column, positive in (("latitude_without_paired_credit", base["LATITUDE"], 4),
                                   ("signed_before_latitude", base["SIGNED"], 0)):
        control, _ = base["summarize"](connected, rows, column)
        assert control["positive"] == positive and control["unresolved"] == 17 - positive
        controls[name] = control

    y, f, q, (ll, lu) = box
    ratio, scalar = bounds["ratio"], bounds["scalar_part_upper"]
    leaves = []
    for path, paired, latitude, signed in rows:
        raw = base["rectangle"](path)
        ordered = connected["clip_ordered"](raw)
        assert ordered is not None
        signed_value = core["floor"](y + f + q, ordered, lu, slack_lower=ll, domain=base["DOMAIN"])
        latitude_value = ratio * signed_value - (ratio - 1) * scalar
        for bracket, value in zip((paired, latitude, signed),
                                  (latitude_value + ratio * credit, latitude_value, signed_value),
                                  strict=True):
            scaled = value * base["SCALE"]
            assert bracket == (floor(scaled), ceil(scaled))
        leaves.append(dict(path=path, normalized_deficits_closed=raw, ordered_enclosure=ordered,
                           lifted_bracket_1e12=paired, latitude_bracket_1e12=latitude,
                           signed_bracket_1e12=signed))
    return cover, controls, leaves, nodes


def evaluate_face(base, core, connected, face, paths, bounds, credit):
    check = base["leaf_checker"](core, connected, face, bounds, credit)
    rows = [check(path) for path in paths]
    cover, _ = base["summarize"](connected, rows, base["PAIRED"])
    assert cover["outer"] == cover["unresolved"] == 0
    assert cover["positive"] == len(paths) and cover["weakest"][0] > 0
    return cover


def shared_face(base, rectangle, core, connected, prior, inherited, band, leaves, bounds, credit):
    lower_f, lower_q = inherited
    panels = [lower_q["lower_q_control"], lower_q["q_neighbor"], lower_f["neighbor"],
              *prior["new_panels"]]
    y, f, q, slack = band
    lower_box = rectangle["rational_box"](prior["joined_box"])
    seam = slack[0]
    assert lower_box == (y, f, q, base["SLACK"]) and lower_box[3][1] == seam
    f_edges = (*base["LOW_F"], base["HIGH_F"][1], f[1])
    q_edges = (*base["LOW_Q"], base["HIGH_Q"][1])
    assert f_edges[0] == f[0] and q_edges[0] == q[0] and q_edges[-1] == q[1]
    assert base["LOW_F"][1] == base["HIGH_F"][0] and base["LOW_Q"][1] == base["HIGH_Q"][0]
    assert all(lo < hi for lo, hi in (*pairwise(f_edges), *pairwise(q_edges)))

    pieces = []
    paths = [leaf["path"] for leaf in leaves]
    cells = product(pairwise(f_edges), pairwise(q_edges))
    for panel, (f_part, q_part) in zip(panels, cells, strict=True):
        panel_box = rectangle["rational_box"](panel["box"])
        assert panel_box == (y, f_part, q_part, lower_box[3])
        face = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(panel_box, band, strict=True))
        assert face == (y, f_part, q_part, (seam, seam))
        # Each incident panel's latitude and credit bounds also hold on its closed face.
        lower_bounds = {key: F(panel["latitude"][key]) for key in ("ratio", "scalar_part_upper")}
        lower_credit = F(panel.get("paired", {}).get("added_old_floor", 0))
        lower_rows = panel.get("leaves_with_brackets", panel.get("leaves"))
        lower_paths = [row[0] for row in lower_rows]
        assert len(lower_paths) == panel["cover"]["positive"]
        lower_side = evaluate_face(base, core, connected, face, lower_paths, lower_bounds, lower_credit)
        upper_side = evaluate_face(base, core, connected, face, paths, bounds, credit)
        pieces.append(dict(box=face, lower_L=lower_side, upper_L=upper_side))

    assert len(pieces) == 6 and sum(piece["lower_L"]["positive"] for piece in pieces) == 50
    return dict(box=(y, f, q, (seam, seam)), pieces=pieces)


def main(here):
    # Authenticate the rectangle driver before executing it and reproduce both pinned outputs.
    for name, expected in RECTANGLE_PINS.items():
        if sha256((here / name).read_bytes()).hexdigest() != expected:
            raise SystemExit(f"SHA-256 mismatch for {name}")
    rectangle = run_path(str(here / "verify_rectangle.py"))
    transcript = StringIO()
    with redirect_stdout(transcript):
        rectangle["main"](here)
    assert transcript.getvalue().encode() == (here / "exact-rectangle.json").read_bytes()
    previous = json.loads(transcript.getvalue())
    inherited = [json.loads(row) for row in (here / "exact.jsonl").read_bytes().splitlines()]
    base = run_path(str(here / "verify.py"))
    core, connected, rounding = run_path(str(here.parent / base["CENTRAL"]))["load_sources"]()
    assert (core["S"], core["SCALE"], connected["TRIAL"]) == (base["MARK"], base["SCALE"], base["TRIAL"])

    prior_box = rectangle["rational_box"](previous["joined_box"])
    band = (*prior_box[:3], SLACK)
    assert band[:3] == ((F(2827, 8000), F(283, 800)), (F(0), F(29, 8000)), (F(1, 4), F(65, 256)))
    crossing = connected["crossing_margins"](*band[0])
    assert len(crossing) == 4
    guards = band_guards(base, core, band)
    paired = paired_guards(core, band, guards)
    bounds = dict(ratio=guards["ratio"], scalar_part_upper=guards["marked_scalar_upper"])
    credit = paired["signed_floor_credit"]
    cover, controls, leaves, nodes = band_leaves(base, core, connected, band, bounds, credit)
    face = shared_face(base, rectangle, core, connected, previous, inherited, band, leaves, bounds, credit)
    assert all(count > 0 for count in rounding.values())
    print(base["encode"](dict(
        trial=base["TRIAL"], marked_square=base["MARK"], scale=base["SCALE"],
        coordinate_order=("y", "f", "q", "L"), rectangle_pins=RECTANGLE_PINS,
        paired_entry_pins=rectangle["BASE_PINS"], source_pins=base["PINS"],
        band_closed=band, crossing_guards=crossing, guards=guards, paired_entry_guards=paired,
        directed_arithmetic_checks=rounding, cover=cover, leaves=leaves,
        controls_on_same_tree=controls, nodes_evaluated=nodes, inherited_box=prior_box,
        inherited_floor_1e12=previous["joined_floor_1e12"], shared_face=face,
        joined_box=(*band[:3], (prior_box[3][0], SLACK[1])),
        joined_floor_1e12=min(previous["joined_floor_1e12"], cover["weakest"][0]),
        global_trial_status="open",
    )))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main(Path(__file__).resolve().parent)
