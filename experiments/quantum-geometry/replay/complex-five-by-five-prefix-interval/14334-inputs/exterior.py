"""Exact finite cover at 14.334 using R255 and the #3441 source."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

EVIDENCE = Path(__file__).resolve().parents[3]
BATCH = EVIDENCE / "sshx-r255-stronger-certificates.6bSEFjq2"
R255 = BATCH / "raw14334-coupled-frontier/scratch/verify.py"
PR = BATCH / "raw3441-exact-candidate-audit/scratch/verify_residual_gram_crossing_14335.py"
R255_HASH = "b50982e817e9876764b83448fee803f302f110aa4fa52ac1b9f03866307d551f"
R253 = (EVIDENCE / "sshx-r253-experiment-refinement.5WdyR1D9"
        / "raw14335-global-coupled-cover/scratch/verify.py")
R253_HASH = "f4326d2849e8f31f1f04390fcbfe6303d593ec007039af03e552dca5204a1d84"
PR_HASH = "b867e1fd032063ad83f0944dd49fc6f049f36beedcf56a240f90fdfafe9a2fd1"
TRIAL = F(7167, 500)
SCALE = 10**12
MARGIN = F(1, SCALE)

def load():
    assert sha256(R255.read_bytes()).hexdigest() == R255_HASH
    _, _, improved = runpy.run_path(str(R255))["load"]()
    source = PR.read_bytes()
    assert sha256(source).hexdigest() == PR_HASH
    code = source.decode()
    changes = {
        "TRIAL = F(2867, 200)": "TRIAL = F(7167, 500)",
        "F(3349, 10000)": "F(3339, 10000)",
        "F(121, 1000), F(221, 500)": "F(59, 500), F(111, 250)",
        "F(6, 125)": "F(49, 1000)",
        "F_JOIN = F(301, 10000)": "F_JOIN = F(7, 200)",
        "F(9, 100)": "F(1, 10)",
    }
    for old, new in changes.items():
        assert code.count(old) == 1
        code = code.replace(old, new)
    pr = {"__name__": "retargeted_3441", "__file__": str(PR)}
    exec(compile(code, str(PR), "exec"), pr)
    assert pr["check_preliminary"]() == improved["ref"]["check_preliminary"]()
    return pr, improved

def refine(pr, improved):
    source = R253.read_bytes()
    assert sha256(source).hexdigest() == R253_HASH
    source = source.decode()
    r255 = runpy.run_path(str(R255))
    begin = source.index("def coupled_floors(cell):")
    end = source.index("\n\ndef residual():", begin)
    code = source[begin:end]
    for old, new in r255["REPLACEMENTS"]:
        assert code.count(old) == 1
        code = code.replace(old, new)
    old = "    surplus = Nplus / t - 1"
    assert code.count(old) == 1
    code = code.replace(old, """    retained = Nplus * max(1, wl / s)
    surplus = retained / t - 1""")
    assert code.count("m * Nplus / t**2") == 2
    code = code.replace("m * Nplus / t**2", "m * retained / t**2")
    refined = dict(improved, BOX=(*pr["RESIDUAL_BOX"][:3], pr["F_JOIN"]),
                   PARTS=16, MARGIN=MARGIN)
    exec(compile(code, "<refined R255>", "exec"), refined)
    return refined

def evaluator(pr, improved):
    def coupled(cell):
        floor, _ = improved["coupled_floors"](cell)
        return floor

    def third_moment(cell):
        if cell[3] <= pr["RESIDUAL_BOX"][3] and cell[5] <= F(7, 10) and cell[3] + cell[5] < 1:
            return pr["coupled_cofactor_floor"](cell)
        return F(0)

    return (
        ("bottom-entry cap", lambda cell: None if cell[2] + cell[4] > 1 else F(0)),
        ("#3441 restricted", pr["restricted_surplus_floor"]),
        ("#3441 rank-one", pr["residual_gram"]),
        ("R255 coupled, refined", coupled),
        ("#3441 third moment", third_moment),
    )

Y_CUTS = (F(1, 4), F(61, 200), F(89, 250), F(2, 5))
F_CUTS = (F(0), F(9, 2500), F(1, 100), F(7, 200))
Q_CUTS = (F(0), F(9, 25), F(13, 25), F(18, 25), F(1))
REMAINING_INDEX = (1, 0, 2)

def central_cover(pr, improved):
    methods = evaluator(pr, improved)
    def exterior(cell):
        return pr["exterior_floor"](*cell[:4])
    methods = (("bottom-entry cap", methods[0][1]), ("#3441 three-plane", exterior), *methods[1:])
    checked = []
    remaining = None
    all_cuts = Y_CUTS, F_CUTS, Q_CUTS
    assert all(all(left < right for left, right in zip(cuts, cuts[1:])) for cuts in all_cuts)
    indices = tuple(range(len(cuts) - 1) for cuts in all_cuts)
    assert (Y_CUTS[0], Y_CUTS[-1], F_CUTS[0], F_CUTS[-2]) == pr["RESIDUAL_BOX"]
    assert F_CUTS[-1] == pr["F_JOIN"] and Q_CUTS[0] == 0 and Q_CUTS[-1] == 1
    for index in product(*indices):
        root = tuple(x for i, cuts in zip(index, all_cuts) for x in cuts[i:i + 2])
        if index == REMAINING_INDEX:
            remaining = root
            continue
        row = pr["cover"](root, (0, 1, 2), methods, 25)
        checked.append(row)
    assert remaining is not None
    return checked, remaining

def outer_cover(pr):
    yl, yu, _, _ = pr["RESIDUAL_BOX"]
    lower, upper = pr["Y_LO"], pr["Y_HI"]
    f_join, f_cap = pr["F_JOIN"], pr["F_CAP"]
    q = F(0), F(1)
    wings = [(left, right, F(0), f_join, *q) for left, right in ((lower, yl), (yu, upper))]
    scalar_faces = [(lower, upper, f, f, *q) for f in (f_join, f_cap)]
    cap = (lower, upper, f_cap, F(1), *q)
    cover = pr["cover"]
    return {
        "outer_low_f": [cover(root, (0, 1), (("#3441 three-plane", lambda c: pr["exterior_floor"](*c[:4])),), 24)
                        for root in wings],
        "scalar_faces": [cover(face, (0,), (("#3441 scalar face", lambda c: pr["scalar_floor"](*c[:4])),), 24)
                         for face in scalar_faces],
        "high_f": cover(cap, (0,), (("#3441 high-f cap", lambda c: pr["cert"].cap(*c[:2])),), 24),
    }

def high_slack(pr, root):
    """Prove a uniform linear lower bound on the residual root."""
    yl, yu, fl, fu, ql, qu = root
    assert root == (F(305, 1000), F(356, 1000), F(0), F(36, 10000), F(52, 100), F(72, 100))
    s, h, d = pr["s"], pr["h"], pr["d"]
    cert = pr["cert"]
    base_min, delta_min, z_min, spread_min = F(10), F(10), F(10), F(10)
    for y, f, q in product(range(305, 356), range(36), range(52, 72)):
        yl, yu = F(y, 1000), F(y + 1, 1000)
        fl, fu = F(f, 10000), F(f + 1, 10000)
        ql, qu = F(q, 100), F(q + 1, 100)
        wl = h - yu - fu
        m = min(s, wl)
        t = F(1, 8) + s + h - yl + F(5, 4) * fu
        retained = pr["Nplus"] * max(1, wl / s)
        surplus = retained / t - 1
        assert surplus > 0 and m > s * d
        assert pr["N"] + 9 * fu / 4 + d < pr["Nplus"]
        rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
        r_hi = min(pr["r_cap"], (pr["B"] - pr["gamma"] * yl**2) / cert.c_pre)
        young_debit = 99 * 9 * s * fu / (32 * (1 - d))
        delta_debit = s / 2 + young_debit + (s * surplus + 15 * m * retained / (16 * t**2)) * qu / 2
        z_debit = m * retained / t**2 * qu / 2
        e4_credit = rho_lo * (s + (1 + (2 - d) * s) * fl) / 5
        baseline = pr["scalar_floor"](yl, yu, fl, fu) + rho_lo * m * surplus * ql / 2
        base_min = min(base_min, baseline)
        delta_min = min(delta_min, 2 * (1 - r_hi + fl - d) - rho_hi * delta_debit)
        z_min = min(z_min, 2 * (s + fl) + e4_credit - rho_hi * z_debit)
        spread_min = min(spread_min, F(5, 6) - rho_hi * s / (5 * yl))

    base_cut = F(19, 2000)
    coefficients = (F(1), F(1, 2), F(4, 5))
    assert base_min > -base_cut
    assert all(value >= coeff for value, coeff in zip((delta_min, z_min, spread_min), coefficients))
    return {
        "grid_closed_tiles": 51 * 36 * 20,
        "slack_variables": ["delta", "z", "Delta"],
        "coefficients": coefficients,
        "necessary_strict_upper": base_cut,
        "rounded_down_base_and_credits_1e12": [
            F(value * SCALE // 1, SCALE) for value in (base_min, delta_min, z_min, spread_min)
        ],
        "minimum_floor_on_excluded_slacks_down_1e12": F((base_min + base_cut) * SCALE // 1, SCALE),
    }

def main():
    pr, improved = load()
    outer = outer_cover(pr)
    refined = refine(pr, improved)
    central, remaining = central_cover(pr, refined)
    r255 = runpy.run_path(str(R255))
    prior_box = r255["BOXES"][0]
    prior_cover = r255["certify_box"](improved["ref"], improved, prior_box)
    prior_fixture = json.loads(R255.with_name("exact.json").read_text())
    assert json.loads(json.dumps(prior_cover, default=str)) == prior_fixture["closed_boxes"][0]
    checked = [*outer["outer_low_f"], *outer["scalar_faces"], outer["high_f"], *central]
    def measure(root):
        return (root[1] - root[0]) * (root[3] - root[2]) * (root[5] - root[4])
    subtotal = sum(measure(row["root_y_f_q"]) for row in central)
    assert subtotal + measure(remaining) == (Y_CUTS[-1] - Y_CUTS[0]) * F_CUTS[-1]
    assert r255["BOXES"][1][5] < remaining[4]
    slack = high_slack(pr, remaining)
    floor = min(row["minimum_floor_down_1e12"] for row in checked)
    assert floor > 0
    counts = Counter()
    for row in checked:
        counts.update(row["methods"])
        row.pop("minimum_floor_exact")
    point = F(33, 100), F(1, 1000), F(3, 5)
    assert all(remaining[2*i] < x < remaining[2*i+1] for i, x in enumerate(point))
    assert point[0] < prior_box[0] and point[1] + point[2] < 1
    cell = tuple(x for t in point for x in (t, t))
    point_floors = {"#3441 three-plane": pr["exterior_floor"](*cell[:4])}
    point_floors.update((name, evaluate(cell)) for name, evaluate in evaluator(pr, refined)[1:])
    ceilings = {name: -F((-value * SCALE) // 1, SCALE) for name, value in point_floors.items()}
    assert max(ceilings.values()) < 0
    print(json.dumps({
        "trial": TRIAL,
        "crossing": pr["s"],
        "reference_checks": pr["check_preliminary"](),
        "source_sha256": {"r255": R255_HASH, "r253": R253_HASH, "3441": PR_HASH},
        "closed_ambient_window_y_f_q": [pr["Y_LO"], pr["Y_HI"], F(0), F(1), F(0), F(1)],
        "scalar_band_closed_f": [pr["F_JOIN"], pr["F_CAP"]],
        "remaining_relative_domain": {"y_open": remaining[:2], "f_left_closed_right_open": remaining[2:4],
                                      "q_open": remaining[4:], "exclude_closed_box_y_f_q": prior_box,
                                      "slack_condition": slack},
        "closed_leaves_and_endpoint_checks": sum(counts.values()),
        "methods": dict(counts),
        "minimum_floor_down_1e12": floor,
        "r255_box_leaves_replayed": prior_cover["closed_leaves"],
        "r255_box_floor_down_1e12": prior_cover["minimum_floor_down_1e12"],
        "r255_box_leaf_sha256": prior_cover["exact_leaf_sha256"],
        "evaluator_witness": {"point_y_f_q": point, "floors_rounded_up_1e12": ceilings},
        "central_roots": central,
        **outer,
    }, indent=2, default=str, allow_nan=False))

if __name__ == "__main__":
    main()
