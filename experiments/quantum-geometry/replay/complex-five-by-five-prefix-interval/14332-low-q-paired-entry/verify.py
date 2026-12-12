"""Replay the paired-entry and latitude certificates on the closed low-q panels."""

from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

CENTRAL = "14332-central-positive/verify.py"
PINS = {
    CENTRAL: "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf",
    "14332-connected-core/verify.py": "f84b3053543d9ac94d8fe79e4242743adac235d5f7a4bc2946ab4e9ea6665a87",
    "14332-east/east_floor.py": "39f5e33799208b5d2c02115537bc556acd5ebf805f02f5427c4dba8051f15163",
    "14332-mixed-core/core_floor.py": "91acc9080a1e646c453cc12cdbe7978d8cf8569f17451d41453e8bf554a4ae5e",
    "14332-mixed-core/verify_mixed_core.py": "f58d835bfaf2342228d4a20f8dc062687cc2db910bf56e20419e57091360dc62",
    "14332-mixed-core/signed-floor.md": "f7d42e23449b98b2b28fea7cc4bb1d836a8d52b88e36fcca142745a0fd38b3b7",
}
SCALE = 10**12
TRIAL, MARK = F(3583, 250), F(5427, 20000)
DOMAIN = (F(61, 200), F(89, 250), F(11, 2000), F(1, 4), F(490001, 10**6))
Y, SLACK = (F(2827, 8000), F(283, 800)), (F(0), F(1, 16000))
LOW_F, HIGH_F = (F(0), F(139, 40000)), (F(139, 40000), F(9, 2500))
LOW_Q, HIGH_Q = (F(1, 4), F(129, 512)), (F(129, 512), F(65, 256))
FIXED_PATHS = tuple(
    "0000 00010 000110 000111 0010 001100 001101 00111 010000 010001 010010 010011 0101 011 1".split()
)
PAIRED, LATITUDE, SIGNED = 1, 2, 3
COVER_FIELDS = ("weakest", "positive", "unresolved", "outer", "depth", "tree_sha256")


def encode(value):
    return json.dumps(value, default=str, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return sha256(encode(value).encode()).hexdigest()


def identities():
    for dimension in (4, 5):
        moments = (1, F(1, dimension), F(2, dimension * (dimension + 1)))
        for degree, moment in enumerate(moments):
            assert (1 + (dimension**2 - 1) * F(1, dimension + 1)**degree) / dimension**2 == moment
    t = F(1, 6)
    assert tuple(24 * t**(4-j) * (1-t)**j for j in range(3)) == (F(1, 54), F(5, 54), F(25, 54))
    for squares in product((0, 1), repeat=5):
        trace = sum(squares)
        e4 = sum(all(squares[j] for j in range(5) if j != i) for i in range(5))
        assert 2 + (trace - 2)**2 - trace - 2*e4 + 4*all(squares) >= 0


def latitude(core, box, tail):
    (yl, yu), (fl, fu), (ql, qu), (ll, lu) = box
    ymin, ymax, fmax, qmin, qmax = DOMAIN
    a, b, g, h = (core[name] for name in ("A", "B", "G", "H"))
    assert ymin < yl < yu < ymax and 0 <= fl < fu <= fmax and qmin <= ql < qu <= qmax
    assert 0 <= ll <= lu <= SLACK[1] and 2*lu < yl
    entry = 1 - fu - qu
    capacity = entry / (1 - fu)
    trace_guard = (entry - a - yu) / 2
    assert min(entry, capacity, trace_guard) > 0

    remainder_lo, remainder_hi = h - yu, h - yl + 2*lu
    r3_lo, r3_hi = remainder_lo - fu, remainder_hi - fl
    assert 0 <= fl < fu < min(F(1, 20), r3_lo)
    assert lu < r3_lo <= r3_hi < MARK < 1 - lu and MARK + r3_hi < 1

    error = core["hi"](4*yu*lu)
    trace_lo, trace_hi = 3 - a + yl/24 - error, 3 - a + 2*lu + yu/24 + error
    assert 2 + 2*tail <= trace_lo <= trace_hi <= 3 + tail

    # The exact marked F4 is 2*f*(R-f) + 2*delta*(1-r3) + 2*(1-r1)*(1-r2).
    scalar_lo = g*yl**2 - b + 2*MARK*remainder_lo + 2*fl*(remainder_lo - fu)
    scalar_hi = g*yu**2 - b + F(25, 24)*lu + 2*MARK*remainder_hi + 2*fu*remainder_hi + 2*lu
    defect_upper = -2*scalar_lo
    margin = 2*tail*(trace_lo - 2 - tail) - defect_upper
    coefficient = 2 - 4/(3 + 4/tail)
    rho = F(5, 54)*coefficient
    ratio = rho / core["rho"](yu)
    assert defect_upper > 0 and margin > 0 and scalar_hi < 0 and ratio > 1
    guards = dict(entry_cap_margin=entry, shifted_deficit_capacity_lower=capacity,
                  trace_guard_lower=trace_guard, retained_square_lower=r3_lo)
    return guards, dict(trace_closed=(trace_lo, trace_hi), trace_error_upper=error,
                        pointwise_F_upper=defect_upper, tail_sum_upper=tail,
                        majorization_margin=margin, coefficient_on_e4=coefficient,
                        rho=rho, ratio=ratio, scalar_part_upper=scalar_hi)


def paired_credit(core, box, r3_lo):
    (yl, yu), (fl, _), _, (ll, lu) = box
    assert ll == 0
    xi, excess, eta = F(1, 200), F(87, 1000), lu/2
    factor = 2*(1 + eta/xi)/(2 + xi - eta)
    top_cap = 2 + factor*(4 - 2*(r3_lo + fl) + 4*xi)
    spread = yu + lu/(2*yl)
    gap = 2*(3 - core["A"] + yl/4) - top_cap
    radicand = F(15, 4)*spread*excess - F(15, 16)*excess**2
    margin = (gap - excess/4)**2 - radicand
    assert 0 < excess < 2*spread and gap > excess/4 and margin > 0
    weight = (1 - lu)*r3_lo
    credit = core["rho"](yl)*weight*excess/4
    return dict(xi=xi, eta_upper=eta, cap_factor_upper=factor, top_sum_cap=top_cap,
                side_spread_upper=spread, gap_lower=gap, bottom_excess_strict_lower=excess,
                squared_contradiction_margin=margin, first_minor_weight_lower=weight,
                added_old_floor=credit)


def rectangle(path):
    def dyadic(bits):
        width = F(1, 2**len(bits))
        left = width * int(bits or "0", 2)
        return left, left + width
    return dyadic(path[::2]), dyadic(path[1::2])


def ordered_area(rect):
    (a, b), (c, d) = rect
    zero = F(0)
    return (max(zero, d-a)**2 - max(zero, d-b)**2 - max(zero, c-a)**2 + max(zero, c-b)**2) / 2


def leaf_checker(core, connected, box, bounds, credit):
    y, f, q, (ll, lu) = box
    ratio, scalar = bounds["ratio"], bounds["scalar_part_upper"]

    @cache
    def check(path):
        rect = rectangle(path)
        assert rect == connected["path_box"](path)
        clipped = connected["clip_ordered"](rect)
        if clipped is None:
            assert rect[0][0] > rect[1][1] and ordered_area(rect) == 0
            return path, None, None, None
        signed = core["floor"](y+f+q, clipped, lu, slack_lower=ll, domain=DOMAIN)
        latitude_floor = ratio*signed - (ratio - 1)*scalar
        paired_floor = latitude_floor + ratio*credit
        return (path, *(tuple(core["bracket"](floor))
                        for floor in (paired_floor, latitude_floor, signed)))

    return check


def adaptive_rows(check, column, depth):
    def visit(path):
        row = check(path)
        bracket = row[column]
        if bracket is None or bracket[0] > 0 or len(path) == depth:
            return [row]
        return visit(path+"0") + visit(path+"1")
    return visit("")


def lower_endpoint(bracket):
    return bracket[0] if bracket is not None else None


def summarize(connected, rows, column):
    connected["verify_tree"](rows)
    assert sum(F(1, 2**len(path)) for path, *_ in rows) == 1
    area = sum(ordered_area(rectangle(path)) for path, *_ in rows)
    assert area == F(1, 2)
    brackets = {row[0]: row[column] for row in rows}
    pairs = [(path, lower_endpoint(bracket)) for path, bracket in brackets.items()]
    active = [(floor, path) for path, floor in pairs if floor is not None]
    unresolved = sorted((path, floor) for floor, path in active if floor <= 0)
    weakest, path = min(active)
    summary = dict(weakest=(weakest, path), weakest_bracket=brackets[path],
                   positive=len(active)-len(unresolved), unresolved=len(unresolved),
                   outer=len(pairs)-len(active), depth=max(map(len, brackets)), tree_sha256=digest(pairs),
                   unresolved_leaves=unresolved, closed_ordered_area=area)
    return summary, pairs


def paired_box(core, connected, q):
    box = (Y, LOW_F, q, SLACK)
    guards, bounds = latitude(core, box, F(9, 200))
    paired = paired_credit(core, box, guards["retained_square_lower"])
    check = leaf_checker(core, connected, box, bounds, paired["added_old_floor"])
    fixed = [check(path) for path in FIXED_PATHS]
    assert fixed == adaptive_rows(check, PAIRED, 8)
    cover, pairs = summarize(connected, fixed, PAIRED)
    control, _ = summarize(connected, adaptive_rows(check, LATITUDE, 8), LATITUDE)
    return dict(box=box, guards=guards, latitude=bounds, paired=paired, cover=cover,
                leaves_with_brackets=fixed, latitude_only_control=control), pairs


def expect_cover(cover, weakest, positive, unresolved, depth, tree_hash):
    assert tuple(cover[field] for field in COVER_FIELDS) == (
        weakest, positive, unresolved, 0, depth, tree_hash
    )


def main(source):
    for relative, wanted in PINS.items():
        if sha256((source / relative).read_bytes()).hexdigest() != wanted:
            raise SystemExit(f"Production SHA-256 mismatch for {relative}")
    core, connected, _ = run_path(str(source / CENTRAL))["load_sources"]()
    assert (core["A"], core["S"], core["H"], core["SCALE"], connected["TRIAL"]) == (
        3 - TRIAL/5, MARK, 1 - (3 - TRIAL/5) - MARK, SCALE, TRIAL
    )
    identities()
    assert LOW_F[1] == HIGH_F[0] and LOW_Q[0] < LOW_Q[1] == HIGH_Q[0] < HIGH_Q[1]
    assert LOW_Q[1] - LOW_Q[0] == HIGH_Q[1] - HIGH_Q[0]
    references = connected["crossing_margins"](*Y)
    old, old_pairs = paired_box(core, connected, LOW_Q)
    new, _ = paired_box(core, connected, HIGH_Q)
    f_box = (Y, HIGH_F, LOW_Q, SLACK)
    _, f_bounds = latitude(core, f_box, F(21, 500))
    f_check = leaf_checker(core, connected, f_box, f_bounds, F(0))
    f_rows = adaptive_rows(f_check, LATITUDE, 4)
    f_cover, f_pairs = summarize(connected, f_rows, LATITUDE)
    f_signed_digest = digest([(row[0], lower_endpoint(row[LATITUDE]), lower_endpoint(row[SIGNED]))
                              for row in f_rows])

    expect_cover(old["cover"], (156532823, "010001"), 15, 0, 6,
                 "c93fa111372de3c2c31f28f3c3642965f8bcff022abd79139f5002c3d2e2d296")
    expect_cover(new["cover"], (156645937, "010001"), 15, 0, 6,
                 "1ccb09443d8975b95b34e3a00176c5868f8f5bd44e8df152d1a4e87069670eab")
    expect_cover(old["latitude_only_control"], (-120193047, "01010000"), 44, 4, 8,
                 "4c0dff4c7702b040e49518f141c2288d503187bd69a87e8ef100a2441e2a06b1")
    expect_cover(new["latitude_only_control"], (-123405839, "01010000"), 44, 4, 8,
                 "1636fc2762d55c28add8db46ab916406be08ed98144cb416582f7ddc45c4ff47")
    expect_cover(f_cover, (58619622, "01"), 5, 0, 4,
                 "c6d37e1214b5594931deeab8757ed606b6ad5888cafada441d6f68084d0413cb")
    assert f_signed_digest == "45c5a46d4eb276630c06c3161fe9b1c0342095fb224c6608d57a9e91d2d1a44e"

    # Keep both closed unions and the bounds on their shared faces.
    def legacy_cover(cover):
        return {field: cover[field] for field in COVER_FIELDS}

    def legacy_q_band(band):
        bounds = band["latitude"].copy()
        bounds["tail_sum_strict_upper"] = bounds.pop("tail_sum_upper")
        return dict(band, latitude=bounds)

    common = dict(trial=TRIAL, marked_square=MARK, scale=SCALE, coordinate_order=("y", "f", "q", "L"))
    f_extension = dict(**common, production_pins=PINS, crossing_references=references,
                closed_f_seam=LOW_F[1], closed_union=(Y, (LOW_F[0], HIGH_F[1]), LOW_Q, SLACK),
                union_floor_1e12=min(old["cover"]["weakest"][0], f_cover["weakest"][0]),
                adjacent=dict(box=old["box"], latitude=old["latitude"], paired=old["paired"],
                              cover=legacy_cover(old["cover"]), leaves=old_pairs,
                              latitude_only_control=legacy_cover(old["latitude_only_control"])),
                neighbor=dict(box=f_box, latitude=f_bounds, cover=legacy_cover(f_cover),
                              leaves=f_pairs, signed_tree_sha256=f_signed_digest))
    q_extension = dict(**common, source_pins=PINS, crossing_guards=references,
                lower_q_control=legacy_q_band(old), q_neighbor=legacy_q_band(new), closed_q_seam=LOW_Q[1],
                closed_q_union=(Y, LOW_F, (LOW_Q[0], HIGH_Q[1]), SLACK),
                union_floor_1e12=min(old["cover"]["weakest"][0], new["cover"]["weakest"][0]))
    print(encode(f_extension))
    print(encode(q_extension))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main(Path(__file__).resolve().parent.parent)
