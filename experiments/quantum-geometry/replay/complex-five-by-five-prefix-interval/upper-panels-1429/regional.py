"""Isolated exact trial 14.29 panel replay using the canonical 14.30 kernel."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
from types import FunctionType

TRIAL = Q(1429, 100)
A = 3 - TRIAL / 5
MARGIN = Q(1, 1000000)
FRONTIER = (Q(".36323"), Q(".363235"), Q(".26137"))
EAST = (Q(".372"), Q(".3725"), Q(".256"))
OLD_CELL = ("R <= u", tuple(map(Q, ("1119/160000", "9167967/1310720000", "0", "73/65536000"))))
ROOT = Path(__file__).resolve().parent.parent
PIN = {
    "full-spread-1430/trace_exchange.py": "c31204d288c0abe0bac8afe68bb057a934688343d232b6dafdb7b13675ff1583",
    "full-spread-1430/low_comparisons.py": "a63743adc07fdbd89c2e2f719e7acaeb1f97f571c867cf737642fa1589362785",
    "full-spread-1431/replay_1431.py": "8e9e0b808fd10f517efa16108048b8379789bb5d3ab359cfdc2fa9b8b00a4444",
    "full-spread-1431/west.py": "63975d94c71d16fe45a89296e1a0617c537bf70a7b30f82af05a8656a67c5547",
    "full-spread-1432/replay_1432.py": "268980f0458cf66cee7c1cc1609788c76492a49258a5382a97724a7a6a6bf899",
    "verify_full_spread.py": "131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967",
    "verify_reference_secant.py": "dc1e121c94e8c83d7f6c002c2f6e91874725f9ae4c622da652a2c50474bddb19",
}


def load(root, margin, cap):
    for name, expected in PIN.items():
        assert sha256((root / name).read_bytes()).hexdigest() == expected, name
    path = root / "full-spread-1430/trace_exchange.py"
    source = path.read_text()
    assert source.count("Q(143, 10)") == 2 and source.count("Q(7, 50)") == 1
    source = source.replace("Q(143, 10)", "Q(1429, 100)").replace("Q(7, 50)", "Q(71, 500)")
    margin_text = f"Q({margin.numerator}, {margin.denominator})"
    source = source.replace("Q(1, 100000)", margin_text)
    assert source.count('Q(".055")') == 2
    source = source.replace('Q(".055")', f'Q("{cap}")')
    old = '        ("TRIAL = Q(1431, 100)", "TRIAL = Q(1429, 100)"),'
    assert source.count(old) == 1
    source = source.replace(old, old + f'\n        ("MARGIN = Q(1, 100000)", "MARGIN = {margin_text}"),')
    scope = {"__name__": "trial_1429", "__file__": str(path)}
    exec(compile(source, "<trial 14.29 trace exchange>", "exec"), scope)
    report, reg, west = scope["load_solver"](root)
    assert (reg["TRIAL"], reg["A"], reg["MARGIN"]) == (TRIAL, A, margin)
    return scope, report, reg, west


def with_marked_credit(scope, reg):
    atoms = [(Q(1, 16), (Q(1), Q(0), Q(0), Q(0))),
             (Q(45, 64), (Q(1, 5), Q(4, 15), Q(4, 15), Q(4, 15)))]
    atoms.extend((Q(5, 64), (Q(1, 5), *(Q(4, 5) if i == j else Q(0) for j in range(3))))
                 for i in range(3))
    assert sum(w for w, _ in atoms) == 1
    assert all(w > 0 and sum(x) == 1 and min(x) >= 0 for w, x in atoms)
    for i in range(4):
        assert sum(w*x[i] for w, x in atoms) == Q(1, 4)
        assert sum(w*x[i]**2 for w, x in atoms) == Q(1, 10)
    for i, j in combinations(range(4), 2):
        assert sum(w*x[i]*x[j] for w, x in atoms) == Q(1, 20)
    base = scope["marked_comparison"]

    def marked(box, v):
        result = base(box, v)
        if result is None:
            return None
        left, rate = result
        zl, _, fl, fh = box
        rl = v["r"] + zl
        k, u, lo = (v[name] for name in ("k", "u", "lo"))
        assert 0 <= fl <= fh < min(Q(1, 3), rl)
        pack = min(f * (rl - f) for f in (fl, fh))
        slack = max(Q(0), v["B"] - 2*u*rl - 2*pack)
        mean_v = reg["root_ceiling"](slack / 48)
        atom_v = reg["root_ceiling"](slack / 3)
        assert mean_v**2 >= slack / 48 and atom_v**2 >= slack / 3
        k_const = max(k, 1 / (9 * (3 + 2*mean_v)))
        k_aug = max(k, 1 / (9 * (3 + 2*atom_v)))
        assert 2 + u + v["Rmax"] + 8*v["coarse"] < 8
        h = 1 + (v["s"](v["hi"]) - fh) / 2
        assert h > 0 and v["side_debit"] + (k_aug-k)*u/lo < Q(5, 6)
        left += (k_const-k) * (u*rl + (1+2*u)*pack) + 5*(k_aug-k)*u*(rl-fh)*h
        return left, rate

    scope["marked_comparison"] = marked


def with_harmonic_floors(reg, sharpened):
    regional = reg["band"].__globals__
    base_deficit = reg["deficit"]
    base_phase = lru_cache(maxsize=None)(FunctionType(reg["phase"].__wrapped__.__code__, dict(regional)))
    old_grid = reg["grid_floor"]
    prove = regional["guards"]["phase_with_ratio"]
    special = Q(".24038")

    def verify(rho, deficit, ratios):
        for ratio in ratios:
            if 0 < deficit < Q(1, 5) and (2*ratio+1)*rho > 1:
                result = prove(rho, deficit, ratio)
                if result is not None:
                    ceiling, tiles = result
                    bound = -regional["floor_scaled"](-ceiling)
                    assert bound < 0 and tiles > 0
                    return deficit, (ratio, bound, tiles)
        return None

    @lru_cache(maxsize=None)
    def coarse_certificate(rho):
        base = base_deficit(rho)
        n, ceiling, tiles = base_phase(rho)
        ratios = tuple(dict.fromkeys((n, n+1, n+2, *range(8, 61))))
        for gain in map(Q, (".00025", ".00015")):
            found = verify(rho, base + gain, ratios)
            if found:
                return found
        return base, (n, ceiling, tiles)

    @lru_cache(maxsize=None)
    def certificate(rho):
        if rho == special:
            deficit = Q(".12718" if sharpened else ".12717")
            found = verify(rho, deficit, (14,))
            assert found
            return found
        coarse = old_grid(rho)
        base, phase = coarse_certificate(coarse)
        if not Q(".2385") <= rho <= Q(".2415"):
            assert rho == coarse
            return base, phase
        n = phase[0]
        ratios = tuple(dict.fromkeys((n, 14, 13, 15, 12, 16, 11, 17)))
        for gain in map(Q, (".000100", ".000080", ".000065", ".000050",
                            ".000035", ".000020", ".000010", "0")):
            found = verify(rho, base + gain, ratios)
            if found:
                return found
        if rho == coarse:
            return base, phase
        return coarse_certificate(rho)

    def grid_floor(x, size=None):
        if size is None:
            size = 100000 if Q(".2385") <= x <= Q(".2415") else 10000
        return old_grid(x, size)

    hooks = dict(grid_floor=grid_floor, deficit=lambda rho: certificate(rho)[0],
                 phase=lambda rho: certificate(rho)[1])
    reg.update(hooks)
    regional.update(hooks)


def root_guards(lo, hi, u, cap, margin, roots, reg):
    B = reg["budget"](lo)
    assert B == Q(25, 24) * ((4*A)**2-lo**2)
    v = reg["root_floor"](B/6)+Q(1, 10**12)
    assert 0 < v < Q(1,4) and 6*v*v > B
    k = 1/(9*(3+2*v))
    p, j = (2+k)*u, 2+k*(1+2*u)
    count = [1-A-A/u, 1+A-A/u]
    assert min(count) > 0
    top_guard = reg["minimum"](
        lambda y: p*(1-A-y-u)+2*cap*(1-(1-A-y-u)-cap)-reg["budget"](y), lo, hi)
    assert top_guard > margin
    coarse, = {Q(box[3]) for box in roots.values()}
    cutoff_reserve = 2*p*coarse+j*coarse**2-B
    assert cutoff_reserve > margin
    equality_z = (max(Q(0), 2*u-1+A+lo), 2*u-1+A+hi)
    root_high, root_low = (tuple(map(Q, roots[branch])) for branch in ("R >= u", "R <= u"))
    assert root_high[0] == equality_z[0] <= root_low[1] == equality_z[1] <= root_high[1]
    return dict(count_reserves=count, marked_top_deficit_reserve=top_guard,
                above_f_cutoff_reserve=cutoff_reserve, R_equals_u_z=equality_z)


def replay(root, mode):
    bounds = EAST if mode == "east" else FRONTIER
    depth, extra = (8, 8) if mode == "east" else (8, 24)
    constants_only = mode in {"east", "constants"}
    margin = Q(1, 100000) if constants_only else MARGIN
    cap = Q(".055" if constants_only else ".053")
    scope, report, reg, west = load(root, margin, cap)
    if not constants_only:
        with_marked_credit(scope, reg)
        with_harmonic_floors(reg, sharpened=mode == "frontier")
    lo, hi, u = bounds
    contexts = {}

    def capture_report(solver, check, limits, depth):
        record = solver["capture_branch"]
        def capture(name, values):
            contexts[name] = dict(values)
            record(name, values)
        solver["capture_branch"] = capture
        return report(solver, check, limits, depth)

    hypotheses = dict(trial=TRIAL, cap_A=A, margin=margin, closed_y=(lo, hi), mark=u)
    try:
        panel, floors, rows = scope["replay_panel"](lo, hi, u, depth, extra, capture_report, reg, west,
                                                  allow_first_order=True)
    except AssertionError as exc:
        assert mode in {"constants", "old-phase"}, exc
        assert len(exc.args) == 1 and isinstance(exc.args[0], tuple) and len(exc.args[0]) == 3
        branch, box, reserve = exc.args[0]
        assert branch in {"R >= u", "R <= u"} and len(box) == 4 and box[2] == 0 and reserve < 0
        if mode == "old-phase":
            assert (branch, box) == OLD_CELL
            how, check, data = scope["exchange"](box, contexts[branch], reg, allow_first_order=True)
            assert (how, check) == ("open", reserve)
            assert data[:2] == (Q(".24038"), Q(".12717"))
        return dict(mode=mode, closed=False, branch=branch, box=box, reserve=reserve, **hypotheses)

    assert mode in {"frontier", "east"}
    assert set(panel["root_boxes"]) == {"R >= u", "R <= u"} and not panel["empty_branches"]
    assert all(Q(box[2]) == 0 for box in panel["root_boxes"].values())
    assert panel["open_cells"] == 0 and Q(panel["min_added_reserve_above_margin"]) > 0
    f_zero = Counter(row["branch"] for row in rows if Q(row["closed_zf"][2]) == 0)
    assert set(f_zero) == {"R >= u", "R <= u"}
    phase = [(rho, reg["deficit"](rho), *reg["phase"](rho)) for rho in sorted(floors)]
    assert all(0 < D < Q(1,5) and (2*n+1)*rho > 1 and ceiling < 0 and tiles > 0
               for rho, D, n, ceiling, tiles in phase)
    control = None
    if mode == "frontier":
        branch, box = OLD_CELL
        how, reserve, data = scope["exchange"](box, contexts[branch], reg, allow_first_order=True)
        assert how == "exchange" and reserve > Q(1, 100000)
        assert data[:2] == (Q(".24038"), Q(".12718")) and data[5] == 0
        assert reg["phase"](Q(".24038")) == (14, -14690563, 98)
        control = dict(branch=branch, box=box, reserve=reserve, rho=data[0], D=data[1])
    guards = root_guards(lo, hi, u, cap, margin, panel["root_boxes"], reg)
    return dict(mode=mode, closed=True, panel=panel, f_zero=f_zero, root_guards=guards,
                phase=phase, phase_tiles=sum(row[-1] for row in phase),
                matched_old_phase_cell=control, **hypotheses)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    mode = sys.argv[1] if len(sys.argv) == 2 else "frontier"
    assert mode in {"frontier", "old-phase", "east", "constants"}
    print(json.dumps(replay(ROOT, mode), default=str, sort_keys=True,
                     separators=(",", ":"), allow_nan=False))
