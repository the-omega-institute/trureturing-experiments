"""Exact rational replay of the R253 coupled residual cover at 2867/200."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

EVIDENCE = Path(__file__).resolve().parents[3]
R252 = EVIDENCE / "sshx-r252-proof-and-admission.8lm92RUs"
PREDECESSOR = (
    R252 / "raw3437-exact-candidate-proof-audit/scratch/hosted-verify_residual_gram_crossing.py"
)
PREDECESSOR_HEAD = "c9880d558fa71f884a93e18ffe636a86c3eb9856"
PREDECESSOR_SHA256 = "860a4c7516a387429f5a7825f75383f9e2a862779477af5bbe8524adbe0004ab"

TRIAL = F(2867, 200)
MARGIN = F(1, 10**7)
SPREAD_CUT = F(1, 50)
BOX = F(1, 4), F(2, 5), F(0), F(1, 100)
Q_EDGES = F(0), F(9, 25), F(9, 20), F(7, 10), F(1)
F_JOIN = F(301, 10000)
PARTS = 8


def retarget_predecessor():
    source = PREDECESSOR.read_bytes()
    assert sha256(source).hexdigest() == PREDECESSOR_SHA256
    code = source.decode()
    changes = {
        "TRIAL = F(143357, 10000)": f"TRIAL = F({TRIAL.numerator}, {TRIAL.denominator})",
        "MARGIN = F(1, 10000)": f"MARGIN = F({MARGIN.numerator}, {MARGIN.denominator})",
        "LOW_REFERENCE, HIGH_REFERENCE = F(67, 200)": (
            "LOW_REFERENCE, HIGH_REFERENCE = F(3349, 10000)"
        ),
        "Y_LO, Y_HI = F(123, 1000), F(11, 25)": "Y_LO, Y_HI = F(121, 1000), F(221, 500)",
        "F_JOIN = F(279, 10000)": "F_JOIN = F(301, 10000)",
        "BOX = F(53, 200), F(77, 200), F(0), F(3, 400)": (
            "BOX = F(1, 4), F(2, 5), F(0), F(1, 100)"
        ),
    }
    for old, new in changes.items():
        assert code.count(old) == 1
        code = code.replace(old, new)
    namespace = {"__name__": "retargeted_3437", "__file__": str(PREDECESSOR)}
    exec(compile(code, str(PREDECESSOR), "exec"), namespace)
    assert (namespace["TRIAL"], namespace["MARGIN"], namespace["F_JOIN"],
            namespace["BOX"]) == (TRIAL, MARGIN, F_JOIN, BOX)
    return namespace


ref = retarget_predecessor()
A, B, gamma, s, h, d = (ref[name] for name in ("A", "B", "gamma", "s", "h", "d"))
lo, hi = ref["lo"], ref["hi"]
N, Nplus, young = (ref[name] for name in ("N", "Nplus", "theta_young"))
cert = ref["cert"]
charge = ref["charge"]


def coupled_floors(cell):
    yl, yu, fl, fu, ql, qu = cell
    assert BOX[0] <= yl <= yu <= BOX[1] and BOX[2] <= fl <= fu <= BOX[3]
    assert 0 <= ql <= qu <= 1
    # Keep closed cells that straddle the cap, including the f+q=1 face.
    qu = min(qu, 1 - fl)
    assert ql <= qu

    wl, wu = h - yu - fu, h - yl - fl
    m = min(s, wl)
    assert m > s * d
    rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
    r_cap = min(ref["r_cap"], (B - gamma * yl**2) / cert.c_pre)
    t = N + 9 * fu / 4
    assert t + d < Nplus
    surplus = Nplus / t - 1
    scalar = ref["scalar_floor"](yl, yu, fl, fu) + rho_lo * m * surplus * ql / 2
    delta_cost = s / 2 + young / (1 - young) * 9 * s * fu / (32 * (1 - d))
    delta_cost += (s * surplus + m * Nplus / t**2) * qu / 2
    delta_credit = 2 * (1 - r_cap + fl - d) - rho_hi * delta_cost
    z_credit = 2 * (s + fl)
    assert min(delta_credit, z_credit, cert.spread_credit) > 0
    large_spread = scalar + cert.spread_credit * SPREAD_CUT

    trace_slope = F(2, 5) / yl
    x = 3 - A - yu - fu
    xi_min = x - qu - trace_slope * SPREAD_CUT
    assert 1 < xi_min <= x - ql <= 3
    r = 4 - x
    assert r > 0
    k = hi(fu)
    bottom_trace = hi((1 - wl) / wl) / s
    t_kernel = bottom_trace * max(abs(s - wl), abs(s - wu))
    t_full = t_kernel + k * hi(qu) / s
    sigma, extra_trace = hi(F(1, 2)), hi(qu / 10)
    inv = hi(1 / m)
    theta = k * (inv + sigma * t_full)
    mu = 1 - ql / 3 + ql**2 / 21
    weight = 5 * rho_lo * s * wl / mu
    first_gain = rho_lo * min(s * (1 - d - r_cap), (1 - s) * wl)
    assert first_gain > 0

    b_lo, b_hi = ql / (1 - fl), min(1, qu / (1 - fu))
    d_lo, d_hi = fl * b_lo, fu * b_hi
    assert 0 <= b_lo <= b_hi <= 1

    x3 = x - 1
    x3_min = x3 - trace_slope * SPREAD_CUT
    assert 1 <= x3_min <= x3 < 2
    sigma3 = ref["SIGMA"]
    theta3 = k * (inv + sigma3 * t_kernel)
    cap_c3 = hi(ref["complement"](x3_min))
    trace_factor3 = k * sigma3 * cap_c3
    weight3 = 3 * rho_lo * s * wl

    def support(weight, intercept, slope, trace_factor):
        return charge(scalar, weight, max(0, intercept), slope * trace_slope,
                      trace_factor, bottom_trace, delta_credit, z_credit, first_gain, fl, yu)

    def kernel_floor(lower):
        # This trace gain is forced by the same shifted deficits as in the full-space bound.
        gain = min(1, lower + 2 * d_lo)
        h3 = ref["overlap"](x3) + (2 * x3 - 1) * gain / 12
        c3 = ref["overlap"](3 - x3) + (2 * x3 - 5) * gain / 12
        assert h3 > 0 and c3 > 0
        slope3 = F(5, 12) * (1 + theta3)
        if theta3 <= 1 and theta3**2 * h3 <= c3:
            return support(weight3, lo(h3) - theta3 * hi(c3), slope3, trace_factor3)
        return support(weight3, lo(h3) - theta3 * cap_c3, F(5, 12), trace_factor3)

    def deficit_floor(lower, upper):
        restricted = kernel_floor(lower)
        if restricted > MARGIN:
            return restricted, "kernel"
        if xi_min < F(3, 2):
            return restricted, "kernel"

        signal_slope = hi((xi_min + 1)**2 / (20 * ((xi_min + 1)**2 - 5)))
        trace_factor = k * (sigma * hi(ref["full_complement_upper"](xi_min)) + extra_trace)
        gain_lo = b_lo**2 + b_lo * lower
        gain_hi = b_hi**2 + b_hi * lower
        h_lo = ref["full_overlap"](x - qu) + gain_lo / 20
        h_hi = ref["full_overlap"](x - ql) + gain_hi / 20
        c_lo = ((r + ql)**2 + gain_lo) / 20
        c_hi = ((r + qu)**2 + gain_hi) / 20
        assert 0 < h_lo <= h_hi and 0 < c_lo <= c_hi
        s_lo = lower + 2 * d_lo
        s_hi = min(upper + 2 * d_hi, 2 * (1 - ql))
        assert 0 <= s_lo <= s_hi
        shift_lo = d_lo * lower + d_lo**2
        shift_hi = d_hi * upper + d_hi**2

        def full_floor(bracket_lo, bracket_hi, lambda_plus):
            assert 0 < bracket_lo <= bracket_hi
            factor = lambda_plus / 6
            guard = hi(max(qu * factor, 120 * factor**2 * qu * h_hi / bracket_lo))
            guard += theta * hi(max(1, h_hi / c_lo))
            if guard > 1:
                return scalar
            intercept = lo(h_lo) - hi(qu * bracket_hi / 120)
            intercept -= theta * hi(c_hi) + k * t_full * extra_trace
            cancellation_slope = hi(qu / 120) * (1 + s_hi / (2 * r))
            slope = signal_slope + cancellation_slope + theta / 4
            return support(weight, intercept, slope, trace_factor)

        best = (restricted, "kernel")
        for lam in (F(1, 2), F(1), F(3, 2)):
            bracket_lo = r**2 + r * s_lo + s_lo**2 / (4 * lam) + (1 + lam) * shift_lo
            bracket_hi = r**2 + r * s_hi + s_hi**2 / (4 * lam) + (1 + lam) * shift_hi
            full = full_floor(bracket_lo, bracket_hi, 1 + lam)
            if full > best[0]:
                best = full, "full-space"
            if full > MARGIN:
                return best

        if ql < 1:
            extra_hi = (r + 1 - ql) * s_hi - ql * s_lo**2 / (2 * (1 - ql))
            if r + 1 - ql >= ql * s_hi / (1 - ql):
                extra_hi = (r + 1 - ql) * s_hi - ql * s_hi**2 / (2 * (1 - ql))
        else:
            assert s_hi == 0
            extra_hi = F(0)
        assert r + 1 >= 2 * qu and extra_hi >= 0
        full = full_floor(r**2 + shift_lo, r**2 + shift_hi + extra_hi, F(1))
        if full > best[0]:
            best = full, "full-space"
        return best

    if large_spread <= MARGIN:
        return large_spread, ()
    step = 2 * (1 - b_lo) / PARTS
    slices = []
    for i in range(PARTS if step else 1):
        value, method = deficit_floor(i * step, (i + 1) * step)
        if value <= MARGIN:
            return value, ()
        slices.append((value, method))
    return min(large_spread, *(value for value, _ in slices)), tuple(
        method for _, method in slices
    )


def residual():
    covered = []
    for ql, qu in zip(Q_EDGES, Q_EDGES[1:]):
        slice_counts = Counter()
        leaf_counts = Counter()

        def coupled(cell):
            value, methods = coupled_floors(cell)
            if value > MARGIN:
                assert len(methods) == PARTS
                slice_counts.update(methods)
                leaf_counts["full-space and kernel" if len(set(methods)) == 2
                            else methods[0]] += 1
            return value

        methods = (
            ("entry cap", lambda cell: None if cell[2] + cell[4] > 1 else F(0)),
            ("coupled Gram cofactor", coupled),
        )
        group = ref["cover"]((*BOX, ql, qu), (0, 1, 2), methods, 36)
        assert sum(leaf_counts.values()) == group["methods"]["coupled Gram cofactor"]
        assert sum(slice_counts.values()) == PARTS * sum(leaf_counts.values())
        covered.append({
            **group,
            "small_spread_leaf_counts": dict(leaf_counts),
            "small_spread_slice_counts": dict(slice_counts),
        })
    return covered


def main():
    assert 0 < SPREAD_CUT < ref["spread"]
    assert Q_EDGES[0] == 0 and Q_EDGES[-1] == 1
    assert all(ql < qu for ql, qu in zip(Q_EDGES, Q_EDGES[1:]))
    preliminary = ref["check_preliminary"]()
    exterior = ref["exterior"](BOX, F_JOIN)
    checks = residual()
    all_checks = [*checks, *exterior["exterior"], *exterior["concavity_endpoints"], exterior["high_f_cap"]]
    assert all(group["minimum_floor_down_1e12"] > MARGIN for group in all_checks)
    result = {
        "trial": TRIAL, "crossing": s, "strict_working_margin": MARGIN,
        "predecessor_head": PREDECESSOR_HEAD, "predecessor_verifier_sha256": PREDECESSOR_SHA256,
        "preliminary": preliminary, "y_window": [ref["Y_LO"], ref["Y_HI"]],
        "residual_y_f": BOX, "residual_q": [Q_EDGES[0], Q_EDGES[-1]],
        "entry_cap": "f+q<=1",
        "spread_cut": SPREAD_CUT, "deficit_parts": PARTS, "exterior_f_join": F_JOIN,
        "residual_minimum_floor_down_1e12": min(group["minimum_floor_down_1e12"] for group in checks),
        "total_minimum_floor_down_1e12": min(group["minimum_floor_down_1e12"] for group in all_checks),
        "total_leaves_and_endpoint_checks": sum(group["closed_leaves"] for group in all_checks),
        "residual_leaves": sum(group["closed_leaves"] for group in checks),
        **exterior, "residual": checks, "uncovered_admissible_regions": [],
    }
    print(json.dumps(result, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
