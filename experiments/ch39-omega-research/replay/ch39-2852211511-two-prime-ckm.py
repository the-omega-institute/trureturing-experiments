#!/usr/bin/env python3
"""Certify fixed-phase CKM and gauge compatibility at one actual zeta zero."""

from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

ORDINAL = 2_852_211_511
SCALE = 10**18
GAUGE_SCALE = 10**12
CENTER_TIME = "26.90320645"
FIT_CENTER = ("-0.04834730011627", "-0.18590943564566")
INTEGER_CAP = 1293
FROZEN_COLUMNS = ((10, 50, 342), (11, 107, 2483))
SOURCES = {
    "ch39-six-actual-gauge-flavor-closure.json":
        "6cd72f20609ae46d88f0e8d23a45348799585b1fcac3a2524bf893ccefffd9f9",
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    "ch39-fixed-angle-top-exact-gauge-density.py":
        "41e4efd3fbcde6a973b2000cd29f83e614a323187b6ce0e5c3a9fd8174465761",
    "ch39-two-prime-schur-ckm.py":
        "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9",
    "ch39-integer-prime-clock-ckm.py":
        "1b0f2102c72fe5adaba4a4cdd3a8a1120049d9dd114b66bfa4d56024bb21e61d",
    "ch39-frozen-prime-amplitude-holdouts.py":
        "a4d54f6380e487a61de383ac00c21e1e0801d7dcfa3c10fe2ca809a44cb8c4e8",
    "ch39-central-ckm-amplitude-exhaustion.py":
        "e9eb327d8cc202b3b881e1d6685da6d8618b882a2fd7709989aacdf22a619cf0",
}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    path = Path(__file__).with_name(name)
    data = path.read_bytes()
    require(sha256(data).hexdigest() == SOURCES[name], f"source digest: {name}")
    return json.loads(data) if path.suffix == ".json" else run_path(str(path))


def ticks(value, scale=SCALE):
    scaled = value * scale
    return (int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz()))


def zero_clocks():
    previous = load("ch39-six-actual-gauge-flavor-closure.json")
    row, = (entry for entry in previous["outer_rows"] if entry["ordinal"] == ORDINAL)
    zero = row["zero"]
    lo, hi = (arb(n) / zero["outer_denominator"] for n in zero["outer"])
    inner_lo, inner_hi = (arb(tuple(endpoint)) for endpoint in zero["inner"])
    require(lo < inner_lo < inner_hi < hi, "nested dyadic isolation")
    counts = tuple(t.zeta_nzeros() for t in (lo, hi))
    require(counts == (ORDINAL - 1, ORDINAL), "full-strip ordinal counts")
    hardy = load("ch39-two-fixed-mass-actual-zeros.py")["hardy_sign"]
    signs = (hardy(inner_lo), hardy(inner_hi))
    require(signs == (-1, 1), "strict inner Hardy sign change")
    gamma = inner_lo.union(inner_hi)
    a, b, c = ((1 - arb(j) / 1734).acos() for j in (244, 724, 804))
    clock = gamma * (b - a) / (2 * arb.pi())
    u = clock - clock.floor().unique_fmpz()
    lift = row["clocks"]["lift"]
    d = lift - gamma * (c - b) / (2 * arb.pi())
    require(arb(".505") < u < arb(".995") and 0 < d < arb("93.45e-9"),
            "stable first clock and positive outer-branch angle")
    eta = acb(0, gamma * (arb(3)/2).log()).exp()
    z2, z3 = (acb(0, gamma * arb(p).log()).exp() for p in (2, 3))
    require(eta.overlaps(z3 * z2.conjugate()), "original positive relative phase")
    return d, eta, {
        "ordinal": ORDINAL,
        "outer": zero["outer"],
        "outer_denominator": zero["outer_denominator"],
        "inner_dyadic_endpoints": zero["inner"],
        "counts": tuple(int(value.unique_fmpz()) for value in counts),
        "inner_hardy_signs": signs,
        "u_turns": ticks(u),
        "difference_clock_lift": lift,
        "d_nanoturns": ticks(d * 10**9),
        "relative_phase_real_imag": (ticks(eta.real), ticks(eta.imag)),
    }


def readout(amplitudes, eta, integer, holdout):
    values = integer["spectral_readout"](*amplitudes, eta)
    rho, signed_j = holdout["observables"](*amplitudes, eta)
    require(rho.overlaps(values[-1]), "independent rho readouts agree")
    windows = dict(zip(integer["NAMES"], map(ticks, values), strict=True))
    windows["signed_J"] = ticks(signed_j)
    windows["windows"] = dict(zip(integer["NAMES"], (
        "below" if value < arb(lo) else "above" if value > arb(hi)
        else "inside" if arb(lo) < value < arb(hi) else "unresolved"
        for value, (lo, hi) in zip(values, integer["BOX"], strict=True)
    ), strict=True))
    return windows


def central_fit(eta, ckm, holdout, integer):
    fit = load("ch39-central-ckm-amplitude-exhaustion.py")
    v, _, target = ckm["matrix"](tuple(map(arb, ckm["CENTRAL"])))
    x, y = (tuple(acb(row[j]) / k for row in v) for j, k in ((1, 50), (2, 1)))
    # s = 1/z gives the same phase tests after multiplication by |s|^4.
    reversed_coefficients = tuple(triple[::-1] for triple in holdout["polynomial_data"](x, y))
    evaluate = fit["phase_function"](reversed_coefficients, eta)
    with redirect_stdout(sys.stderr):
        _, _, root = fit["isolate"](evaluate, FIT_CENTER, (1, 1, 1))
    s = acb(*root)
    require(not s.contains(0), "reciprocal chart away from infinity")
    z = 1 / s
    a, b, a_mod, b_mod = holdout["amplitudes"](x, y, z)
    require(all(value > 0 for value in (*a_mod, *b_mod)), "six positive amplitudes")
    # At the exact root positivity of q_i conjugate(q_0) eta^(-i)
    # gives b_i/a_i = beta eta^i |b_i/a_i| with the same unit beta.
    phases = tuple(value / magnitude for value, magnitude in zip(a, a_mod, strict=True))
    gram = holdout["gram"](a_mod, b_mod, eta)
    require(all((phases[i] * gram[i][j] * phases[j].conjugate()).overlaps(target[i][j])
                for i in range(3) for j in range(3)), "rephased Gram enclosure")
    result = readout((a_mod, b_mod), eta, integer, holdout)
    require(set(result["windows"].values()) == {"inside"} and result["signed_J"][0] > 0,
            "positive central fit")
    return {
        "reciprocal_chart_real_imag": tuple(map(ticks, root)),
        "A": tuple(map(ticks, a_mod)),
        "B": tuple(map(ticks, b_mod)),
        "readout": result,
    }


def minimum_integer(eta, ckm, integer, holdout):
    tiles = 6
    bounds = integer["box_bounds"](ckm["matrix"], tiles)
    cosines = tuple(integer["outward"]((eta**power).real) for power in (1, 2))
    counts, candidates = integer["sieve"](INTEGER_CAP, bounds, cosines)
    best = None
    inside = outside = 0
    for a, b in candidates:
        state = integer["classify"](integer["spectral_readout"](a, b, eta))
        require(state != "unresolved", f"unresolved integer profile {(a, b)}")
        if state == "inside":
            inside += 1
            candidate = (max(*a, *b), a, b)
            best = candidate if best is None else min(best, candidate)
        else:
            outside += 1
    require(best is not None and counts["triples_all_minors"] == inside + outside,
            "complete terminal classifications and a witness")
    cap, a, b = best
    result = readout((a, b), eta, integer, holdout)
    require(set(result["windows"].values()) == {"inside"} and result["signed_J"][0] > 0,
            "all five windows and positive CP for the minimum")
    return {
        "searched_cap": INTEGER_CAP,
        "tiles_per_axis": tiles,
        "integer_sieve_bound_denominator": integer["SCALE"],
        "diagonal_02_12_and_minors_01_02_12": bounds,
        "cos_phi_and_cos_2phi": cosines,
        "sieve_counts": counts,
        "inside": inside,
        "outside": outside,
        "unresolved": 0,
        "minimum_maximum_coefficient": cap,
        "A": a,
        "B": b,
        "readout": result,
    }


def gauge_crossing(d):
    gauge = load("ch39-fixed-angle-top-exact-gauge-density.py")
    with redirect_stdout(sys.stderr):
        flow, _ = gauge["setup"]()
    # The inherited omitted-heat bounds use these weakened spectral gaps.
    shift = 6 * arb(2).sqrt() * abs(d)
    gap = arb(".12").sqrt()
    require(shift < gap and (gap - shift)**2 > arb(".11999")
            and (1 - shift)**2 > arb(".99"), "outer-angle full-tower bounds")
    masses = tuple((arb(m)/flow.mu0)**2 + 2*(q*(flow.kk//flow.mu0)*d)**2
                   for q, _, _, _, m in flow.fields)
    top_lo, top_hi = gauge["TOP"]
    bracket_lo, bracket_hi = "0.86198", "0.8622"
    top_intervals = ((top_lo, top_hi), (top_lo, top_lo), (top_hi, top_hi),
                     (bracket_lo, bracket_lo), (bracket_hi, bracket_hi),
                     (bracket_lo, bracket_hi))
    residuals = []
    results = {}
    for lo, hi in top_intervals:
        root, residual, left, right, rate = gauge["evolve"](
            flow, masses, arb(lo).union(arb(hi)), Fraction(CENTER_TIME))
        residuals.append(residual)
        results[lo if lo == hi else f"{lo}..{hi}"] = {
            "t12": ticks(root, GAUGE_SCALE),
            "mu12_gev": ticks(flow.mu0 * root.exp(), 1),
            "D23_at_t12": ticks(residual, GAUGE_SCALE),
            "D12_left_time_face": ticks(left, GAUGE_SCALE),
            "D12_right_time_face": ticks(right, GAUGE_SCALE),
            "physical_D12_rate_upper": ticks(rate, GAUGE_SCALE)[1],
        }
    require(residuals[1] > 0 > residuals[2], "strict full top-band endpoint signs")
    require(residuals[3] > 0 > residuals[4], "strict narrow top-bracket endpoint signs")
    return {
        "direct_full_tower_perturbation_cap": "1e-18",
        "top_crossing_open_bracket": (bracket_lo, bracket_hi),
        "log_scale_time_center": CENTER_TIME,
        "log_scale_time_face_half_width": str(gauge["HALF_WIDTH"]),
        "flow_step_cap": str(gauge["STEP"]),
        "flow_tick_denominator": GAUGE_SCALE,
        "flow": results,
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    d, eta, evidence = zero_clocks()
    ckm = load("ch39-two-prime-schur-ckm.py")
    integer = load("ch39-integer-prime-clock-ckm.py")
    holdout = load("ch39-frozen-prime-amplitude-holdouts.py")
    columns = FROZEN_COLUMNS
    old = readout(columns, eta, integer, holdout)
    require(old["signed_J"][1] < 0, "negative signed holdout CP")
    data = {
        "sources_sha256": SOURCES,
        "tick_denominator": SCALE,
        "precision_bits": ctx.prec,
        "primes": (2, 3),
        "row_characters": (0, 1, 2),
        "zero": evidence,
        "gauge_crossing": gauge_crossing(d),
        "closed_reference_windows": dict(zip(integer["NAMES"], integer["BOX"], strict=True)),
        "old_integer_holdout": {"A": columns[0], "B": columns[1], "readout": old},
        "central_real_fit": central_fit(eta, ckm, holdout, integer),
        "minimum_integer_box_fit": minimum_integer(eta, ckm, integer, holdout),
    }
    print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
