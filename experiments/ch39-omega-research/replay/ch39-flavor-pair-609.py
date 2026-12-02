#!/usr/bin/env python3
"""Replay equal-weight 609 routing with the certified natural flavor pairs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-actual-phase-609-stiffness.py":
        "c4ea974dbfbfc53841dc651d171c8327aa0b91fcc60e68343edcb4f29d1f1669",
    "ch39-actual-phase-609-stiffness.json":
        "2a005678dc14869808d05c9f40ee6880ac80b779ec0ef101882af328c3731829",
    "ch39-c5-serre-curvature.py":
        "438f805d1522e5a8289f3d78a96202aa64358ecabbefa0178cb19adcaea29f1b",
    "ch39-natural-coherent-two-prime-five-zeros.py":
        "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d",
    "ch39-natural-coherent-two-prime-five-zeros.json":
        "1bbef722d770a9c0b2fea903873a204b32b2af9d665e9940a4933cc4ea34f0b3",
    "ch39-three-scale-reflected-zero-pairs.py":
        "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473",
}
PAIRS = {
    1: (29, 431),
    8533062591: None,
    9246927185: (29, 443),
    11261467729: None,
    17407131733: (31, 389),
}
TICKS = 10**18
ANGLE_TICKS = 10**26
FORCE_TICKS = 10**23
CURVATURE_TICKS = 10**14


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def checked(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[name], name)
    return run_path(str(path)) if path.suffix == ".py" else json.loads(path.read_text())


def dyadic(pair):
    numerator, exponent = pair
    value = arb(numerator) * arb(2)**exponent
    require(value.is_exact(), "exact dyadic input")
    return value


def height_and_clocks(row, records, pairs, outer, pi):
    ordinal, zero = row["ordinal"], row["zero"]
    if ordinal == 1:
        first = acb.zeta_zero(1)
        require(first.real == arb(1)/2 and first.imag > 0, "first positive critical-line zero")
        height = first.imag
    else:
        record = records[ordinal]
        require(tuple(zero["outer"]) == record[4]
                and zero["outer_denominator"] == pairs["DYADIC_DENOMINATOR"],
                "same two published outer count endpoints")
        a, b = (arb(k)/zero["outer_denominator"] for k in zero["outer"])
        lo, hi = map(dyadic, zero["inner"])
        require(a.is_exact() and b.is_exact() and a < lo < hi < b, "nested height box")
        require((a.zeta_nzeros(), b.zeta_nzeros()) == (ordinal-1, ordinal), "full-strip counts")
        hardy = outer["hardy_sign"]
        require([hardy(lo), hardy(hi)] == zero["hardy_signs"] and hardy(lo) == -hardy(hi),
                "Hardy signs on exact inner endpoints")
        height = lo.union(hi)
    a, b, c = ((1-arb(j)/1734).acos() for j in (244, 724, 804))
    first, difference = (b-a)*height/(2*pi), (c-b)*height/(2*pi)
    first_lift = first.floor().unique_fmpz()
    nearest_lift = (difference+arb(1)/2).floor().unique_fmpz()
    require(first_lift is not None and nearest_lift is not None, "unique clock branches")
    u, d = first-int(first_lift), int(nearest_lift)-difference
    return height, u, d, int(nearest_lift)


def flavor_witness(flavor, flavor_inputs, height, candidate, outward):
    p, q = candidate["p"], candidate["q"]
    perm = tuple(candidate["permutation"])
    require(perm == (2, 1, 0), "published PDG row order")
    primes = (p, q)
    columns = tuple(acb(0, -height*arb(prime).log()).exp()/arb(prime).sqrt() for prime in primes)
    clock = tuple(acb(0, height*arb(prime).log()).exp() for prime in primes)
    for z, alpha, prime in zip(clock, columns, primes, strict=True):
        require(abs(z/arb(prime).sqrt()-alpha.conjugate()) < arb("1e-21"),
                "routing phase is conjugate to the Dirichlet phase")
        require(abs(alpha).overlaps(1/arb(prime).sqrt()), "natural Dirichlet amplitude")
    alpha, beta = columns
    total = 1 + 1/arb(p*q) + abs(alpha+beta)**2
    model = (1/(p*q*total), abs(alpha+beta)**2/total, 1/total)
    model = tuple(model[j] for j in perm)
    require(all(arb(lo)/TICKS < value < arb(hi)/TICKS for value, (lo, hi)
                in zip(model, candidate["light_moduli_squared"], strict=True)), "published light line")
    t23, t13 = map(flavor["rational"], candidate["free_coordinates"])
    t12, cos_delta = flavor["eliminated_angles"](t23, t13, model)
    witness = flavor["reconstruct"](alpha, beta, perm, (t12, t23, t13, cos_delta.acos()),
                                    flavor_inputs["matrix"])
    require(witness["det_K"][0] > 0 and witness["J"][0] > 0, "positive kernel and signed J")
    return clock, {"primes": list(primes), "row_exponents": list(perm), "replay": witness,
                   "column_amplitude_ticks": [outward(abs(a), TICKS) for a in columns]}


def routed_readings(short, trial, clock, d, lam, pi, routes):
    t, sigma = abs(d), -1 if d < 0 else 1
    average = sum(clock)/2
    tangent_phase = acb(0, 2*pi*d).exp()
    w = average*acb(0, pi*sigma*(t+arb(1)/2)).exp()
    sine, cosine = (pi*t).sin_cos()
    tilt = 2*sine/lam
    xi, g = tilt*w, w*acb(cosine, sigma*sine)
    tilt_error = abs(xi-average*(tangent_phase-1)/lam)
    tangent_error = abs(g-acb(0, sigma)*average*tangent_phase)
    require(tilt_error < arb("1e-14") and tangent_error < arb("1e-19"),
            f"signed finite exponential and its derivative: {tilt_error}, {tangent_error}")
    log_z, mean, imag, square = short["enclosed_moments"](xi, g, *routes)
    require(abs(log_z-trial["log_trace"](routes[0], tilt, w)) < arb("1e-15"),
            "complete positive exponent sum agrees with the original replay")
    variance = square-mean**2
    require(variance > 0, "strict Gibbs variance")
    force = 2*pi*lam*mean
    statistical_second = (2*pi)**2*(routes[0]*routes[1]*variance-sigma*lam*imag)
    return average, log_z, force, statistical_second


def gauge_readings(flow, top, gauge, outer_end, record, d, u, lift, outward):
    branch, log_scale, ordinal, published_lift, _, short_box, cap = record
    distance = min(abs(u-wall) for wall in (0, arb(1)/2, 1))
    require(distance > arb(gauge["ETA"]) and lift == published_lift
            and arb(short_box[0]) < d < arb(short_box[1]), "original non-wall gauge clocks")
    stop = arb(log_scale)
    state = flow(d, top).end_state(stop)
    require(all(a > 10 for a in state[:3]) and state[-1] < 0, "physical gauge endpoint")
    d12, d23 = state[3:5]
    spread = max(abs(x).abs_upper() for x in (d12, d23, d12+d23))
    require(spread < arb(cap) < arb(gauge["SPREAD_LIMIT"]), f"full top-band spread for {ordinal}")
    gauge["check_grid_margin"](require, outer_end, cap)
    return {"branch": branch, "log_mu_over_1TeV": log_scale, "difference_lift": lift,
            "first_clock_wall_distance_lower_ticks": outward(distance, TICKS)[0],
            "top_yukawa_band": ["0.8573", "0.8659"], "full_top_spread_strict_upper": cap,
            "full_top_spread_recomputed_upper_ticks": outward(spread, TICKS)[1],
            "finite_grid_spread_margin_strict_upper": "4e-8"}


def dynamics(short, trial, flat, variation, cyclic, old, height, clock, d, pi, lam, routes):
    outward = trial["outward"]
    t, sign = abs(d), -1 if d < 0 else 1
    average, log_z, force, statistical_second = routed_readings(short, trial, clock, d, lam, pi, routes)
    required = force/t
    # The wall and the smooth family share the matter drift estimate.
    drift = variation(t.upper(), pi, 2214, 40518)
    error = arb(0, drift.abs_upper())
    wall_stiffness = flat+error
    wall_outward = t*wall_stiffness-force
    wall_second = wall_stiffness-statistical_second
    require(wall_outward > 0 or wall_outward < 0, "strict wall nonstationarity")
    smooth = arb(cyclic["LOWER"]).union(arb(cyclic["UPPER"]))
    smooth_outward = t*(smooth-required)
    smooth_second = smooth-statistical_second
    conditional_second = required+2*error-statistical_second

    prior_clock = tuple(acb(0, height*arb(p).log()).exp() for p in (2, 3))
    _, _, prior_force, _ = routed_readings(short, trial, prior_clock, d, lam, pi, routes)
    a, b = old["required_stiffness_ticks"]
    prior_required = prior_force/t
    require(arb(a)/CURVATURE_TICKS < prior_required < arb(b)/CURVATURE_TICKS,
            "original (2,3) stiffness agrees with published replay")
    if smooth_outward > 0 or smooth_outward < 0:
        disposition = "excluded by smooth stiffness"
    else:
        require(arb(cyclic["LOWER"]) < required < arb(cyclic["UPPER"]),
                "conditional case strictly inside the cyclic stiffness bounds")
        require(conditional_second > 0 or conditional_second < 0,
                "strict conditional curvature sign")
        disposition = ("conditional short-line minimum" if conditional_second > 0
                       else "conditional short-line maximum")
    return {
        "log_trace_per_mark_ticks": outward(log_z, TICKS),
        "route_average_ticks": [outward(x, TICKS) for x in (average.real, average.imag)],
        "statistical_outward_force_ticks": outward(force, FORCE_TICKS),
        "required_stiffness_ticks": outward(required, CURVATURE_TICKS),
        "statistical_second_ticks": outward(statistical_second, CURVATURE_TICKS),
        "flat_outward_slope_ticks": outward(wall_outward, FORCE_TICKS),
        "flat_signed_slope_ticks": outward(sign*wall_outward, FORCE_TICKS),
        "flat_second_ticks": outward(wall_second, CURVATURE_TICKS),
        "smooth_outward_slope_ticks": outward(smooth_outward, FORCE_TICKS),
        "smooth_signed_slope_ticks": outward(sign*smooth_outward, FORCE_TICKS),
        "smooth_second_ticks": outward(smooth_second, CURVATURE_TICKS),
        "point_drift_upper_ticks": outward(drift, TICKS)[1],
        "chi_A_necessary_ticks": outward(required+error, CURVATURE_TICKS),
        "stationary_total_second_ticks": outward(conditional_second, CURVATURE_TICKS),
        "original_2_3_required_stiffness_ticks": outward(prior_required, CURVATURE_TICKS),
        "disposition": disposition,
    }


def certificate():
    ctx.prec, ctx.threads = 256, 1
    short = checked("ch39-actual-phase-609-stiffness.py")
    prior = checked("ch39-actual-phase-609-stiffness.json")
    cyclic = checked("ch39-c5-serre-curvature.py")
    flavor = checked("ch39-natural-coherent-two-prime-five-zeros.py")
    published = checked("ch39-natural-coherent-two-prime-five-zeros.json")
    gauge = checked("ch39-three-scale-reflected-zero-pairs.py")
    trial = short["load_source"](*short["TRIAL"])
    routed, _ = (trial["load_source"](*entry) for entry in trial["SOURCES"])
    _, flavor_inputs = (flavor["source"](*entry) for entry in flavor["SOURCES"])
    routes = tuple(trial[key] for key in ("MARKS", "SOURCES_COUNT", "RECEIVERS"))
    pi, lam, outward = arb.pi(), trial["real"](trial["LAMBDA"]), trial["outward"]
    require(routes == (609, 21, 29) and lam.overlaps(arb("5e-8")), "original routed inputs")
    shell = routed["load"]("ch39-berend-c3-all-temperature.py")
    require(shell["shell_multiplicities"]() == (7, 6), "7,6,6 shell weights")
    variation = shell["load_source"](*shell["VARIATION"])["variation"]
    require(variation(arb(cyclic["RADIUS"]), pi, 2214, 40518) < arb(cyclic["DRIFT"]),
            "full-window curvature drift")
    flat, _, _ = shell["load_source"](*shell["WALL"])["curvature"](pi, lam)
    require(arb("18.2125926048") < flat < arb("18.2125926051"), "integer wall curvature")
    cyclic["check_curvature"](pi, lam)

    gauge_outer = gauge["check_source"]()
    outer_end = arb(gauge_outer["STOP"])
    flow, top = gauge["heat_flow"](gauge_outer, outer_end)
    records = {record[2]: record for record in gauge["WITNESSES"]}
    prior_rows = {row["ordinal"]: row for row in prior["witnesses"]}
    require(set(records) == set(PAIRS)-{1} and published["pair_count"] == 9744
            and published["permutations"] == 6 and published["rho"] == "1/2500",
            "complete published flavor domain and original gauge candidate set")
    require({row["ordinal"] for row in published["ordinals"]} == set(PAIRS), "five published zeros")

    rows = []
    for row in published["ordinals"]:
        n = row["ordinal"]
        candidates = row["component_survivors"]
        require(all(c["status"] in {"inside", "outside"} and not c.get("unresolved_boxes_theta23_theta13")
                    for c in candidates), "no unresolved flavor boxes")
        positives = [c for c in candidates if c["status"] == "inside"]
        expected = [PAIRS[n]] if PAIRS[n] else []
        require([(c["p"], c["q"]) for c in positives] == expected, "unique public flavor pair")
        if not positives:
            continue
        height, u, d, lift = height_and_clocks(row, records, gauge, gauge_outer, pi)
        clock, witness = flavor_witness(flavor, flavor_inputs, height, positives[0], outward)
        result = {"ordinal": n, "height_certificate": row["zero"],
                  "first_clock_ticks": outward(u, TICKS), "signed_angle_ticks": outward(d, ANGLE_TICKS),
                  "routing_prime_phase_ticks": [[outward(z.real, TICKS), outward(z.imag, TICKS)] for z in clock],
                  "natural_flavor": witness}
        if n == 1:
            require(abs(d) > arb(cyclic["RADIUS"]), "first zero outside original gauge angle domain")
            result["gauge"] = "low control outside the original short-angle domain"
        else:
            result["609"] = dynamics(short, trial, flat, variation, cyclic, prior_rows[n],
                                     height, clock, d, pi, lam, routes)
            result["gauge"] = gauge_readings(flow, top, gauge, outer_end, records[n], d, u, lift, outward)
        print(f"{n}: {result.get('609', {}).get('disposition', result['gauge'])}", file=sys.stderr,
              flush=True)
        rows.append(result)
    return {
        "source_sha256": INPUTS,
        "arb_bits": ctx.prec,
        "normalization": {"M0_GeV": 2*10**16, "light_mass_GeV": 10**9, "lambda": "1/20000000",
                          "marks": routes[0], "sources": routes[1], "receivers": routes[2],
                          "angle_unit": "turns", "routing": "(p^(+i*gamma)+q^(+i*gamma))/2"},
        "denominators": {"readout": TICKS, "angle": ANGLE_TICKS, "force": FORCE_TICKS,
                         "curvature": CURVATURE_TICKS},
        "smooth_radius_turns": cyclic["RADIUS"],
        "smooth_curvature_and_stiffness_open": [cyclic["LOWER"], cyclic["UPPER"]],
        "smooth_curvature_drift_strict_upper": cyclic["DRIFT"],
        "flavor_excluded_gauge_ordinals": [n for n in records if not PAIRS[n]],
        "rows": rows,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        result = certificate()
    if args.compare:
        require(result == json.loads(args.compare.read_text()), "published certificate comparison")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
