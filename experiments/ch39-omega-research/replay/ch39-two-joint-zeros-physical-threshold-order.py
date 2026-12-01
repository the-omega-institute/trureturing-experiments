"""Replay the physical light-threshold order at two actual raw-mirror gauge roots."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS",
                 "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

COMMIT = "05efcc1ac314b775c3d8934820d139cfbca8266a"
BUNDLE_SHA256 = "81103ef7c2c5aadf45a40e5b0a3a0bb7322e45b9d77446b77f7156099234ae08"
SOURCES = (
    "actual-clock-square-roots", "affine-scale-two-loop", "all-phase-light-tower-floor",
    "all-strength-gauge-root-continuation", "all-strength-gauge-root-neighborhood",
    "arc-relative-determinant", "charged-down-branches", "charged-unification-decade",
    "closed-down-transverse-roots", "closed-down-two-loop-crossing",
    "closed-five-link-three-clock38", "closed-five-link-three-patches", "continuum-arc-two-loop",
    "continuum-charged-running", "equal-determinant-two-loop", "finite-phase-label-gauge",
    "flavour-symmetry-gap", "free-reference-chiral-gauge", "full-index-three-local-patches",
    "gauge-density-projection-compensated", "global-density-gauge-exclusion-area",
    "joint-gauge-chiral-index-area", "light-yukawa-full-magnetic-rectangles",
    "light-yukawa-magnetic-targets", "local-weyl-coordination", "native-color-masses",
    "one-doubled-replica-full-feedback", "prime-hardy-gram-gauge", "prime-only-thousand-gauge",
    "raw-mirror-amplitude-gauge-meetings", "refined-340-gauge", "refined-first-mass",
    "refined-nine-thresholds", "rh-driven-local-index-certificate", "rh-driven-local-index-search",
    "self-reference-global-joint", "sharp-gauge-taylor", "six-moving-thresholds",
    "two-arc-dilation-cutoffs", "two-loop-shell-separation", "uniform-square-three-meeting-energies",
    "unit-gauge-root-index-range-zero", "unit-joint-residual-exclusion", "weyl-full-clock-endpoint",
    "weyl-two-zero-clocks",
)
TARGETS = (99596, 4194321)
REFERENCE = 35
CHARGES = (1, -4, 6, 2, -3)
EXCEPTION = (2, "target", 1)
CUTS = {
    35: (24, 1876945321, 1876945322, (-1, 1)),
    99596: (41, 164158169232110419, 164158169232110421, (1, -1)),
    4194321: (41, 4918464076523573853, 4918464076523573855, (-1, 1)),
}
# Trial centers seed the interval proof. They carry no accuracy assumption.
ANCHORS = {
    99596: (("-.406414", "28.345419"), ("-.405831", "28.334318")),
    4194321: (("-.403473", "28.307363"), ("-.402887", "28.296095")),
}
BRANCH_RADII = (".0012", ".014")
WEIGHT = 16
RESIDUAL_STEPS = 16384
SCALE = 10**12


def stage_sources(checkout, directory):
    digest = sha256()
    hashes = {}
    for suffix in sorted(SOURCES):
        name = f"ch39-{suffix}.py"
        object_name = f"{COMMIT}:experiments/ch39-omega-research/replay/{name}"
        content = check_output(["git", "-C", str(checkout), "show", object_name])
        checksum = sha256(content)
        digest.update(name.encode("ascii") + b"\0" + checksum.digest())
        hashes[name] = checksum.hexdigest()
        (directory / name).write_bytes(content)
    assert digest.hexdigest() == BUNDLE_SHA256
    return hashes


def ticks(values, scale=SCALE):
    return [[int((v*scale).lower().floor().unique_fmpz()),
             int((v*scale).upper().ceil().unique_fmpz())] for v in values]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def exact(x):
    return arb(x.numerator)/x.denominator


def heights_and_levels(raw, arcs, model):
    heights, levels, records = {}, {}, {}
    for n, (bits, left, right, signs) in CUTS.items():
        with ctx.workprec(192):
            cuts = [arb(v)/2**bits for v in (left, right)]
            zero = acb.zeta_zero(n)
            assert zero.real == arb(1)/2 and cuts[0] < zero.imag < cuts[1]
            counts = [int(z.zeta_nzeros().unique_fmpz()) for z in cuts]
            assert counts == [n-1, n]
            hardy = []
            for cut in cuts:
                theta = acb(arb(1)/4, cut/2).lgamma().imag-cut*arb.pi().log()/2
                z = acb(arb(1)/2, cut).zeta()*acb(0, theta).exp()
                assert z.imag.contains(0) and not z.real.contains(0)
                hardy.append(1 if z.real > 0 else -1)
            assert tuple(hardy) == signs
            heights[n] = zero.imag
        spectrum = []
        for q in CHARGES:
            links = arcs.links(heights[n], q, raw=True)
            spectrum.append(arcs.certify_levels(links, arcs.float_levels(links)))
        levels[n] = spectrum
        records[n] = {
            "cut_ticks": [left, right], "cut_bits": bits, "counts": counts, "hardy_Z_signs": hardy,
            "height_e12": ticks([heights[n]])[0],
            "unwrapped_angles_rad_e12": ticks(
                (model["theta"](d)-model["theta"](244))*heights[n] for d in raw["MIRRORS"]),
            "E_by_charge_and_rank_e12": [ticks(row) for row in spectrum],
            "inertia_at_0_and_20000_per_charge": [[0, 9]]*5,
        }
    return levels, records


class GaugeCertificate:
    def __init__(self, raw, control, continuation):
        self.raw, self.continuation = raw, continuation
        self.refined = control["checked"]("refined-340-gauge")
        self.replica = control["checked"]("one-doubled-replica-full-feedback")
        self.feedback = control["checked"]("light-yukawa-full-magnetic-rectangles")
        self.point = control["checked"]("light-yukawa-magnetic-targets")
        free = control["checked"]("free-reference-chiral-gauge")
        self.gauge = self.replica["fixed_table_flow"](self.refined, free)
        self.feedback["check_inputs"](self.gauge, self.point,
                                      control["checked"]("flavour-symmetry-gap")["ckm"])
        self.model = free["same"]["load_model"]()
        native = self.gauge.charged["equal"]["native"]
        inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        self.arcs = raw["ArcSpectrum"](self.model, inertia)
        assert self.gauge.charged["charges"] == CHARGES == raw["CHARGES"]
        assert self.gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())

    def derivatives(self, table, box):
        gauge = self.gauge
        c = self.refined["preconditioner"](gauge.enclosure(table, None, *box, 64))
        assert c is not None
        rows = self.replica["weighted_rows"](c, gauge.rows)
        profile = self.continuation["make_profile"](gauge, self.point, table, None, *box)
        jac, ds = zip(*(self.continuation["adjoint_row"](gauge, row, box[0], profile)
                        for row in rows), strict=True)
        (a, b), (c, d) = jac
        norm = max((abs(1-a)+WEIGHT*abs(b)).upper(), (abs(1-d)+abs(c)/WEIGHT).upper())
        assert norm < 1, ticks([norm])
        return rows, jac, ds, norm

    def residual(self, table, p, rows, strength):
        endpoint = self.gauge.taylor(table, None, *p)
        pure = [dot(row, endpoint) for row in rows]
        if strength == 0:
            return pure
        integrate = self.feedback["normalized_feedback"]
        context = integrate.__globals__
        old_steps = context["STEPS"]
        try:
            context["STEPS"] = RESIDUAL_STEPS
            _, normalized, _ = integrate(self.gauge, self.point, table, None, p, rows, strength)
        finally:
            context["STEPS"] = old_steps
        return [value+strength*delta for value, delta in zip(pure, normalized, strict=True)]

    @staticmethod
    def trial(n, t):
        return tuple(((1-exact(t))*arb(left)+exact(t)*arb(right)).mid()
                     for left, right in zip(*ANCHORS[n], strict=True))

    @staticmethod
    def inverse_image(jac, residual):
        (a, b), (c, d) = jac
        r, s = residual
        determinant = a*d-b*c
        assert determinant > 0
        return ((b*s-d*r)/determinant, (c*r-a*s)/determinant)

    def branch(self, n, log_spectra):
        gauge = self.gauge
        table, thresholds = self.raw["threshold_table"](gauge, log_spectra[REFERENCE], log_spectra[n])
        strength = arb(0).union(1)
        heavy_floor = arb(self.raw["HEAVY_TEST"]).log()/2-arb(32).log()
        assert all(heavy_floor+f > 0 for f in gauge.flow["mass_shifts"](gauge.window[0]))

        def necessary_image(box, t):
            return self.feedback["parameter_image"](
                gauge, self.refined, self.point, table, None, None, box, t)

        outer, coverage = self.raw["constrain_roots"](gauge.window, necessary_image, strength, rounds=5)
        assert outer is not None
        _, outer_jac, _, outer_norm = self.derivatives(table, outer)
        half = Fraction(1, 2)
        center = self.trial(n, half)
        radii = tuple(map(arb, BRANCH_RADII))
        box = tuple(p+arb(0, r.upper()) for p, r in zip(center, radii, strict=True))
        w, length = box
        assert -arb(9)/20 < w < -arb(2)/5
        assert 12*gauge.log10 < length < 13*gauge.log10
        rows, jac, ds, norm = self.derivatives(table, box)
        center_res = self.residual(table, center, rows, exact(half))
        offsets = [r+arb(0, arb(1)/2)*d for r, d in zip(center_res, ds, strict=True)]
        errors = [[int(i == j)-v for j, v in enumerate(row)] for i, row in enumerate(jac)]
        displacement = [v-p for v, p in zip(box, center, strict=True)]
        mapped = [dot(row, displacement)-r for row, r in zip(errors, offsets, strict=True)]
        margins = [radius-abs(v).upper() for radius, v in zip(radii, mapped, strict=True)]
        assert all(m > 0 for m in margins), ticks(margins)
        dw, dL = self.inverse_image(jac, ds)
        gradients = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
        mass_slopes = [dL+f*dw for f in gradients]
        assert dw > 0 and dL < 0 and all(v < 0 for v in mass_slopes), ticks(mass_slopes)
        proof = {
            "thresholds": thresholds, "closed_window_contractions": coverage,
            "outer_J_e12": [ticks(row) for row in outer_jac],
            "outer_contraction_upper_e12": ticks([outer_norm])[0][1],
            "branch_box_e12": ticks(box), "branch_J_e12": [ticks(row) for row in jac],
            "branch_partial_strength_e12": ticks(ds), "branch_center_residual_e12": ticks(center_res),
            "branch_inward_margin_lower_e12": [lo for lo, _ in ticks(margins)],
            "branch_contraction_upper_e12": ticks([norm])[0][1],
            "parameter_strength_slopes_e12": ticks([dw, dL]),
            "mass_log_strength_slopes_e12": ticks(mass_slopes),
            "residual_steps_per_segment": RESIDUAL_STEPS,
        }

        def at(t):
            p = self.trial(n, t)
            assert all(v.contains_interior(mid) for v, mid in zip(box, p, strict=True))
            residual = self.residual(table, p, rows, exact(t))
            correction = self.inverse_image(jac, residual)
            root = tuple(v.intersection(mid+d) for v, mid, d in zip(box, p, correction, strict=True))
            return root, {
                "root_e12": ticks(root), "Q_in_1e15_GeV_e12": ticks([root[1].exp()/SCALE])[0],
                "preconditioned_residual_e12": ticks(residual),
            }

        return at, mass_slopes, proof


def masses(flow, log_spectra, n, root):
    w, length = root
    terms = [length+f for f in flow["mass_shifts"](w)]
    return {(q, tower, j): (v+term).exp()/SCALE
            for q, term, ref, target in zip(CHARGES, terms, log_spectra[REFERENCE],
                                            log_spectra[n], strict=True)
            for tower, levels in (("reference", ref), ("target", target))
            for j, v in enumerate(levels, 1)}


def copies(mass, *, omit_exception=False, charge=None):
    return [value for key, value in mass.items()
            if (key != EXCEPTION or not omit_exception) and (charge is None or key[0] == charge)
            for _ in range(12 if key[1] == "target" else 1)]


def order_stats(values):
    # Sort the lower and upper endpoints separately. Neither ordering needs
    # to coincide with the ordering of the unknown exact masses.
    lows = sorted(v.lower() for v in values)
    highs = sorted(v.upper() for v in values)
    return [lo.union(hi) for lo, hi in zip(lows, highs, strict=True)]


def aggregate(values):
    lower = [v.lower() for v in values]
    upper = [v.upper() for v in values]
    return {"min_e12": ticks([min(lower).union(min(upper))])[0],
            "max_e12": ticks([max(lower).union(max(upper))])[0]}


def endpoint_order(all_masses):
    a, b = TARGETS
    m = all_masses
    closest = {key: m[b, 0][key]/m[a, 1][key] for key in m[a, 0]}
    furthest = {key: m[b, 1][key]/m[a, 0][key] for key in m[a, 0]}
    assert len(closest) == 90
    assert all(v < 1 for key, v in closest.items() if key != EXCEPTION)
    assert furthest[EXCEPTION] < 1 < closest[EXCEPTION]

    ratios = {}
    for q in CHARGES:
        for tower in ("target", "reference"):
            ratios[f"{q}/{tower}"] = [
                {"rank": j, "min_e12": ticks([furthest[q, tower, j]])[0],
                 "max_e12": ticks([closest[q, tower, j]])[0]} for j in range(1, 10)]

    sorted_records, uniform = {}, {}
    for charge in (None, *CHARGES):
        label = "global" if charge is None else str(charge)
        lo = 12 if charge is None else 0
        block = set(range(lo+1, lo+13)) if charge in (None, 2) else set()

        if block:
            for n in TARGETS:
                low_mass, high_mass = m[n, 1][EXCEPTION], m[n, 0][EXCEPTION]
                others_min = order_stats(copies(m[n, 1], omit_exception=True, charge=charge))
                others_max = order_stats(copies(m[n, 0], omit_exception=True, charge=charge))
                if lo:
                    assert others_max[lo-1] < low_mass
                assert high_mass < others_min[lo]

        others_a = order_stats(copies(m[a, 1], omit_exception=True, charge=charge))
        others_b = order_stats(copies(m[b, 0], omit_exception=True, charge=charge))
        other_ratios = [y/x for x, y in zip(others_a, others_b, strict=True)]
        assert all(v < 1 for v in other_ratios)
        uniform[label] = {"always_strict_B_below_A_outside_block": len(other_ratios),
                          "exception_ranks": sorted(block), **aggregate(other_ratios)}
        for t, u in ((0, 0), (0, 1), (1, 0), (1, 1)):
            sa = order_stats(copies(m[a, t], charge=charge))
            sb = order_stats(copies(m[b, u], charge=charge))
            assert len(sa) == len(sb) == (585 if charge is None else 117)
            pair_ratios = [y/x for x, y in zip(sa, sb, strict=True)]
            reverse = block if (t, u) != (0, 1) else set()
            assert all((v > 1 if j in reverse else v < 1)
                       for j, v in enumerate(pair_ratios, 1)), (label, t, u, aggregate(pair_ratios))
            sorted_records.setdefault(label, {})[f"{t},{u}"] = {
                "B_above_A_ranks": sorted(reverse), **aggregate(pair_ratios),
                "sorted_ratios_e12": ticks(pair_ratios),
            }
    return ratios, sorted_records, uniform


def equality_and_diagonal(m, slopes):
    a, b = TARGETS

    def exception_ratio(t, u):
        return m[b, u][EXCEPTION]/m[a, t][EXCEPTION]

    # On a diagonal cell [l,r], each mass decreases. The opposite corners
    # therefore bound the same-strength ratio throughout the closed cell.
    grid = tuple(Fraction(i, 4) for i in range(5))
    diagonal = {}
    for key in m[a, 0]:
        lows = [m[b, right][key]/m[a, left][key] for left, right in zip(grid[:-1], grid[1:])]
        highs = [m[b, left][key]/m[a, right][key] for left, right in zip(grid[:-1], grid[1:])]
        cells = [v.lower().union(w.upper()) for v, w in zip(lows, highs, strict=True)]
        assert all((v > 1 if key == EXCEPTION else v < 1) for v in cells), (key, ticks(cells))
        diagonal["/".join(map(str, key))] = ticks(cells)

    # The contact values are unique by strict monotonicity. Fixed rational
    # brackets give attained sign witnesses on each indicated segment.
    graph = {}
    for t, lo, hi in ((Fraction(0), Fraction(3, 8), Fraction(1, 2)),
                      (Fraction(1, 4), Fraction(5, 8), Fraction(13, 16))):
        low, high = exception_ratio(t, lo), exception_ratio(t, hi)
        assert low > 1 > high, (t, ticks([low, high]))
        graph[str(t)] = {"u_bracket": [str(lo), str(hi)],
                         "endpoint_ratios_e12": ticks([low, high])}
    tl, th = Fraction(3, 8), Fraction(3, 4)
    low, high = exception_ratio(tl, 1), exception_ratio(th, 1)
    assert low < 1 < high, ticks([low, high])
    assert exception_ratio(0, 0) > 1
    # g'(t)=log(M_A)'(t)/log(M_B)'(g(t)); the secant form also covers endpoints.
    slope = slopes[a][3]/slopes[b][3]
    assert slope > 0
    return {
        "common_strength_ratio_cells": diagonal,
        "diagonal_cells_edges": list(map(str, grid)),
        "u_equal_brackets": graph, "t_at_u1_bracket": [str(tl), str(th)],
        "t_at_u1_endpoint_ratios_e12": ticks([low, high]),
        "curve_slopes_e12": ticks([slope])[0],
        "equal_mass_range_in_1e15_GeV_endpoints_e12": ticks([m[b, 1][EXCEPTION], m[a, 0][EXCEPTION]]),
    }


def probe_witnesses(masses_by_strength):
    a, b = TARGETS
    ma, mb = [masses_by_strength[n, 0] for n in TARGETS]
    sa, sb = (order_stats(copies(mass)) for mass in (ma, mb))
    between_min = (sb[0].upper()+sa[0].lower())/2
    between_exception = (sa[12].upper()+sb[12].lower())/2
    assert sb[0] < between_min < min(sa[0], sb[12])
    assert sa[23] < between_exception < sb[12]
    assert sb[11] < between_exception < min(sa[24], sb[24])
    power = 8192

    def response(mass, c):
        return sum((12 if key[1] == "target" else 1)/(1+(v/c)**power)
                   for key, v in mass.items())

    values = [response(mb, c)-response(ma, c) for c in (between_min, between_exception)]
    assert values[0] > 0 > values[1]
    return {"strength_pair": [0, 0], "exponent": power,
            "cut_masses_in_1e15_GeV_e12": ticks([between_min, between_exception]),
            "B_minus_A_trace_e12": ticks(values)}


def replay(directory, source_hashes):
    def load(suffix):
        return run_path(str(directory / f"ch39-{suffix}.py"))

    raw = load("raw-mirror-amplitude-gauge-meetings")
    control = raw["load"]("uniform-square-three-meeting-energies")
    certificate = GaugeCertificate(raw, control, raw["load"]("all-strength-gauge-root-continuation"))
    spectra, zeros = heights_and_levels(raw, certificate.arcs, certificate.model)
    logs = {n: [[e.log()/2-arb(32).log() for e in row] for row in rows]
            for n, rows in spectra.items()}
    trials = {
        TARGETS[0]: (0, "1/4", "3/8", "1/2", "3/4", 1),
        TARGETS[1]: (0, "1/4", "3/8", "1/2", "5/8", "3/4", "13/16", 1),
    }
    all_masses, slopes, branches = {}, {}, {}
    for n in TARGETS:
        at, slopes[n], branch = certificate.branch(n, logs)
        evaluations = {}
        for t in map(Fraction, trials[n]):
            root, evaluations[str(t)] = at(t)
            all_masses[n, t] = masses(certificate.gauge.flow, logs, n, root)
        branches[n] = {**branch, "certified_strengths": evaluations}
    native, sorted_endpoints, uniform = endpoint_order(all_masses)
    equality = equality_and_diagonal(all_masses, slopes)
    return {
        "format": "ch39-two-joint-zeros-physical-threshold-order/v1", "commit": COMMIT,
        "source_bundle_sha256": BUNDLE_SHA256, "source_sha256": source_hashes, "arb_bits": ctx.prec,
        "reference": REFERENCE, "targets_A_B": TARGETS, "charges": CHARGES,
        "copies": {"reference": 1, "target": 12}, "mass_unit_GeV": 10**15, "interval_ticks": SCALE,
        "zero_and_spectrum": zeros, "arc_first_pole_and_heavy_mode_test": certificate.arcs.first_pole_modes(),
        "all_strength_branches": branches, "native_independent_ratio_extrema_by_rank": native,
        "sorted_endpoint_certificates": sorted_endpoints, "uniform_sorted_order": uniform,
        "exception_equality": equality, "strictly_decreasing_probe_witnesses": probe_witnesses(all_masses),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True, help="existing cache for temporary pinned sources")
    parser.add_argument("--checkout", type=Path, default=Path(__file__).resolve().parents[3])
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    sys.dont_write_bytecode = True
    ctx.prec, ctx.threads = 160, 1
    with TemporaryDirectory(prefix="ch39-threshold-order-", dir=args.scratch) as temporary:
        directory = Path(temporary)
        source_hashes = stage_sources(args.checkout, directory)
        result = replay(directory, source_hashes)
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
