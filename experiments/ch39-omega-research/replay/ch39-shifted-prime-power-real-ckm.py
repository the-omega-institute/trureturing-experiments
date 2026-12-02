#!/usr/bin/env python3
"""Certify real source kernels using shifted prime powers at three zeta zeros."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
START_LIMIT = 609
MAX_DEPTH = 44
PHASE_STEM = "ch39-natural-two-source-cp-phase"
PHASE_CODE_SHA = "7f63fbd627256f5de2ec7ad89fde7fa038778c83431aa077b7424d78d87bc287"
PHASE_DATA_SHA = "5593dc72a3958eccf220915052d37d7d822c635b4afc8a8e55ff9b6b76188383"

# Each bracket fixes theta23 and gives rational endpoints for theta13.
BRACKETS = {
    9246927185: {
        267: ("2127/50000", "3/800", "1877/500000"),
        352: ("42351/1000000", "1921/500000", "1923/500000"),
    },
    17407131733: {
        288: ("431259/10000000", "9601/2500000", "4801/1250000"),
        557: ("17247/400000", "9357/2500000", "4679/1250000"),
    },
    1: {
        78: ("21543/500000", "1921/500000", "1923/500000"),
        85: ("537/12500", "1913/500000", "383/100000"),
        92: ("42813/1000000", "383/100000", "1917/500000"),
        99: ("21333/500000", "1917/500000", "1919/500000"),
        106: ("42519/1000000", "1917/500000", "1919/500000"),
        113: ("10593/250000", "1917/500000", "1919/500000"),
        120: ("10593/250000", "373/100000", "1867/500000"),
        555: ("21543/500000", "1919/500000", "1921/500000"),
        562: ("42939/1000000", "1921/500000", "1923/500000"),
        569: ("42813/1000000", "1913/500000", "383/100000"),
        576: ("21333/500000", "383/100000", "1917/500000"),
        583: ("42519/1000000", "383/100000", "1917/500000"),
        590: ("10593/250000", "383/100000", "1917/500000"),
        597: ("10593/250000", "373/100000", "1867/500000"),
    },
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rotated(sine, cosine, real, imag):
    return real * cosine + imag * sine, imag * cosine - real * sine


def strict_sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    return 0


class CKMBox:
    def __init__(self, height, row, phase, parent, matrix):
        self.phase = phase
        self.parent = parent
        self.matrix = matrix
        self.ordinal, self.p, self.q = (row[k] for k in ("ordinal", "p", "q"))
        require(tuple(row["permutation"]) == (2, 1, 0), "published CKM permutation")
        self.alpha, self.beta, self.left, self.light, self.model, gram_det = phase["source_data"](
            height, self.p, self.q, (2, 1, 0)
        )
        self.angle_box = [tuple(map(Fraction, axis)) for axis in parent["ANGLE_BOX"]]
        self.axes = [parent["interval"](axis) for axis in self.angle_box]
        self.axes[3] = self.axes[3].cos()
        self.domain = (self.angle_box[1], self.angle_box[2])
        self.rho = arb(1) / 2500
        self.det = self.rho / gram_det
        self.step = height * (arb(self.q) / self.p).log()
        rotation = self.alpha.conjugate() * self.beta * arb(self.p * self.q).sqrt()
        step_sine, step_cosine = self.step.sin_cos()
        require(rotation.real.overlaps(step_cosine) and rotation.imag.overlaps(-step_sine),
                "the ordered source product gives the negative phase rotation")
        original = {
            name: parent["interval"]([Fraction(x, parent["SCALE"]) for x in bounds])
            for name, bounds in row["all_compatible_K"].items()
        }
        self.original_cross = (original["Re_K_pq"], original["Im_K_pq"])
        self.original_diagonal_ratio = original["K_qq"] / original["K_pp"]
        require(self.original_cross[1] < 0 and self.det > 0, "original cross sign and positive determinant")

    def kernel(self, angles):
        return self.phase["kernel_enclosure"](
            angles, self.left, self.light, self.model, self.rho, self.matrix
        )[1]

    def exclude(self, sine, cosine):
        interval = self.parent["interval"]
        pending = [(self.domain, 0)]
        count, leaves = Counter(), Counter()
        minimum_gap = arb.pos_inf()
        while pending:
            bounds, depth = pending.pop()
            count["examined"] += 1
            angles, reason = self.phase["cover"](
                bounds, self.model, self.axes, self.parent["eliminated_angles"], interval
            )
            if reason:
                count[f"excluded_{reason}"] += 1
                leaves[depth] += 1
                continue
            values = self.kernel(angles)
            if values is not None:
                imag = rotated(sine, cosine, *values[1:3])[1]
                if strict_sign(imag):
                    minimum_gap = min(minimum_gap, abs(imag).lower())
                    count["excluded_phase"] += 1
                    leaves[depth] += 1
                    continue
            require(depth < MAX_DEPTH, f"unresolved phase box at {self.ordinal}: {bounds}")
            axis = depth % 2
            lo, hi = bounds[axis]
            mid = (lo + hi) / 2
            for half in ((lo, mid), (mid, hi)):
                child = list(bounds)
                child[axis] = half
                pending.append((tuple(child), depth + 1))
            count["split"] += 1
        require(count["examined"] == 2 * count["split"] + 1
                and sum(Fraction(k, 2**d) for d, k in leaves.items()) == 1,
                "closed boxes cover the original free rectangle")
        require(minimum_gap.is_finite() and minimum_gap > 0, "strict separating phase gap")
        return {
            "method": "closed_CKM_box",
            "box_counts": dict(count),
            "leaves_by_depth": dict(sorted(leaves.items())),
            "unresolved": 0,
            "strict_gap_floor": self.parent["outward"](minimum_gap)[0],
        }

    def segment(self, theta23, theta13, sine, cosine):
        rational, interval = self.parent["rational"], self.parent["interval"]
        t23, t13 = rational(theta23), interval(theta13)
        t12, cos_delta = self.parent["eliminated_angles"](t23, t13, self.model)
        require(-1 < cos_delta < 1, "continuous positive arccos branch")
        angles = (t12, t23, t13, cos_delta.acos())
        require(all(rational(lo) < x < rational(hi) for x, (lo, hi) in zip(angles, self.angle_box)),
                f"whole witness line segment strictly inside CKM box at {self.ordinal}")
        values = self.kernel(angles)
        require(values is not None and self.det > 0, "positive source spectrum along witness")
        kpp, real, imag, kqq = values
        real, imag = rotated(sine, cosine, real, imag)
        return angles, kpp, real, imag, kqq

    def witness(self, m, sine, cosine, coordinates):
        theta23, lo, hi = map(Fraction, coordinates)
        outward = self.parent["outward"]

        def endpoint(x):
            return self.segment(theta23, (x, x), sine, cosine)[3]

        a, b = endpoint(lo), endpoint(hi)
        sign = strict_sign(a)
        require(sign and strict_sign(b) == -sign, f"strict endpoint signs at {self.ordinal}, m={m}")
        coarse_signs = [outward(a), outward(b)]
        for _ in range(24):
            mid = (lo + hi) / 2
            value = endpoint(mid)
            mid_sign = strict_sign(value)
            if not mid_sign:
                break
            if mid_sign == sign:
                lo, a = mid, value
            else:
                hi, b = mid, value

        angles, kpp, real, _, kqq = self.segment(theta23, (lo, hi), sine, cosine)
        correlation = real / (kpp * kqq).sqrt()
        require(0 < abs(correlation) < 1 and strict_sign(correlation) == -strict_sign(sine),
                "strict correlation and independent orientation at the real-kernel root")
        log10 = arb(10).log()
        p_log = m * arb(self.p).log() / log10
        q_log = m * arb(self.q).log() / log10
        return {
            "m": m,
            "cross_sign": strict_sign(correlation),
            "theta23_theta13_seed": list(coordinates),
            "seed_endpoint_scaled_imag": coarse_signs,
            "certified_theta23_theta13_segment": [str(theta23), str(lo), str(hi)],
            "certified_endpoint_scaled_imag": [outward(a), outward(b)],
            "root_angles": list(map(outward, angles)),
            "root_normalized_real_correlation": outward(correlation),
            "root_unshifted_diagonal": list(map(outward, (kpp, kqq))),
            "intensity_multiplier_bases": [self.p, self.q],
            "intensity_multiplier_exponent": m,
            "log10_intensity_multipliers": list(map(outward, (p_log, q_log))),
            "log10_shifted_kernel_diagonal": list(map(outward, (
                p_log + kpp.log() / log10, q_log + kqq.log() / log10,
            ))),
            "log10_intensity_multiplier_ratio_q_over_p": outward(q_log - p_log),
            "all_fit_log10_shifted_diagonal_ratio_q_over_p": outward(
                q_log - p_log + self.original_diagonal_ratio.log() / log10
            ),
        }

    def scan(self):
        outer_excluded, refined_excluded, witnesses = [], [], []
        outer_gap = arb.pos_inf()
        coordinates = BRACKETS[self.ordinal]
        for m in range(1, START_LIMIT + 1):
            sine, cosine = (m * self.step).sin_cos()
            imag = rotated(sine, cosine, *self.original_cross)[1]
            if strict_sign(imag):
                require(m not in coordinates, "published phase bound must contain a validated witness")
                outer_excluded.append(m)
                outer_gap = min(outer_gap, abs(imag).lower())
            elif m in coordinates:
                witnesses.append(self.witness(m, sine, cosine, coordinates[m]))
            else:
                refined_excluded.append({"m": m, **self.exclude(sine, cosine)})

        require(len(outer_excluded) + len(refined_excluded) + len(witnesses) == START_LIMIT
                and len(witnesses) == len(coordinates), "all positive starts in range decided")
        return {
            "ordinal": self.ordinal,
            "p": self.p,
            "q": self.q,
            "min_real_spd_start": witnesses[0]["m"],
            "min_nonnegative_cross_start": next(w["m"] for w in witnesses if w["cross_sign"] > 0),
            "unshifted_kernel_determinant": self.parent["outward"](self.det),
            "outer_excluded_count": len(outer_excluded),
            "outer_strict_gap_floor": self.parent["outward"](outer_gap)[0],
            "closed_box_exclusions": refined_excluded,
            "witnesses": witnesses,
            "unresolved": 0,
        }


def main():
    ctx.prec, ctx.threads = 192, 1
    path = ROOT / (PHASE_STEM + ".py")
    require(sha256(path.read_bytes()).hexdigest() == PHASE_CODE_SHA, "prior phase verifier SHA-256")
    phase = run_path(str(path))
    prior_path = ROOT / (PHASE_STEM + ".json")
    require(sha256(prior_path.read_bytes()).hexdigest() == PHASE_DATA_SHA, "prior phase certificate SHA-256")
    prior = json.loads(prior_path.read_text())
    parent = run_path(str(phase["checked_file"](".py", phase["PARENT_CODE_SHA"])))
    require(prior["angle_box_closed"] == list(map(list, parent["ANGLE_BOX"]))
            and prior["bounds_denominator"] == parent["SCALE"]
            and prior["normalized_squared_mass_spectrum"] == ["0", "1/2500", "1"],
            "same angle box, scale and spectrum as the prior phase certificate")
    clock, ckm = (parent["source"](*entry) for entry in parent["SOURCES"])
    outer, inner = (clock["load_source"](*entry) for entry in clock["SOURCES"])
    records = {row[2]: row[4] for row in inner["WITNESSES"]}
    rows = {(r["ordinal"], r["p"], r["q"]): r for r in prior["results"]}
    require(tuple(rows) == phase["CANDIDATES"], "three published candidates")

    results = []
    for ordinal in BRACKETS:
        row = next(row for row in rows.values() if row["ordinal"] == ordinal)
        height, evidence = parent["height_for"](
            ordinal, outer["hardy_sign"], records, inner["DYADIC_DENOMINATOR"]
        )
        require(evidence == row["zero"], "recomputed zero evidence equals the published evidence")
        model = CKMBox(height, row, phase, parent, ckm["matrix"])
        results.append({**model.scan(), "zero": evidence})

    hit_counts = Counter(w["m"] for row in results for w in row["witnesses"])
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "prior_phase_certificate_sha256": PHASE_DATA_SHA,
        "precision_bits": ctx.prec,
        "bounds_denominator": parent["SCALE"],
        "angle_box_closed": parent["ANGLE_BOX"],
        "normalized_squared_mass_spectrum": ["0", "1/2500", "1"],
        "start_range": [1, START_LIMIT],
        "rotation": "exp(-i*m*gamma*log(q/p)) K_pq, p<q",
        "shared_start_all": sorted(m for m, count in hit_counts.items() if count == len(results)),
        "shared_start_at_least_two": sorted(m for m, count in hit_counts.items() if count >= 2),
        "results": results,
    }, indent=2))


if __name__ == "__main__":
    main()
