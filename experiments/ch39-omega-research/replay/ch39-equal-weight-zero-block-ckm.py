#!/usr/bin/env python3
"""Certify equal-weight contiguous actual-zero CKM blocks at two fixed anchors."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
CASES = ((9246927185, 29, 443), (17407131733, 31, 389))
RADIUS = 609
BOXES_PER_CASE = (2 * RADIUS + 1) * (RADIUS + 1)
SCALE = 10**18
PRECISION = 192
HEIGHT_SOURCE = "ch39-actual-zero-phase-windows.json"
HEIGHT_SHA = "b6d6964ff0569d9a4dada52b6f89b190df57b3c2c66a5c56b7538c7ce1624856"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def dyadic(value):
    require(value.is_exact() and value.is_finite(), "finite exact dyadic endpoint")
    return tuple(map(int, value.man_exp()))


def from_dyadic(pair):
    mantissa, exponent = pair
    return arb(mantissa) * arb(2)**exponent


def dyadic_bounds(value):
    return [dyadic(value.lower()), dyadic(value.upper())]


def rational(value):
    f = Fraction(value)
    return arb(f.numerator) / f.denominator


def outward(value):
    return [int((value * SCALE).lower().floor().unique_fmpz()),
            int((value * SCALE).upper().ceil().unique_fmpz())]


def complex_bounds(value):
    return [outward(value.real), outward(value.imag)]


def checked(name, digest):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == digest, name)
    return path


def certified_heights(case, certificate):
    n, p, q = case
    record = next(row for row in certificate["results"]
                  if row["ordinal"] == n and row["primes"] == [p, q])
    first, last = n - RADIUS, n + RADIUS
    require(certificate["maximum_window_radius"] == RADIUS, "published height radius")
    require([record["first_ordinal"], record["last_ordinal"]] == [first, last],
            "published height ordinals")
    pairs = record["heights"]
    require(record["number_of_disjoint_zero_intervals"] == len(pairs) == 2 * RADIUS + 1
            and record["multiplicity_per_interval"] == 1, "all published height enclosures")
    require(all(0 < lo <= hi for lo, hi in pairs), "positive ordered height endpoints")
    require(all(a[1] < b[0] for a, b in zip(pairs, pairs[1:])), "separated decimal height boxes")
    denominator = certificate["outward_denominator"]
    heights = [(arb(lo) / denominator).union(arb(hi) / denominator) for lo, hi in pairs]
    counts = record["full_strip_counts"]
    checkpoints = (("before_block", first - 1, heights[0], -1),
                   ("before_anchor", n - 1, heights[RADIUS], -1),
                   ("after_anchor", n, heights[RADIUS], 1),
                   ("after_block", last, heights[-1], 1))
    for label, ordinal, height, direction in checkpoints:
        count = counts[label]
        t = arb(count["t_numerator"]) / certificate["count_ordinate_denominator"]
        require(t.is_exact() and (t - height) * direction > 0 and count["N_t"] == ordinal,
                f"{n}: published strip count at {label}")
    return heights, {key: record[key] for key in (
        "ordinal", "first_ordinal", "last_ordinal", "number_of_disjoint_zero_intervals",
        "multiplicity_per_interval", "full_strip_counts")}


def published_inputs():
    cp = run_path(str(checked(
        "ch39-natural-two-source-cp-phase.py",
        "7f63fbd627256f5de2ec7ad89fde7fa038778c83431aa077b7424d78d87bc287")))
    phase = json.loads(checked(
        "ch39-natural-two-source-cp-phase.json",
        "5593dc72a3958eccf220915052d37d7d822c635b4afc8a8e55ff9b6b76188383").read_text())
    shell = json.loads(checked(
        "ch39-nineteen-shell-source-coherence.json",
        "f553e33ba942eda02322fb241f2f3ebfdbf82c6b57123099a97631e2774ef5c8").read_text())
    fitted = json.loads(cp["checked_file"](".json", cp["PARENT_DATA_SHA"]).read_text())
    require(phase["angle_box_closed"] == shell["angle_box_closed"] == fitted["angles_closed"],
            "same published closed angular box")
    require(phase["bounds_denominator"] == shell["bounds_denominator"] == SCALE,
            "published bounds denominator")
    require(phase["positive_delta_branch"] and shell["rho"] == "1/2500",
            "published CP and mass-ratio conventions")
    return cp, phase, shell, fitted


def source_model(case, heights, inputs):
    n, p, q = case
    cp, phase, shell, fitted = inputs
    fit_row = next(row for row in fitted["ordinals"] if row["ordinal"] == n)
    fit = next(row for row in fit_row["component_survivors"]
               if (row["p"], row["q"], row["status"]) == (p, q, "inside"))
    perm = tuple(fit["permutation"])
    cp_row, shell_row = (next(row for row in data["results"]
                              if (row["ordinal"], row["p"], row["q"]) == case)
                         for data in (phase, shell))
    require(perm == tuple(cp_row["permutation"]) == tuple(shell_row["permutation"]) == (2, 1, 0),
            "same published PDG row permutation")
    anchor_lo, anchor_hi = map(from_dyadic, fit_row["zero"]["height"])
    require(anchor_lo < anchor_hi and heights[RADIUS].overlaps(anchor_lo.union(anchor_hi)),
            "indexed anchor overlaps the published indexed height")
    anchor = heights[RADIUS].intersection(anchor_lo.union(anchor_hi))
    real, imag = (shell_row["all_compatible"][key] for key in ("Re_C", "Im_C"))
    phase_lo, phase_hi = cp_row["phase_range"]
    c_box = tuple(tuple(arb(y) / SCALE for y in pair)
                  for pair in (real, (max(imag[0], phase_lo), min(imag[1], phase_hi))))
    require(all(lo < hi for lo, hi in c_box), "nonempty published coherence rectangle")
    alpha, beta, _, _, light_squared, det_u = cp["source_data"](anchor, p, q, perm)
    return anchor, c_box, perm, (alpha, beta, light_squared, det_u)


def prefix_phases(heights, anchor, p, q):
    log_ratio = (arb(q) / p).log()
    # A nontrivial contiguous block contains a distinct pair of unit phases.
    # The adjacent positive phase gaps lie strictly between zero and a turn.
    gaps = [(b - a) * log_ratio for a, b in zip(heights, heights[1:])]
    turn = 2 * arb.pi()
    require(all(0 < gap < turn for gap in gaps), "adjacent relative phases distinct")
    prefix = [acb(0)]
    for i, height in enumerate(heights):
        phase = acb(1) if i == RADIUS else acb(0, (height - anchor) * log_ratio).exp()
        prefix.append(prefix[-1] + phase)
    return prefix, min(g.lower() for g in gaps), max(g.upper() for g in gaps)


def positive_roots(a, d, det_u, u21, coherence, length, rho):
    if length == 1:
        return "rank_one", (), None
    complement = 1 - coherence.real**2 - coherence.imag**2
    if not complement > 0:
        return "unresolved_unit_disk_bound", (), None
    k = (1 + rho) * (complement * det_u / rho).sqrt()
    h = k - 2 * (coherence * u21).real
    if h <= 0:
        return "no_positive_roots", (), k
    if not h > 0:
        return "unresolved_root_sign", (), k
    discriminant = h**2 - 4 * a * d
    if discriminant < 0:
        return "no_real_roots", (), k
    if discriminant == 0:
        return "double_root", (h / (2 * a),), k
    if not discriminant > 0:
        return "unresolved_double_root", (), k
    big = (h + discriminant.sqrt()) / (2 * a)
    small = d / (a * big)
    if not (0 < small < big):
        return "unresolved_root_order", (), k
    return "two_positive_roots", (small, big), k


def distance(values, box):
    gap = arb(0)
    for value, (lo, hi) in zip(values, box, strict=True):
        gap = gap.max(lo - value).max(value - hi)
    return gap


def angular_status(values, axes, j):
    if j <= 0 or any(value < lo or value > hi
                     for value, (lo, hi) in zip(values, axes, strict=True)):
        return "outside"
    if j > 0 and all(lo <= value <= hi for value, (lo, hi) in zip(values, axes, strict=True)):
        return "inside"
    return "unresolved"


class Minimum:
    def __init__(self):
        self.upper = arb.pos_inf()
        self.contenders = []

    def consider(self, value, record):
        low, high = value.lower(), value.upper()
        if low > self.upper:
            return False
        self.upper = min(self.upper, high)
        self.contenders = [(lo, old) for lo, old in self.contenders if lo <= self.upper]
        self.contenders.append((low, record))
        return True

    def result(self):
        if not self.contenders:
            return None
        return {
            "minimum_distance": [outward(min(lo for lo, _ in self.contenders))[0],
                                 outward(self.upper)[1]],
            "contenders": [record for _, record in self.contenders],
        }


def expanded_projector_cut(axes, radius):
    bounds = []
    right_angle = arb.pi() / 2
    for lo, hi in axes[1:3]:
        lower_angle = (lo - radius).max(arb(0))
        upper_angle = (hi + radius).min(right_angle)
        bounds.append((lower_angle.sin()**2, upper_angle.sin()**2))
    return bounds


def direct_readout(s, adj, light_sq, coherence, x, rho, heavy):
    k = acb_mat([[x**2, x * coherence], [x * coherence.conjugate(), 1]])
    gram = s * k * adj
    tr = sum(gram[i, i].real for i in range(3))
    prod = sum((gram[i, i].real * gram[j, j].real - abs(gram[i, j])**2)
               for i in range(3) for j in range(i))
    gap = (tr**2 - 4 * prod).sqrt()
    largest = (tr + gap) / 2
    middle = prod / largest
    require(middle > 0 and largest > middle and largest.overlaps(heavy),
            "positive spectral lines and mass normalization")
    require((middle / largest).overlaps(rho), "direct mass-ratio readback")
    ph = [(gram[i, i].real / largest - rho * (1 - light_sq[i])) / (1 - rho)
          for i in range(3)]
    pm = [1 - light - b for light, b in zip(light_sq, ph, strict=True)]
    j = (gram[0, 1] * gram[1, 2] * gram[2, 0]).imag / (prod * gap)
    if not (0 < ph[0] < 1 and 0 < ph[1] < 1 - ph[0] and 0 < pm[0] < 1 - ph[0]):
        return None, j, None
    s13 = ph[0].sqrt()
    c13_squared = 1 - ph[0]
    s12_sq, s23_sq = pm[0] / c13_squared, ph[1] / c13_squared
    s12, s23 = s12_sq.sqrt(), s23_sq.sqrt()
    cos_scaled = (light_sq[1] - s12_sq * (1 - s23_sq)
                  - (1 - s12_sq) * s23_sq * ph[0]) / 2
    sin_scaled = j / c13_squared
    delta = acb(cos_scaled, sin_scaled).arg()
    angles = (s12.asin(), s23.asin(), s13.asin(), delta)
    require(all(value.is_finite() for value in angles), "finite four-angle readout")
    moduli = list(zip(light_sq, pm, ph))
    return angles, j, {
        "x": outward(x),
        "Kpp_over_Kqq": outward(x**2),
        "eigenvalues_for_Kqq_1": [outward(arb(0)), outward(middle), outward(largest)],
        "middle_over_heavy": outward(middle / largest),
        "angles_theta12_theta23_theta13_delta": list(map(outward, angles)),
        "J": outward(j),
        "CKM_modulus_squared": [list(map(outward, row)) for row in moduli],
    }


def block_position(l, r, n):
    nearest = 0 if l <= 0 <= r else min((l, r), key=abs)
    return {"offsets": [l, r], "ordinals": [n + l, n + r], "length": r - l + 1,
            "nearest_ordinal": n + nearest, "nearest_offset": nearest}


def scan(case, heights, inputs):
    n, p, q = case
    anchor, c_box, perm, source = source_model(case, heights, inputs)
    alpha, beta, light_sq, det_u = source
    prefix, minimum_step, maximum_step = prefix_phases(heights, anchor, p, q)
    rho = arb(1) / 2500
    s = acb_mat([[alpha**i, beta**i] for i in perm])
    adj = s.conjugate().transpose()
    u = adj * s
    a, d, u21 = u[0, 0].real, u[1, 1].real, u[1, 0]
    require(a > 0 and d > 0 and det_u > 0, "positive definite source Gram")
    rows = [(abs(s[i, 0])**2, abs(s[i, 1])**2,
             s[i, 0] * s[i, 1].conjugate(), 1 - light_sq[i]) for i in range(2)]
    axes = tuple(tuple(map(rational, pair)) for pair in inputs[1]["angle_box_closed"])
    groups = {(orientation, category): (Counter(), Minimum(), Minimum(), [])
              for orientation in ("positive", "conjugate")
              for category in ("contains_anchor", "offset")}
    hits = []
    unresolved = []
    cuts = {}
    for i, start in enumerate(prefix[:-1]):
        for j in range(i + 1, len(prefix)):
            l, r = i - RADIUS, j - RADIUS - 1
            length = j - i
            category = "contains_anchor" if l <= 0 <= r else "offset"
            c = (prefix[j] - start) / length
            for orientation, coherence in (("positive", c), ("conjugate", c.conjugate())):
                key = orientation, category
                counts, nearest_c, nearest_angle, survivors = groups[key]
                counts["blocks"] += 1
                c_gap = distance((coherence.real, coherence.imag), c_box)
                outside_c = c_gap > 0
                if outside_c:
                    counts["coherence_excluded"] += 1
                else:
                    counts["coherence_survived"] += 1
                if c_gap.lower() <= nearest_c.upper:
                    nearest_c.consider(c_gap, {**block_position(l, r, n),
                                                "C": complex_bounds(coherence),
                                                "distance": outward(c_gap)})
                root_status, roots, k = positive_roots(a, d, det_u, u21, coherence, length, rho)
                counts[root_status] += 1
                if root_status.startswith("unresolved"):
                    unresolved.append({"orientation": orientation, "category": category,
                                       **block_position(l, r, n), "status": root_status,
                                       "coherence_excluded": outside_c})
                if not outside_c:
                    candidate = {**block_position(l, r, n), "C": complex_bounds(coherence),
                                 "mass_root_status": root_status, "roots": []}
                    survivors.append(candidate)
                for index, x in enumerate(roots):
                    counts["mass_roots"] += 1
                    heavy = k * x / (1 + rho)
                    # Equivalent diagonal entries of the heavy spectral projector.
                    # Prune only angular-distance work. Every filter survivor is read directly.
                    if outside_c and key in cuts:
                        pb0, pb1 = [(1 + rho) / k
                                    * (x * aa + bb / x + 2 * (coherence * ab).real)
                                    for aa, bb, ab, _ in rows]
                        pb0 = (pb0 - rho * rows[0][3]) / (1 - rho)
                        pb1 = (pb1 - rho * rows[1][3]) / (1 - rho)
                        (lo23, hi23), (lo13, hi13) = cuts[key]
                        if (pb0 < lo13 or pb0 > hi13 or pb1 < lo23 * (1 - pb0)
                                or pb1 > hi23 * (1 - pb0)):
                            counts["angular_distance_pruned_roots"] += 1
                            continue
                    counts["direct_readout_roots"] += 1
                    angles, signed_j, readout = direct_readout(s, adj, light_sq, coherence, x,
                                                                rho, heavy)
                    if angles is None:
                        status = "outside" if signed_j <= 0 else "unresolved_angle"
                    else:
                        status = angular_status(angles, axes, signed_j)
                    if not outside_c:
                        candidate["roots"].append({"root_index": index, "status": status,
                                                   "x": outward(x), "readout": readout})
                        counts[f"filter_root_{status}"] += 1
                    if status == "inside":
                        require(not outside_c, "direct hit agrees with published necessary outer box")
                    if status == "inside" or status.startswith("unresolved") or signed_j.contains(0):
                        record = {"orientation": orientation, "category": category,
                                  **block_position(l, r, n), "C": complex_bounds(coherence),
                                  "root_index": index, "readout": readout, "status": status,
                                  "coherence_excluded": outside_c}
                        if status == "inside":
                            hits.append(record)
                        elif not signed_j == 0:
                            unresolved.append(record)
                    if angles is not None and signed_j > 0:
                        angular_distance = distance(angles, axes)
                        if angular_distance.lower() <= nearest_angle.upper:
                            previous_upper = nearest_angle.upper
                            nearest_angle.consider(angular_distance,
                                                   {**block_position(l, r, n), "root_index": index,
                                                    "C": complex_bounds(coherence), "readout": readout,
                                                    "distance_radians": outward(angular_distance)})
                            if nearest_angle.upper < previous_upper:
                                cuts[key] = expanded_projector_cut(axes, nearest_angle.upper)

    summaries = {}
    for (orientation, category), (counts, nearest_c, nearest_angle, survivors) in groups.items():
        expected = (RADIUS + 1)**2 if category == "contains_anchor" else RADIUS * (RADIUS + 1)
        require(counts["blocks"] == expected, "all indexed blocks counted per group")
        require(counts["coherence_excluded"] + counts["coherence_survived"] == expected,
                "all coherence filter decisions counted")
        require(counts["rank_one"] == (1 if category == "contains_anchor" else 2 * RADIUS),
                "all singleton blocks rank one")
        require(counts["mass_roots"] == counts["angular_distance_pruned_roots"]
                + counts["direct_readout_roots"], "all positive roots accounted for")
        require(sum(counts[key] for key in (
            "rank_one", "no_positive_roots", "no_real_roots", "two_positive_roots",
            "double_root", "unresolved_unit_disk_bound", "unresolved_root_sign",
            "unresolved_double_root", "unresolved_root_order")) == expected, "all mass cases counted")
        summaries.setdefault(orientation, {})[category] = {
            "counts": dict(sorted(counts.items())),
            "nearest_C_rectangle": nearest_c.result(),
            "nearest_four_angle_box_positive_J": nearest_angle.result(),
            "coherence_filter_survivors": survivors,
        }
    for groups_by_category in summaries.values():
        require(sum(row["counts"]["blocks"] for row in groups_by_category.values()) == BOXES_PER_CASE,
                "all blocks per orientation")
    return {
        "ordinal": n, "p": p, "q": q, "permutation": perm,
        "indexed_anchor_dyadic": dyadic_bounds(anchor),
        "adjacent_phase_gap_radians": [outward(minimum_step)[0], outward(maximum_step)[1]],
        "coherence_rectangle": [[outward(lo)[0], outward(hi)[1]] for lo, hi in c_box],
        "groups": summaries,
        "hits": sorted(hits, key=lambda hit: (hit["orientation"], hit["length"],
                                               abs(hit["nearest_offset"]), hit["offsets"])),
        "unresolved": unresolved,
    }


def main():
    ctx.prec, ctx.threads = PRECISION, 1
    heights = json.loads(checked(HEIGHT_SOURCE, HEIGHT_SHA).read_text())
    inputs = published_inputs()
    results, height_metadata = [], []
    for case in CASES:
        bounds, metadata = certified_heights(case, heights)
        results.append(scan(case, bounds, inputs))
        height_metadata.append(metadata)
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "precision_bits": PRECISION,
        "bounds_denominator": SCALE,
        "angle_box_closed": inputs[1]["angle_box_closed"],
        "mass_squared_ratio": "1/2500",
        "offset_range": [-RADIUS, RADIUS],
        "blocks_per_anchor_per_orientation": BOXES_PER_CASE,
        "phase_convention": "C=E[A_p conjugate(A_q)]/x, A_p=x exp(-i delta_gamma log p), A_q=exp(-i delta_gamma log q)",
        "distance": "L-infinity in C rectangle coordinates or in four CKM angles (radians), as labeled",
        "height_source": {"file": HEIGHT_SOURCE, "sha256": HEIGHT_SHA,
                          "count_ordinate_denominator": heights["count_ordinate_denominator"]},
        "height_metadata": height_metadata,
        "results": results,
    }, indent=2))


if __name__ == "__main__":
    main()
