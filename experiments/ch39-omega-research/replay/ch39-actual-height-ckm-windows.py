#!/usr/bin/env python3
"""Certify CKM separation for radial heights and clipped nearest-zero cells."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
PRIOR = "ch39-actual-zero-phase-windows"
PRIOR_COMMIT = "cab0a4d8aecccd6aa8d10daee7c370fcfd08454d"
PRIOR_DATA_SHA = "b6d6964ff0569d9a4dada52b6f89b190df57b3c2c66a5c56b7538c7ce1624856"
PRIOR_CODE_SHA = "39565aa017aa5c233c2ee00f1fb5f7728e7992c93411f995969bb10fe1056564"


def pinned_file(suffix, digest):
    path = ROOT / (PRIOR + suffix)
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ArithmeticError(f"changed input {path.name}")
    return path


prior = run_path(str(pinned_file(".py", PRIOR_CODE_SHA)))
require = prior["require"]
outward = prior["outward"]
complex_box = prior["complex_box"]
bounds = prior["bounds"]
indexed_extremum = prior["indexed_extremum"]
SCALE, H = prior["SCALE"], prior["RADIUS"]


def radial_sites(deltas, limit, limiting_offset):
    candidates = []
    for j, delta in deltas.items():
        radius = abs(delta)
        if j == limiting_offset or radius < limit:
            candidates.append((radius, j))
        else:
            require(radius > limit, f"site {j} known to be outside the closed cap")
    candidates.sort(key=lambda item: item[0].mid())
    require(all(a[0] < b[0] for a, b in zip(candidates, candidates[1:])),
            "strict actual-height shell order")
    require(candidates[0][1] == 0 and candidates[-1][1] == limiting_offset,
            "closed cap includes the exact limiting site")
    return candidates


def atomic_prefixes(sites, phases):
    total = acb(0)
    rows = []
    for k, (radius, j) in enumerate(sites, 1):
        total += phases[j]
        rows.append([j, outward(radius), complex_box(total / k)])
    return rows


def voronoi_nodes(deltas, phases, offsets, limit):
    # Each midpoint advances one of the two moving endpoints to the next site.
    events = []
    for left, right in zip(offsets, offsets[1:]):
        midpoint = (deltas[left] + deltas[right]) / 2
        require(midpoint < 0 or midpoint > 0, "resolved midpoint side")
        radius = abs(midpoint)
        if radius < limit:
            events.append((radius, left, right, midpoint > 0))
        else:
            require(radius > limit, "resolved midpoint beyond cap")
    events.sort(key=lambda event: event[0].mid())
    require(all(a[0] < b[0] for a, b in zip(events, events[1:])),
            "strict Voronoi event order")

    previous = arb(0)
    numerator = acb(0)
    left_owner = right_owner = 0
    rows = [[None, [0, 0], complex_box(acb(1))]]
    for radius, left, right, positive in events:
        numerator += (radius - previous) * (phases[left_owner] + phases[right_owner])
        rows.append([[left, right], outward(radius), complex_box(numerator / (2 * radius))])
        if positive:
            require(left == right_owner, "advancing right endpoint across adjacent cells")
            right_owner = right
        else:
            require(right == left_owner, "advancing left endpoint across adjacent cells")
            left_owner = left
        previous = radius
    numerator += (limit - previous) * (phases[left_owner] + phases[right_owner])
    rows.append([None, outward(limit), complex_box(numerator / (2 * limit))])
    return rows, [left_owner, right_owner]


def direct_voronoi_check(nodes, deltas, phases, offsets, limit, indices):
    """Independently check selected sweep values by summing clipped cell lengths."""
    boundaries = [(deltas[a] + deltas[b]) / 2 for a, b in zip(offsets, offsets[1:])]
    for index in indices:
        edge, _, expected = nodes[index]
        radius = limit if edge is None else abs((deltas[edge[0]] + deltas[edge[1]]) / 2)
        left = [-radius, *boundaries]
        right = [*boundaries, radius]
        lengths = [((b.min(radius) - a.max(-radius)).max(0)) for a, b in zip(left, right)]
        mass = sum(lengths)
        require(mass.overlaps(2 * radius), "clipped mass agrees with the theoretical length")
        direct = sum(length * phases[j] for length, j in zip(lengths, offsets, strict=True)) / (2 * radius)
        require(all(bounds(part, SCALE).overlaps(value)
                    for part, value in zip(expected, (direct.real, direct.imag), strict=True)),
                f"sweep agrees with direct Voronoi clipping at node {index}")


def extrema(rows, ckm_upper):
    imag = [row[2][1] for row in rows]
    low = indexed_extremum(imag)
    high = indexed_extremum(imag, maximize=True)
    gap = low["interval"][0] - ckm_upper
    require(gap > 0, "the oriented imaginary axis strictly separates the full CKM set")
    return {"min_node": low["h"], "max_node": high["h"], "strict_gap_lower": gap}


def certify(entry):
    n = entry["ordinal"]
    p, q = entry["primes"]
    require(entry["first_ordinal"] == n - H and entry["last_ordinal"] == n + H,
            "published index span")
    require(entry["multiplicity_per_interval"] == 1 and len(entry["heights"]) == 2 * H + 1,
            "complete indexed block with multiplicity")
    counts = entry["full_strip_counts"]
    require(counts["before_block"]["N_t"] == n - H - 1
            and counts["after_block"]["N_t"] == n + H, "published full-strip count")
    heights = {j: bounds(pair, SCALE)
               for j, pair in zip(range(-H, H + 1), entry["heights"], strict=True)}
    ordered_heights = list(heights.values())
    require(all(a < b for a, b in zip(ordered_heights, ordered_heights[1:])),
            "strict indexed height order")
    deltas = {j: height - heights[0] if j else arb(0) for j, height in heights.items()}
    left, right = -deltas[-H], deltas[H]
    require(left > 0 and right > 0 and (left < right or right < left), "strict limiting side")
    limit, limiting_offset = (left, -H) if left < right else (right, H)
    frequency = (arb(q) / p).log()
    require(frequency > 0, "positive orientation for p < q")
    phases = {j: acb(0, frequency * delta).exp() for j, delta in deltas.items()}
    sites = radial_sites(deltas, limit, limiting_offset)
    site_offsets = sorted(j for _, j in sites)
    atomic = atomic_prefixes(sites, phases)
    target = entry["whole_ckm_set_re_im_outer"]
    atomic_extrema = extrema(atomic, target[1][1])
    results = {}
    for name, offsets in (("all_zeros", list(deltas)), ("in_cap_sites", site_offsets)):
        nodes, owners = voronoi_nodes(deltas, phases, offsets, limit)
        extremes = extrema(nodes, target[1][1])
        direct_voronoi_check(nodes, deltas, phases, offsets, limit,
                             [1, extremes["min_node"], extremes["max_node"], len(nodes) - 1])
        results[name] = {"nodes": nodes, "extrema": extremes, "final_endpoint_owners": owners}
    all_rows = results["all_zeros"]["nodes"]
    restricted = results["in_cap_sites"]
    restricted_rows = restricted.pop("nodes")
    shared = len(restricted_rows) - 1
    require(all_rows[:shared] == restricted_rows[:shared]
            and len(all_rows) == len(restricted_rows) + 1,
            "the in-cap path skips only the final outside-site midpoint")
    restricted["shared_prefix_node_count"] = shared
    restricted["final_node"] = restricted_rows[-1]
    outside = sorted(set(results["all_zeros"]["final_endpoint_owners"]) - set(site_offsets))
    require(len(outside) == 1, "exactly one outside site takes positive mass")
    extra_cells = []
    for j in outside:
        edge = (j - 1, j) if j > 0 else (j, j + 1)
        require(list(edge) == all_rows[-2][0], "outside site enters at the last midpoint")
        start = abs((deltas[edge[0]] + deltas[edge[1]]) / 2)
        length = limit - start
        require(length > 0 and abs(deltas[j]) > limit, "positive outside-site clipped cell")
        extra_cells.append({"offset": j, "signed_height_difference": outward(deltas[j]),
                            "entry_radius": outward(start), "clipped_length_at_cap": outward(length),
                            "normalized_weight_at_cap": outward(length / (2 * limit))})
    return {
        "ordinal": n, "primes": [p, q], "anchor_height": entry["anchor"],
        "left_609_radius": outward(left), "right_609_radius": outward(right),
        "cap": outward(limit), "cap_offset": limiting_offset,
        "whole_ckm_set_re_im_outer": target,
        "atomic": {"nodes": atomic, "extrema": atomic_extrema},
        "voronoi": results,
        "outside_site_cells": extra_cells,
    }


def plot(report, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    def midpoint(pair):
        return sum(pair) / (2 * SCALE)

    def xy(row):
        return tuple(map(midpoint, row[2]))

    colors = ("#005f85", "#bb4734", "#636669")
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.6), layout="constrained")
    fig.suptitle("CKM coherence in symmetric windows of actual zeta-zero heights", fontsize=16)
    for entry, (plane, radial) in zip(report["results"], axes, strict=True):
        atomic = entry["atomic"]["nodes"]
        voronoi = entry["voronoi"]["all_zeros"]["nodes"]
        restricted_end = entry["voronoi"]["in_cap_sites"]["final_node"]
        x_bounds, y_bounds = [[x / SCALE for x in bounds]
                              for bounds in entry["whole_ckm_set_re_im_outer"]]
        xmin, xmax = x_bounds
        ymin, ymax = y_bounds
        plane.add_patch(Rectangle((xmin, ymin), xmax - xmin, ymax - ymin, color=colors[2], alpha=.5))
        plane.annotate("CKM outer box", ((xmin + xmax) / 2, ymin), xytext=(8, -4),
                       textcoords="offset points", va="top", fontsize=8)
        plane.scatter(*zip(*map(xy, atomic)), s=11, color=colors[0], label="Radial prefixes")
        plane.plot(*zip(*map(xy, voronoi)), color=colors[1], linewidth=1.2, label="Voronoi path")
        plane.set(ylim=(-.82, .42), xlabel="Re C", ylabel="Im C",
                  title=f'{entry["ordinal"]:,}   •   p, q = {tuple(entry["primes"])}')

        r_atomic = [midpoint(row[1]) for row in atomic]
        r_cap = midpoint(entry["cap"])
        imag_atomic = [xy(row)[1] for row in atomic]
        radial.step([*r_atomic, r_cap], [*imag_atomic, imag_atomic[-1]],
                    where="post", color=colors[0], linewidth=1.0, label="Radial prefixes")
        r = [midpoint(row[1]) for row in voronoi]
        y = [xy(row)[1] for row in voronoi]
        sample_r, sample_y = [0.0], [0.0]
        for a, b, ya, yb in zip(r, r[1:], y, y[1:]):
            for k in range(1, 9):
                t = a + (b - a) * k / 8
                weight = b * (t - a) / (t * (b - a))
                sample_r.append(t)
                sample_y.append((1 - weight) * ya + weight * yb)
        radial.plot(sample_r, sample_y, color=colors[1], linewidth=1.1, label="Voronoi, all zeros")
        radial.scatter([r_cap], [xy(restricted_end)[1]], marker="+", s=45, color=colors[2],
                       label="Voronoi, in-cap endpoint")
        radial.axhspan(ymin, ymax, color=colors[2], alpha=.25)
        radial.set(xlim=(0, r_cap * 1.05), ylim=(-.82, .42), xlabel="Height radius",
                   ylabel="Im C", title="Symmetric interval around the anchor")
        radial.set_xscale("symlog", linthresh=1)
        for ax in (plane, radial):
            ax.axhline(0, linewidth=.6, color="#9aa0a3", zorder=0)
            ax.grid(alpha=.18, linewidth=.6)
    axes[0, 0].legend(loc="upper left", frameon=False, fontsize=8)
    axes[0, 1].legend(loc="upper right", frameon=False, fontsize=8)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path, help="also render a figure from the computed certificate")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 192, 1
    source = json.loads(pinned_file(".json", PRIOR_DATA_SHA).read_text())
    require(source["spectrum"] == ["0", "1/2500", "1"]
            and source["outward_denominator"] == SCALE
            and source["maximum_window_radius"] == H, "published exact rho, units and index window")
    require(source["exponential"] == "exp(+i*(gamma_(n+j)-gamma_n)*log(q/p))"
            and source["kernel_coordinate"] == "K_pq/sqrt(K_pp*K_qq), S_0p=S_0q=1",
            "published phase sign and normalization")
    require([(r["ordinal"], *r["primes"]) for r in source["results"]] == list(prior["CASES"]),
            "fixed anchors and source pairs")
    report = {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "zero_and_ckm_input_commit": PRIOR_COMMIT,
        "zero_and_ckm_input_sha256": PRIOR_DATA_SHA,
        "ckm_source_commit": source["ckm_commit"],
        "original_fixed_source_commit": "73cd2502654e2a61155e2048a3b48f486d18028f",
        "spectrum": source["spectrum"],
        "ckm_closed_angles_radians": source["ckm_closed_angles_radians"],
        "exponential": source["exponential"],
        "outward_denominator": SCALE,
        "precision_bits": ctx.prec,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "atomic_node_fields": ["signed_offset", "radius", "C_re_im"],
        "voronoi_node_fields": ["midpoint_adjacent_offsets", "radius", "C_re_im"],
        "results": [certify(entry) for entry in source["results"]],
    }
    if args.plot:
        plot(report, args.plot)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
