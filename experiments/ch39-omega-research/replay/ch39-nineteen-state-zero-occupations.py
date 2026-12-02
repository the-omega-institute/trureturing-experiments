#!/usr/bin/env python3
"""Exhaust equal-weight occupation vectors over the two indexed seven-zero windows."""

import json
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

SOURCE = "ch39-adjacent-zero-coherent-kernel.json"
SOURCE_DIGEST = "81ea7205d11d4aef08f6826823d78c2089c2a0a0a5ef585c82398881259e4d6a"
SCALE = 10**18
CASES = [(9246927185, 29, 443), (17407131733, 31, 389)]
ANGLES = (("0.22622", "0.22786"), ("0.04233", "0.04317"),
          ("0.00369", "0.00385"), ("1.116", "1.162"))
MAX_TOTAL = 19


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def compositions(total, width):
    if width == 1:
        yield (total,)
        return
    for head in range(total + 1):
        for tail in compositions(total - head, width - 1):
            yield (head, *tail)


def covers_again(total, phases, rectangle):
    """Cross-check integer separation using bars and a coarser fixed-point grid."""
    grid = 10**6
    midpoints = [[(lo + hi) // (2 * grid) for lo, hi in phase] for phase in phases]
    for phase, midpoint in zip(phases, midpoints, strict=True):
        require(all((mid - 1) * grid <= lo <= hi <= (mid + 2) * grid
                    for mid, (lo, hi) in zip(midpoint, phase, strict=True)), "coarse grid cover")
    targets = [(total * lo, total * hi) for lo, hi in rectangle]
    for bars in combinations(range(total + 6), 6):
        cuts = (-1, *bars, total + 6)
        counts = tuple(hi - lo - 1 for lo, hi in zip(cuts, cuts[1:]))
        centers = tuple(grid * sum(count * point[axis]
                                  for count, point in zip(counts, midpoints, strict=True))
                        for axis in (0, 1))
        bounds = [(x - total * grid, x + 2 * total * grid) for x in centers]
        if all(lo <= upper and hi >= lower
               for (lo, hi), (lower, upper) in zip(bounds, targets, strict=True)):
            yield counts, bounds


def integer_ranges(counts, phases):
    return tuple(sum(count * phase[axis][side] for count, phase in
                     zip(counts, phases, strict=True))
                 for axis in (0, 1) for side in (0, 1))


def ball(lo, hi, denominator):
    return (arb(lo) / denominator).union(arb(hi) / denominator)


def dyadic(pair):
    mantissa, exponent = pair
    return arb(mantissa) * arb(2)**exponent


def outward(x):
    lo = int((x * SCALE).lower().floor().unique_fmpz())
    hi = int((x * SCALE).upper().ceil().unique_fmpz())
    return [lo, hi]


def complex_bounds(z):
    return [outward(z.real), outward(z.imag)]


def data(row):
    n, p, q = (row[k] for k in ("ordinal", "p", "q"))
    require(row["permutation"] == [2, 1, 0], "published PDG row order")
    require(row["full_strip_counts"] == [n - 10, n + 9], "published full-strip counts")
    endpoints = list(map(dyadic, row["zero_count_endpoints"]))
    require(all(endpoint.is_exact() for endpoint in endpoints), "exact count endpoints")
    counts = [int(endpoint.zeta_nzeros().unique_fmpz()) for endpoint in endpoints]
    require(counts == row["full_strip_counts"], "replayed full-strip counts")
    zeros = {zero["offset"]: zero for zero in row["zeros"]}
    require(sorted(zeros) == list(range(-9, 10)), "all 19 indexed boxes")
    heights = []
    for j, zero in sorted(zeros.items()):
        require(zero["ordinal"] == n + j, "consecutive actual zero ordinals")
        lo, hi = map(dyadic, zero["height_dyadic_bounds"])
        require(lo.is_exact() and hi.is_exact() and 0 < lo < hi, "ordered dyadic endpoints")
        heights.append(lo.union(hi))
    require(all(a < b for a, b in zip(heights, heights[1:])), "distinct indexed heights")
    require(endpoints[0] < heights[0] and heights[-1] < endpoints[1],
            "indexed boxes inside the count interval")

    anchor = heights[9]
    log_ratio = (arb(q) / p).log()
    phases = [acb(0, (heights[9 + j] - anchor) * log_ratio).exp() if j else acb(1)
              for j in range(-3, 4)]
    published = [zeros[j]["phase"] for j in range(-3, 4)]
    for phase, bounds in zip(phases, published, strict=True):
        require(all(lo <= a <= b <= hi
                    for (lo, hi), (a, b) in zip(bounds, complex_bounds(phase), strict=True)),
                "published decimal phase boxes contain dyadic recomputation")
    require(all(not phase.real.contains(-arb(1) / 2) and not phase.real.contains(1)
                for j, phase in enumerate(phases) if j != 3),
            "noncentral phases distinct from the original three role letters")
    alpha, beta = (acb(0, -anchor * arb(prime).log()).exp() / arb(prime).sqrt()
                   for prime in (p, q))
    source = acb_mat([[alpha**i, beta**i] for i in row["permutation"]])
    light = [(alpha * beta).conjugate(), -(alpha + beta).conjugate(), acb(1)]
    light = [abs(light[i])**2 for i in row["permutation"]]
    light = [entry / sum(light) for entry in light]
    return phases, published, source, light


def product(h):
    return sum((h[i, i] * h[j, j] - h[i, j] * h[j, i]).real
               for i in range(3) for j in range(i))


def readout(h, low, high, independent_light=None):
    gap = high - low
    require(0 < low < high, "simple positive spectrum")
    if independent_light is None:
        square = h * h
        heavy = [(square[i, i].real - low * h[i, i].real) / (high * gap) for i in range(3)]
        middle = [(high * h[i, i].real - square[i, i].real) / (low * gap) for i in range(3)]
        light = [1 - a - b for a, b in zip(heavy, middle, strict=True)]
    else:
        light = independent_light
        heavy = [(h[i, i].real - low * (1 - light[i])) / gap for i in range(3)]
        middle = [1 - a - b for a, b in zip(heavy, light, strict=True)]

    s13 = heavy[0].sqrt()
    s12 = (middle[0] / (1 - heavy[0])).sqrt()
    s23 = (heavy[1] / (1 - heavy[0])).sqrt()
    # Test the first three intervals before taking the CP-phase argument.
    angles = [s12.asin(), s23.asin(), s13.asin()]
    if classification(angles) == "outside":
        return angles, None, None
    cos_scaled = (light[1] - s12**2 * (1 - s23**2)
                  - (1 - s12**2) * s23**2 * s13**2) / 2
    j = (h[0, 1] * h[1, 2] * h[2, 0]).imag / (low * high * gap)
    sin_scaled = j / (1 - heavy[0])
    angles.append(acb(cos_scaled, sin_scaled).arg())
    return angles, j, list(zip(light, middle, heavy, strict=True))


def classification(angles):
    require(all(x.is_finite() for x in angles), "finite CKM angle enclosure")
    axes = [(arb(lo), arb(hi)) for lo, hi in ANGLES[:len(angles)]]
    if any(x < lo or x > hi for x, (lo, hi) in zip(angles, axes, strict=True)):
        return "outside"
    if all(lo <= x <= hi for x, (lo, hi) in zip(angles, axes, strict=True)):
        return "inside"
    return "unresolved"


def invert(c, source, light, independent=False):
    rho = arb(1) / 2500
    adjoint = source.conjugate().transpose()
    gram = adjoint * source
    a, b = gram[0, 0].real, gram[1, 1].real
    crossing = 2 * (gram[1, 0] * c).real
    det_s = (a * b - abs(gram[0, 1])**2) * (1 - abs(c)**2)
    require(det_s > 0, "positive coefficient of the second spectral invariant")
    k = (1 + rho) * (det_s / rho).sqrt() - crossing
    if k < 0:
        return [], Counter(no_positive_pair=1)
    require(k > 0, "decisive trace coefficient")
    d = k**2 - 4 * a * b
    if d < 0:
        return [], Counter(no_positive_pair=1)
    require(d > 0, "decisive nonzero discriminant")

    if independent:
        scaled = k / (a * b).sqrt()
        upper = (scaled + (scaled**2 - 4).sqrt()) / 2
        roots = [(b / a).sqrt() / upper, (b / a).sqrt() * upper]
    else:
        roots = [(k - d.sqrt()) / (2 * a), (k + d.sqrt()) / (2 * a)]

    hits, counts = [], Counter()
    for branch, x in enumerate(roots):
        require(x > 0, "positive diagonal amplitude ratio")
        raw = acb_mat([[x**2, x * c], [x * c.conjugate(), 1]])
        h = source * raw * adjoint
        tr = sum(h[i, i].real for i in range(3))
        if independent:
            high = tr / (1 + rho)
            low = rho * high
            result = readout(h, low, high, light)
        else:
            second = product(h)
            high = (tr + (tr**2 - 4 * second).sqrt()) / 2
            low = second / high
            require((low / high).overlaps(rho), "direct Gram spectrum reproduces rho")
            result = readout(h, low, high)
        angles, j, moduli = result
        state = classification(angles)
        require(state != "unresolved", "decide every branch against the closed CKM box")
        counts[state] += 1
        if state == "inside":
            require(len(angles) == 4 and j > 0, "positive PDG phase branch")
            kernel = raw / high
            hits.append({
                "branch": branch,
                "x": outward(x),
                "eigenvalues": [outward(arb(0)), outward(low / high), outward(arb(1))],
                "C": complex_bounds(c),
                "angles": list(map(outward, angles)),
                "J": outward(j),
                "CKM_modulus_squared": [list(map(outward, row)) for row in moduli],
                "K": [[complex_bounds(kernel[i, j]) for j in range(2)] for i in range(2)],
            })
    return hits, counts


def check_readouts(primary, replay):
    for key in ("x", "J"):
        a, b = primary[key], replay[key]
        require(a[0] <= b[1] and b[0] <= a[1], f"independent {key} enclosure")
    for key in ("angles", "C"):
        require(all(a[0] <= b[1] and b[0] <= a[1]
                    for a, b in zip(primary[key], replay[key], strict=True)),
                f"independent {key} enclosures")
    for row_a, row_b in zip(primary["CKM_modulus_squared"],
                            replay["CKM_modulus_squared"], strict=True):
        require(all(a[0] <= b[1] and b[0] <= a[1]
                    for a, b in zip(row_a, row_b, strict=True)),
                "independent CKM matrix enclosures")


def scan(row):
    phases, phase_boxes, source, light = data(row)
    rectangle = row["whole_compatible_box"]["C"]
    require(len(rectangle) == 2 and all(-SCALE < lo < hi < 0 for lo, hi in rectangle)
            and sum(max(lo**2, hi**2) for lo, hi in rectangle) < SCALE**2,
            "certified rectangle lies in open unit disk")
    totals = {}
    for total in range(1, MAX_TOTAL + 1):
        survivors, census = set(), Counter()
        hits = []
        targets = tuple(total * endpoint for axis in rectangle for endpoint in axis)
        a0, a1, b0, b1 = targets
        for m in compositions(total, 7):
            census["vectors"] += 1
            x0, x1, y0, y1 = integer_ranges(m, phase_boxes)
            if x0 <= a1 and x1 >= a0 and y0 <= b1 and y1 >= b0:
                survivors.add(m)
                c = sum(count * phase for count, phase in zip(m, phases, strict=True)) / total
                readouts, branch_census = invert(c, source, light)
                census.update(branch_census)
                if readouts:
                    hits.append({"m": m, "support": sum(count > 0 for count in m),
                                 "readouts": readouts})
        require(census["vectors"] == comb(total + 6, 6), "weak composition cardinality")
        require(2 * (len(survivors) - census["no_positive_pair"]) ==
                census["inside"] + census["outside"], "all positive branches decided")
        # Replay every coarse survivor with the coarser phase bounds and the
        # linear projector through the known light column.
        replayed = set()
        replay_hits = {}
        replay_census = Counter()
        for m, ((x0, x1), (y0, y1)) in covers_again(total, phase_boxes, rectangle):
            replayed.add(m)
            c = acb(ball(x0, x1, total * SCALE), ball(y0, y1, total * SCALE))
            readouts, branch_census = invert(c, source, light, independent=True)
            replay_census.update(branch_census)
            for result in readouts:
                replay_hits[m, result["branch"]] = result
        require(survivors <= replayed, "coarse screen covers all primary survivors")
        main_hits = {(entry["m"], result["branch"]): result for entry in hits
                     for result in entry["readouts"]}
        require(replay_hits.keys() == main_hits.keys(), "independent CKM hit set")
        for key, result in main_hits.items():
            check_readouts(result, replay_hits[key])
        totals[total] = {
            "vectors": census["vectors"],
            "rectangle_survivors": len(survivors),
            "no_positive_pair": census["no_positive_pair"],
            "inside_branches": census["inside"],
            "outside_branches": census["outside"],
            "unresolved": 0,
            "hit_count": len(hits),
            "hits": hits,
            "independent_rectangle_survivors": len(replayed),
            "independent_inside_branches": replay_census["inside"],
            "independent_outside_branches": replay_census["outside"],
        }
    return {"ordinal": row["ordinal"], "p": row["p"], "q": row["q"],
            "seven_ordinals": [row["ordinal"] + j for j in range(-3, 4)],
            "full_strip_counts": row["full_strip_counts"],
            "rectangle": rectangle,
            "first_total": next((total for total, result in totals.items() if result["hits"]), None),
            "totals": totals}


def main():
    ctx.prec, ctx.threads = 192, 1
    raw = Path(__file__).with_name(SOURCE).read_bytes()
    require(sha256(raw).hexdigest() == SOURCE_DIGEST, "pinned 73cd2502654e input")
    source = json.loads(raw)
    require(source["bounds_denominator"] == SCALE and
            [tuple(axis) for axis in source["angle_box_closed"]] == list(ANGLES) and
            source["rho"] == "1/2500", "published model constants")
    require([(row["ordinal"], row["p"], row["q"]) for row in source["results"]] == CASES,
            "published anchors and prime pairs")
    rows = [scan(row) for row in source["results"]]
    shared = {}
    for total in range(1, MAX_TOTAL + 1):
        a, b = (row["totals"][total]["hits"] for row in rows)
        shared[total] = sorted({entry["m"] for entry in a} & {entry["m"] for entry in b})
    print(json.dumps({
        "source_commit": "73cd2502654e2a61155e2048a3b48f486d18028f",
        "source_sha256": SOURCE_DIGEST,
        "precision_bits": ctx.prec,
        "bounds_denominator": SCALE,
        "angle_box_closed": ANGLES,
        "rho": "1/2500",
        "offsets": list(range(-3, 4)),
        "max_total": MAX_TOTAL,
        "all_totals_vectors_per_anchor": sum(entry["vectors"]
                                             for entry in rows[0]["totals"].values()),
        "results": rows,
        "shared_occupations": shared,
    }, indent=2))


if __name__ == "__main__":
    main()
