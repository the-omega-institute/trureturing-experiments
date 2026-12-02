#!/usr/bin/env python3
"""Exhaust the common nearest-zero height domain of the equal nineteen-state shell."""

import json
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
ZERO_FILE = "ch39-actual-zero-phase-windows.json"
TARGET_FILE = "ch39-nineteen-shell-source-coherence.json"
READOUT = "ch39-nineteen-state-zero-occupations.py"
INPUTS = {
    ZERO_FILE: "b6d6964ff0569d9a4dada52b6f89b190df57b3c2c66a5c56b7538c7ce1624856",
    TARGET_FILE: "f553e33ba942eda02322fb241f2f3ebfdbf82c6b57123099a97631e2774ef5c8",
    READOUT: "5ced0306f1a4a25eceb1a3d7ce5587498b2a0f174cbd50b12a8436032c617ec8",
}
CASES = ((9246927185, 29, 443), (17407131733, 31, 389))
SCALE = 10**30
HEIGHT_SCALE = 2*SCALE
H = 609
CONTINUOUS_POINT = (Fraction("66.1862479"), Fraction("0.340324"))


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def pinned(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[name], f"fixed input {name}")
    return path


def ball(interval, scale):
    lo, hi = interval
    return (arb(lo) / scale).union(arb(hi) / scale)


def outward(value, scale=SCALE):
    scaled = value * scale
    return tuple(int(x.unique_fmpz()) for x in (scaled.lower().floor(), scaled.upper().ceil()))


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def before(a, b):
    return a[1] < b[0]


class Grid:
    """Cells closed on the right, with the first cell closed at the domain start."""

    def __init__(self, edges):
        require(all(before(a, b) for a, b in zip(edges, edges[1:])),
                "strict order of exact Voronoi events")
        self.edges = edges
        self.size = len(edges) - 1
        self.lower = [2*a for a, _ in edges]
        self.upper = [2*b for _, b in edges]

    def mids(self, left, right):
        """Inclusive cell indices of attainable midpoints of the endpoint cells."""
        if left == right:
            return left, right
        lower, upper = self.lower, self.upper
        lo_min = (lower[left] + lower[right]) // 2
        lo_max = (upper[left] + upper[right]) // 2
        hi_min = (lower[left + 1] + lower[right + 1]) // 2
        hi_max = (upper[left + 1] + upper[right + 1]) // 2
        start = bisect_right(upper, lo_min, left + 1, right + 2) - 1
        end = bisect_left(lower, hi_max, left, right + 1) - 1
        require(start == bisect_right(lower, lo_max, left + 1, right + 2) - 1
                and end == bisect_left(upper, hi_min, left, right + 1) - 1,
                f"decided midpoint tests at endpoint cells {left}, {right}")
        require(left <= start <= end <= right, "nonempty midpoint range within endpoints")
        return start, end

    def count(self):
        total = self.size
        left_middle = middle_right = 0
        for left in range(self.size):
            for right in range(left + 1, self.size):
                start, end = self.mids(left, right)
                total += end - start + 1
                left_middle += start == left
                middle_right += end == right
        return {
            "cells": self.size,
            "ordered_endpoint_pairs": self.size*(self.size+1)//2,
            "all_equal": self.size,
            "only_left_middle_equal": left_middle,
            "only_middle_right_equal": middle_right,
            "all_distinct": total - self.size - left_middle - middle_right,
            "feasible_triples": total,
        }

    def strict_witness(self, cells):
        left, middle, right = cells
        inner = [tuple(Fraction(v, HEIGHT_SCALE) for v in
                       (self.edges[j][1], self.edges[j+1][0])) for j in cells]
        (a, b), (u, v), (d, e) = inner
        c_low, c_high = max(u, (a+d)/2), min(v, (b+e)/2)
        require(c_low < c_high, "strict midpoint interior")
        c = (c_low + c_high)/2
        lo, hi = max(a, 2*c-e), min(b, 2*c-d, c)
        require(lo < hi, "strict left endpoint and positive step")
        h = c - (lo+hi)/2
        for scale in (10**6, 10**12):
            rounded_c, rounded_h = (Fraction(round(v*scale), scale) for v in (c, h))
            if rounded_h > 0 and all(a < t < b for (a, b), t in zip(
                    inner, (rounded_c-rounded_h, rounded_c, rounded_c+rounded_h), strict=True)):
                return rounded_c, rounded_h
        return c, h

    def locate_strict(self, offset):
        value = offset*HEIGHT_SCALE
        cell = bisect_left(self.lower, 2*value)-1
        require(0 <= cell < self.size and self.upper[cell] < 2*value < self.lower[cell+1],
                "rational offset strictly in its Voronoi cell")
        return cell


class Anchor:
    def __init__(self, case, zero, target, target_scale):
        self.n, p, q = case
        require((zero["ordinal"], *zero["primes"]) == case
                and (target["ordinal"], target["p"], target["q"]) == case
                and target["permutation"] == [2, 1, 0], "fixed natural sources")
        require(zero["first_ordinal"] == self.n-H and zero["last_ordinal"] == self.n+H
                and zero["multiplicity_per_interval"] == 1 and len(zero["heights"]) == 2*H+1,
                "all 1219 indexed intervals with multiplicity one")
        counts = zero["full_strip_counts"]
        require([counts[key]["N_t"] for key in
                 ("before_block", "before_anchor", "after_anchor", "after_block")]
                == [self.n-H-1, self.n-1, self.n, self.n+H], "full-strip count data")
        self.heights = zero["heights"]
        require(all(before(a, b) for a, b in zip(self.heights, self.heights[1:])),
                "distinct consecutive actual zero heights")
        low, high = self.heights[H]
        self.offsets = [(a-high, b-low) if i != H else (0, 0)
                        for i, (a, b) in enumerate(self.heights)]
        self.domain = tuple(tuple(2*x for x in self.offsets[i]) for i in (0, -1))
        self.events = [(a+c, b+d) for (a, b), (c, d) in zip(self.offsets, self.offsets[1:])]
        self.frequency = (arb(q)/p).log()
        self.phases = [acb(0, self.frequency * ball(delta, SCALE)).exp() if i != H else acb(1)
                       for i, delta in enumerate(self.offsets)]
        self.phase_boxes = [(outward(z.real), outward(z.imag)) for z in self.phases]
        require(SCALE % target_scale == 0, "common exact rectangle scale")
        self.target = [tuple(k*(SCALE//target_scale) for k in target["all_compatible"][key])
                       for key in ("Re_C", "Im_C")]
        self.modulus = target["all_compatible"]["abs_C"]
        height = ball((low, high), SCALE)
        alpha, beta = (acb(0, -height*arb(prime).log()).exp()/arb(prime).sqrt()
                       for prime in (p, q))
        self.source = acb_mat([[alpha**j, beta**j] for j in (2, 1, 0)])
        self.adjoint = self.source.conjugate().transpose()
        gram = self.adjoint * self.source
        self.a, self.b, self.cross = gram[0, 0].real, gram[1, 1].real, gram[1, 0]
        self.det = self.a*self.b - abs(self.cross)**2
        require(self.det > 0, "positive source Gram determinant")
        light = [arb(1), abs(alpha+beta)**2, abs(alpha*beta)**2]
        self.light = [v/sum(light) for v in light]

    def clip(self, domain):
        lo, hi = domain
        before_domain = sum(before(edge, lo) for edge in self.events)
        internal = [edge for edge in self.events if before(lo, edge) and before(edge, hi)]
        require(before_domain + len(internal) + sum(before(hi, edge) for edge in self.events)
                == len(self.events), "all anchor events strictly classified against domain ends")
        self.grid = Grid([lo, *internal, hi])
        self.sites = range(before_domain, before_domain + self.grid.size)

    def candidates(self):
        """Rectangular necessary conditions by outward integer sums, then CKM roots."""
        phase = [self.phase_boxes[site] for site in self.sites]
        xr, yr = [[19*v for v in interval] for interval in self.target]
        by_y = sorted((part[1][0], i) for i, part in enumerate(phase))
        keys = [y for y, _ in by_y]
        max_width = max(hi-lo for _, (lo, hi) in phase)
        for l, (x_l, y_l) in enumerate(phase):
            for r in range(l, len(phase)):
                x_r, y_r = phase[r]
                lo = (yr[0] - 6*(y_l[1]+y_r[1]) + 6)//7
                hi = (yr[1] - 6*(y_l[0]+y_r[0]))//7
                for k in range(bisect_left(keys, lo-max_width), bisect_right(keys, hi)):
                    _, m = by_y[k]
                    if not l <= m <= r or phase[m][1][1] < lo:
                        continue
                    x = phase[m][0]
                    if 6*(x_l[0]+x_r[0])+7*x[0] > xr[1] or 6*(x_l[1]+x_r[1])+7*x[1] < xr[0]:
                        continue
                    start, end = self.grid.mids(l, r)
                    if start <= m <= end:
                        yield l, m, r

    def coherence(self, cells):
        l, m, r = (self.phases[self.sites[i]] for i in cells)
        return (6*l + 7*m + 6*r)/19

    def roots(self, c, helper):
        rho = arb(1)/2500
        product_coefficient = self.det*(1-abs(c)**2)
        require(product_coefficient > 0, "rank-two candidate coherence")
        f = (1+rho)*(product_coefficient/rho).sqrt() - 2*(self.cross*c).real
        discriminant = f*f - 4*self.a*self.b
        require(f > 0 and discriminant > 0, "two distinct positive roots for each rectangular survivor")
        numerator = f + discriminant.sqrt()
        results = []
        for x in (2*self.b/numerator, numerator/(2*self.a)):
            kernel = acb_mat([[x*x, x*c], [x*c.conjugate(), 1]])
            gram = self.source*kernel*self.adjoint
            trace = sum(gram[i, i].real for i in range(3))
            second = helper["product"](gram)
            high = (trace + (trace**2-4*second).sqrt())/2
            low = second/high
            require((low/high).overlaps(rho), "independent Gram spectrum overlaps exact rho")
            gap = high-low
            heavy = [(gram[i,i].real-low*(1-self.light[i]))/gap for i in range(3)]
            s13 = heavy[0].sqrt()
            s12 = ((1-heavy[0]-self.light[0])/(1-heavy[0])).sqrt()
            s23 = (heavy[1]/(1-heavy[0])).sqrt()
            cos_scaled = (self.light[1]-s12**2*(1-s23**2)-(1-s12**2)*s23**2*s13**2)/2
            j = (gram[0,1]*gram[1,2]*gram[2,0]).imag/(low*high*gap)
            angles = [s12.asin(), s23.asin(), s13.asin(), acb(cos_scaled, j/(1-heavy[0])).arg()]
            state = helper["classification"](angles)
            require(state != "unresolved", "strict interval decision against every closed angle face")
            if state == "inside":
                require(j > 0, "positive signed J")
            results.append({"status": state, "x": outward(x), "angles": list(map(outward, angles)),
                            "J": outward(j), "gram_ratio": outward(low/high)})
        return results

    def evidence(self, cells, helper):
        c = self.coherence(cells)
        sites = [self.sites[i] for i in cells]
        return {
            "ordinals": [self.n-H+i for i in sites],
            "absolute_zero_height_numerators": [self.heights[i] for i in sites],
            "C": [outward(c.real), outward(c.imag)],
            "roots": self.roots(c, helper),
        }


def witness(grid, cells):
    c, h = grid.strict_witness(cells)
    return {"cells": cells, "c": str(c), "h": str(h), "target_offsets": list(map(str, (c-h,c,c+h)))}


def shared_catalog(shared, anchor, candidates):
    """Lift only rectangle survivors to the common subdivision and retest geometry."""
    starts = {edge: i for i, edge in enumerate(shared.edges)}
    cuts = [starts[edge] for edge in anchor.grid.edges]
    owners = [i for i in range(anchor.grid.size) for _ in range(cuts[i], cuts[i+1])]
    catalog = {}
    for triple in candidates:
        l, m, r = triple
        for a in range(cuts[l], cuts[l+1]):
            for c in range(max(a, cuts[r]), cuts[r+1]):
                lo, hi = shared.mids(a, c)
                for b in range(max(lo, cuts[m]), min(hi+1, cuts[m+1])):
                    require((owners[a], owners[b], owners[c]) == triple and (a,b,c) not in catalog,
                            "unique lift into the shared partition")
                    catalog[a,b,c] = triple
    return catalog, owners


def pattern(triple):
    l, m, r = triple
    if l == r:
        return "all_equal"
    if l == m:
        return "only_left_middle_equal"
    if m == r:
        return "only_middle_right_equal"
    return "all_distinct"


def count_from_midpoints(grid, owners, candidates):
    """Cross-check the joint scan by fixing the middle cell before the left cell."""
    lower, upper = grid.lower, grid.upper
    total = 0
    repeated = [Counter(), Counter()]
    rectangle = [0, 0]
    joint = 0
    for middle in range(grid.size):
        for left in range(middle+1):
            lower_right_min = 2*lower[middle] - upper[left+1]
            lower_right_max = 2*upper[middle] - lower[left+1]
            upper_right_min = 2*lower[middle+1] - upper[left]
            upper_right_max = 2*upper[middle+1] - lower[left]
            start = bisect_right(upper, lower_right_min, middle+1) - 1
            end = bisect_left(lower, upper_right_max, middle, grid.size) - 1
            require(start == bisect_right(lower, lower_right_max, middle+1) - 1
                    and end == bisect_left(upper, upper_right_min, middle, grid.size) - 1,
                    "decided independent midpoint-first comparisons")
            for right in range(start, end+1):
                total += 1
                # Project onto each anchor to count repeated zero indices, even
                # when the three shared cells differ.
                hits = []
                for i, (owner, catalog) in enumerate(zip(owners, candidates, strict=True)):
                    own = owner[left], owner[middle], owner[right]
                    repeated[i][pattern(own)] += 1
                    hits.append(own in catalog)
                    rectangle[i] += hits[-1]
                joint += all(hits)
    return total, repeated, rectangle, joint


def continuous_point(anchors, helper):
    c, h = CONTINUOUS_POINT
    offsets = c-h, c, c+h
    rows = []
    for anchor in anchors:
        C = (7+12*(anchor.frequency*rational(h)).cos())/19
        C *= acb(0, anchor.frequency*rational(c)).exp()
        roots = anchor.roots(C, helper)
        require(roots[0]["status"] == "inside" and roots[1]["status"] == "outside",
                "strict continuous witness with the smaller root")
        cells = tuple(map(anchor.grid.locate_strict, offsets))
        nearest = anchor.coherence(cells)
        rows.append({
            "C": [outward(C.real), outward(C.imag)],
            "roots": roots,
            "nearest_ordinals": [anchor.n-H+anchor.sites[i] for i in cells],
            "nearest_C": [outward(nearest.real), outward(nearest.imag)],
        })
    require(rows[0]["roots"][0]["x"][1] < rows[1]["roots"][0]["x"][0],
            "continuous witness requires distinct strengths at the chosen point")
    return {"c": str(c), "h": str(h), "anchors": rows}


def main():
    ctx.prec, ctx.threads = 192, 1
    zero = json.loads(pinned(ZERO_FILE).read_bytes())
    target = json.loads(pinned(TARGET_FILE).read_bytes())
    helper = run_path(str(pinned(READOUT)))
    require(zero["outward_denominator"] == SCALE and zero["maximum_window_radius"] == H
            and zero["spectrum"] == ["0", "1/2500", "1"] and target["rho"] == "1/2500"
            and zero["ckm_closed_angles_radians"] == target["angle_box_closed"]
            and tuple(map(tuple, target["angle_box_closed"])) == helper["ANGLES"]
            and zero["exponential"] == "exp(+i*(gamma_(n+j)-gamma_n)*log(q/p))"
            and zero["kernel_coordinate"] == "K_pq/sqrt(K_pp*K_qq), S_0p=S_0q=1",
            "common finite window, rho, closed angle box and phase convention")
    bounds = {entry["ordinal"]: entry for entry in target["results"]}
    anchors = [Anchor(case, entry, bounds[case[0]], target["bounds_denominator"])
               for case, entry in zip(CASES, zero["results"], strict=True)]

    first, second = (a.domain for a in anchors)
    require(before(first[0], second[0]) and before(second[1], first[1]),
            "the tighter block endpoints define the common domain")
    domain = second
    for anchor in anchors:
        anchor.clip(domain)
    events = sorted([edge for anchor in anchors for edge in anchor.grid.edges[1:-1]])
    shared = Grid([domain[0], *events, domain[1]])
    catalogs, owners, reports, hits, strengths, own_candidates = [], [], [], [], [], []
    for anchor in anchors:
        candidates = {cells: anchor.evidence(cells, helper) for cells in anchor.candidates()}
        own_candidates.append(candidates)
        accepted = {cells: result for cells, result in candidates.items()
                    if any(root["status"] == "inside" for root in result["roots"])}
        catalog, owner = shared_catalog(shared, anchor, candidates)
        catalogs.append(catalog)
        owners.append(owner)
        strengths.append([root["x"] for result in accepted.values() for root in result["roots"]
                          if root["status"] == "inside"])
        hits.append({cells for cells, own in catalog.items() if own in accepted})
        reports.append({
            "ordinal": anchor.n,
            "domain_ordinal_span": [anchor.n-H+anchor.sites[0], anchor.n-H+anchor.sites[-1]],
            "target_rectangle": anchor.target,
            "geometry": anchor.grid.count(),
            "own_rectangle_survivors": len(candidates),
            "own_rectangle_collision_counts": dict(Counter(map(pattern, candidates))),
            "root_counts": dict(Counter(root["status"] for result in candidates.values()
                                        for root in result["roots"])),
            "accepted_own_triples": len(accepted),
            "shared_rectangle_triples": len(catalog),
            "accepted_shared_triples": len(hits[-1]),
            "accepted_collision_counts": dict(Counter(map(pattern, accepted))),
            "own_rectangle_evidence": [{"cells": cells, **candidates[cells]}
                                       for cells in sorted(candidates)],
            "accepted_example": None,
        })
        if accepted:
            own = next(iter(accepted))
            reports[-1]["accepted_example"] = {**witness(anchor.grid, own), **accepted[own]}

    both_rectangle = sorted(catalogs[0].keys() & catalogs[1].keys())
    both_ckm = sorted(hits[0] & hits[1])
    joint = []
    for cells in both_rectangle:
        values = [anchor.evidence(catalog[cells], helper)
                  for anchor, catalog in zip(anchors, catalogs, strict=True)]
        accepted_x = [[root["x"] for root in a["roots"] if root["status"] == "inside"] for a in values]
        separated = all(a[1] < b[0] or b[1] < a[0] for a in accepted_x[0] for b in accepted_x[1])
        joint.append({**witness(shared, cells), "anchors": values, "both_ckm": cells in both_ckm,
                      "common_x_excluded": separated if cells in both_ckm else None})
    geometry = shared.count()
    total, repeated, rectangle, joint_count = count_from_midpoints(shared, owners, own_candidates)
    require(total == geometry["feasible_triples"]
            and rectangle == [len(catalog) for catalog in catalogs]
            and joint_count == len(both_rectangle), "midpoint-first counts agree")
    for row, collisions in zip(reports, repeated, strict=True):
        row["common_refinement_actual_ordinal_collision_counts"] = dict(collisions)
    independent_gaps = [max(a[0]-b[1], b[0]-a[1]) for a in strengths[0] for b in strengths[1]]
    report = {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "pinned_inputs": INPUTS,
        "precision_bits": ctx.prec,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "outward_denominator": SCALE,
        "geometry_endpoint_denominator": HEIGHT_SCALE,
        "complete_height_blocks": [a.domain for a in anchors],
        "closed_common_domain": domain,
        "tie": "smaller actual ordinal; first cell closed, all other cells left open and right closed",
        "weights": [6,7,6],
        "rho_exact": "1/2500",
        "angle_box_closed": target["angle_box_closed"],
        "geometry_common": geometry,
        "geometry_midpoint_first_recount": total,
        "independent_strength_pairs": len(independent_gaps),
        "independent_strength_pairs_minimum_separation_lower": min(independent_gaps),
        "continuous_phase_witness": continuous_point(anchors, helper),
        "anchors": reports,
        "joint_rectangle_triples": len(both_rectangle),
        "joint_ckm_triples": len(both_ckm),
        "joint_rectangle_evidence": joint,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
