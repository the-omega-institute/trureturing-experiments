"""Certify balanced-contraction exclusions on the conditional partition."""

from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import product
import json
from math import isqrt

GRID = 838860800000
SCALE = 10**12
C0 = Q(43, 2000)
AXES = (0, 2, 4)
FAMILY = "R115_open_original_probe_1"
CELL = (43417600000, 43443200000, 111001600000, 111052800000, 136780800000, 136806400000)
SLAB = (41779200000, 41881600000, 112230400000, 112384000000, 136704000000, 136806400000)
R124 = "R123_balanced_contraction"
R125 = "R125_balanced_contraction_parent5945_slab"
PASSES = (
    (R124, 7365, CELL, (1, 1, 1), 1, 160034, 51657,
     "21f89fd2ace116eda6d95886255a90062dc8ae1f2d070bbf97af718b0c48c872",
     "8b9a3dc295fcf405ab525681fd09ee76223e7b1a30313cda1f5c18a776cfa0da"),
    (R125, 5945, SLAB, (4, 3, 4), 48, 160082, 51609,
     "fbf8bec7d6b8dcc952ac3f9e61cda3ff0504ce70ea26823dfdee370ae62b5bad",
     "c6a6d5c9ce82357a8cdaeb975239c33df5825044eb01549db01b3a7fdd36d1a8"),
)

FULL_PARENTS = {
    5945: ((41779200000, 41881600000, 112230400000, 112435200000, 136704000000, 136806400000),
           (3, 48, 13)),
    7365: ((43417600000, 43520000000, 111001600000, 111206400000, 136704000000, 136806400000),
           (17, 1, 31)),
}
FULL_PASS = "R129_balanced_contraction_full_parents"


def root(value, up=False):
    assert isinstance(value, Q) and value >= 0
    lo = Q(isqrt(value.numerator * SCALE**2 // value.denominator), SCALE)
    hi = lo if lo**2 == value else lo + Q(1, SCALE)
    assert lo**2 <= value <= hi**2
    return hi if up else lo


def upper(value):
    return root(value, True)


def enclosure(bounds):
    sl, sh, tl, th, rl, rh = (Q(n, GRID) for n in bounds)
    dl, dh = 1 - th, 1 - tl
    hl, hh = Q(3, 1000) + 3 * sl**2, Q(3, 1000) + 3 * sh**2
    kl, kh = 2 * tl - rh, 2 * th - rl
    qhi = kh - hl - C0
    assert 0 < sl < sh and 0 < tl < th < rl < rh < Q(1, 2)
    assert 0 < qhi < min(tl, rl) and rh < dl
    derivative_guards = (root(dl / rh) + root(tl / (1 - rl)),
                         root(rl / dh) + root((1 - rh) / th))
    assert min(derivative_guards) > 2
    f_lo = root(dl * rl) - upper(th * (1 - rl)) - rl + th
    f_hi = upper(dh * rh) - root(tl * (1 - rh)) - rh + tl
    assert 0 < hl <= hh < f_lo <= f_hi
    return (tl, th, rl, rh, dl, dh, hl, kl, qhi, f_hi - hl, f_lo), {
        "derivative_guard_lower_sums": list(map(str, derivative_guards)),
        "F_lo": str(f_lo), "F_hi": str(f_hi), "h_lo": str(hl), "h_hi": str(hh),
        "Q_hi": str(qhi), "epsilon_lo": str(f_lo - hh), "epsilon_hi": str(f_hi - hl),
    }


def cost_margin(data, deficit_index, mismatch_index, skew_index):
    tl, th, rl, rh, dl, dh, hl, kl, qhi, eps, f_lo = data
    dlo, u = qhi * deficit_index / 10, qhi * (deficit_index + 1) / 10
    flo, fhi = Q(mismatch_index, 10), Q(mismatch_index + 1, 10)
    # The ell bands cover [0, (1-flo)*eps], including both endpoints.
    residual = (1 - flo) * eps
    ell_hi = residual * (skew_index + 1) / 10
    rest = residual * (10 - skew_index) / 10

    pj, il, ih, bl, bh = root(1 - u), root(1 - rh), upper(1 - rl), root(tl), upper(th)
    wb, wi = 1 - pj * bl, 1 - pj * il
    b1, b2 = pj * bl - upper(u * dh), 1 - bh - upper(u * dh)
    i1, i2 = pj * il - upper(u * rh), 1 - upper((1 - u) * (1 - rl)) - upper(u * rh)
    assert min(b1, b2, i1, i2) > 0
    mu_b, mu_i = b1 * b2, i1 * i2
    rho_i, rho_b = (rl + 1 - ih) / 2, (dl + 1 - bh) / 2
    gamma_i, gamma_b = il * (1 - ih) / 2, bl * (1 - bh) / 2
    defect = max(1 / (4 * root(rho_i * rho_b)), 1 / (4 * root(gamma_i * gamma_b)))

    star_lo = root(dl * rl)
    m = fhi * min(eps / f_lo, eps / (eps + hl))
    assert 0 <= m < 1 and 0 < star_lo and 0 <= ell_hi < 2
    z, sqrt_m, w = upper(fhi * eps / (2 * star_lo)), upper(m), root(1 - m)
    cross = min(rest / (2 * root(mu_b * mu_i)), upper(m * rest / mu_b))
    sym = (defect * rest + cross + sqrt_m * z) / w
    skew = (defect * rest + cross + (1 + sqrt_m) * z) / w
    tail_sq = 1 - max(1 / (2 * rho_b), 1 / (2 * gamma_b), 1 / mu_b) * rest
    tail_sq -= z*z + sym*sym + skew*skew
    assert tail_sq > 0

    c = root((1 - upper(th * (1 - rl)) + star_lo) / 2)
    e = upper((1 - root(tl * (1 - rh)) - star_lo) / 2)
    g = min(Q(1), root(dl * tail_sq),
            c*w - e*z - ((upper(dh) - root(rl))*sqrt_m + upper(dh)*sym) / 2)
    g -= upper((e*z)**2 + dh*sym**2)
    assert 0 < g <= 1
    y = upper(min(max(wb / mu_b, wi / mu_i) * rest,
                  wb * rest / mu_b + wi * min(m, rest / mu_i)))
    trace = upper(u * (ell_hi + (upper(ell_hi) + y)**2 / g**2 - y*y))
    covariance = upper((qhi - dlo) * (1 - kl - C0 + u + rest))
    b_lo, b_hi = root(tl * (1 - tl)), upper(th * (1 - th))
    delta = upper(rh * (1 - rh)) - b_lo
    assert delta >= 0
    return b_lo * root(tail_sq) - delta * sqrt_m - b_hi * sym - trace - covariance


def certify(bounds, encode):
    data, scalar = enclosure(bounds)
    ledger = sha256()
    minimum = None
    for index in product(range(10), repeat=3):
        margin = cost_margin(data, *index)
        assert margin > 0, (bounds, index, margin)
        ledger.update(encode([index, str(margin)]))
        candidate = (margin, index)
        minimum = candidate if minimum is None else min(minimum, candidate)
    margin, index = minimum
    scaled = SCALE * margin
    return {**scalar, "rational_root_grid": SCALE, "cost_triples": 1000,
            "coordinate_margin_jsonl_sha256": ledger.hexdigest(),
            "minimum_exact": str(margin), "minimum_indices_zero_based": list(index),
            "minimum_bracket_1e12": [scaled.__floor__(), scaled.__ceil__()]}


def ancestry(bundle, parent_index, target, shape, base):
    parent_path = bundle / "r115/remaining.json"
    parent = base["load"](parent_path)["cells"][parent_index]
    ticks = []
    for axis, count in zip(AXES, shape):
        step, remainder = divmod(parent[axis + 1] - parent[axis], 4)
        start, offset = divmod(target[axis] - parent[axis], step)
        assert step > 0 and remainder == offset == 0 and 0 <= start < start + count <= 4
        assert target[axis + 1] == parent[axis] + (start + count)*step
        ticks.append([(parent[axis] + k*step, parent[axis] + (k + 1)*step)
                      for k in range(start, start + count)])
    wanted = {sum(parts, ()) for parts in product(*ticks)}
    markers, origin = parent_markers(bundle, parent_index, parent, base)
    addresses = {}
    for address, mark, proof in markers:
        box = decode_address(parent, address)
        if box in wanted:
            assert len(address) == 6 and mark == "open" and proof == [] and box not in addresses
            addresses[box] = address
    assert addresses.keys() == wanted
    return addresses, origin


def parent_markers(bundle, parent_index, parent, base):
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as stream:
        header = json.loads(next(stream))
        assert header["source_sha256"] == base["describe"](bundle / "r115/remaining.json")["sha256"]
        assert header["grid"] == GRID and header["depth"] == 6
        line = next(row for index, row in enumerate(stream) if index == parent_index)
    index, markers = json.loads(line)
    assert index == parent_index
    return markers, {"r115_parent_index": parent_index, "r115_parent_endpoints": parent,
                     "r116_parent_line_sha256": sha256(line).hexdigest()}


def decode_address(parent, address):
    assert len(address) <= 6 and set(address) <= {"0", "1"}
    bounds = list(parent)
    for axis, bit in zip((4, 0, 2, 4, 0, 2), address):
        middle, remainder = divmod(bounds[axis] + bounds[axis + 1], 2)
        assert remainder == 0 and bounds[axis] < middle < bounds[axis + 1]
        bounds[axis + (bit == "0")] = middle
    return tuple(bounds)


def contacts(boxes, target):
    counts = Counter()
    for box in boxes:
        widths = [min(box[i + 1], target[i + 1]) - max(box[i], target[i]) for i in AXES]
        if min(widths) >= 0:
            counts[sum(width > 0 for width in widths)] += 1
    assert 3 not in counts
    return dict(sorted(counts.items()))


def extend(bundle, post512, selected83, report, excluded, opened, base, summarize):
    """Check ancestry, ordered row subtraction, and exact margins for both passes."""
    assert report["threshold"] == "19003/1000" and report["grid"] == GRID
    assert report["global_inclusive_threshold"] == "open"
    assert report["partition_sha256"] == "54e8af82cf77982d1a37d6bca610533e9b8200259a425e9fae03ff8335477d0f"
    assert report["full_cost_excluded"]["boxes"] == 160033
    assert report["closed_residual"]["boxes"] == 51658
    assert SLAB[1] < CELL[0]
    with gzip.open(bundle / "r116/geometry.json.gz", "rt") as stream:
        geometry = json.load(stream)
    assert geometry["grid"] == GRID and geometry["eta"] == "3/1000"
    removed83 = {(row[0], row[1]): row for row in selected83}
    assert len(removed83) == 83
    targets = {}
    details = {}
    for label, parent, bounds, shape, count, *_ in PASSES:
        addresses, origin = ancestry(bundle, parent, bounds, shape, base)
        assert len(addresses) == count and addresses.keys() <= opened
        assert addresses.keys().isdisjoint(targets)
        targets.update({box: (label, parent, address) for box, address in addresses.items()})
        details[label] = {**origin, "closed_integer_endpoints": bounds, "ancestry": []}

    selected = {label: sha256() for label, *_ in PASSES}
    retained = [sha256() for _ in range(len(PASSES) + 1)]
    boxes = {label: set() for label, *_ in PASSES}
    for line, row in base["residual_rows"](post512):
        serial, late, endpoints, parent, family = row
        key, box = (serial, late), tuple(endpoints)
        if key in removed83:
            assert removed83.pop(key) == row and box not in targets
            continue
        assert box in opened
        retained[0].update(line)
        hit = targets.pop(box, None)
        if hit is not None:
            label, wanted_parent, address = hit
            assert late == "" and parent == wanted_parent and family == FAMILY
            assert line == base["encode"](row)
            assert geometry["remaining"][serial] == [endpoints, parent, family]
            boxes[label].add(box)
            selected[label].update(line)
            details[label]["ancestry"].append({
                "tagged_row": row, "cyclic_rst_address": address,
                "row_sha256": sha256(line).hexdigest(),
            })
        if hit is None or hit[0] == R125:
            retained[1].update(line)
        if hit is None:
            retained[2].update(line)
    assert not targets and not removed83
    assert retained[0].hexdigest() == report["remaining_tagged_rows_sha256"]

    for i, (label, _, bounds, _, count, closed_count, open_count, row_hash, partition_hash) in enumerate(PASSES):
        assert len(boxes[label]) == count and label not in excluded
        assert selected[label].hexdigest() == row_hash
        assert sum(map(base["volume"], boxes[label])) == base["volume"](bounds)
        opened.difference_update(boxes[label])
        details[label].update({
            "selected_tagged_rows_sha256": row_hash,
            "old_exclusion_contacts_by_dimension": contacts(set().union(*excluded.values()), bounds),
            "other_residual_contacts_by_dimension": contacts(opened, bounds),
            "certificate": certify(bounds, base["encode"]),
        })
        excluded[label] = boxes[label]
        summary = summarize(report, excluded, opened, retained[i + 1].hexdigest())
        assert summary["partition_sha256"] == partition_hash
        assert summary["full_cost_excluded"]["boxes"] == closed_count
        assert summary["closed_residual"]["boxes"] == open_count
        details[label]["partition"] = summary
    return {**report, **summary, "balanced_overlays": details,
            "by_exclusion_pass": {**report["by_exclusion_pass"],
                                  **{label: base["stats"](boxes[label]) for label, *_ in PASSES}}}


def extend_full_parents(bundle, post512, report, excluded, opened, base, summarize):
    """Prove both full parents and transfer their ordered post-#3063 residual rows."""
    assert report["partition_sha256"] == PASSES[-1][-1]
    parents = base["load"](bundle / "r115/remaining.json")["cells"]
    balanced = set().union(*(excluded[label] for label, *_ in PASSES))
    assert len(balanced) == sum(entry[4] for entry in PASSES) == 49
    pending_balanced = balanced.copy()
    pending = {}
    details = {}
    for index, (bounds, expected_counts) in FULL_PARENTS.items():
        parent = parents[index]
        assert tuple(parent) == bounds
        markers, origin = parent_markers(bundle, index, parent, base)
        fine_addresses = set()
        groups = {"r116": [], "pr3063": [], "transferred": []}
        for address, mark, proof in markers:
            box = decode_address(parent, address)
            # Expanding terminal prefixes tests disjointness and coverage even at mixed depths.
            children = {address + "".join(bits) for bits in product("01", repeat=6 - len(address))}
            assert children.isdisjoint(fine_addresses)
            fine_addresses.update(children)
            if mark != "open":
                assert box in excluded["R116"]
                groups["r116"].append(address)
            else:
                assert len(address) == 6 and proof == []
                if box in balanced:
                    pending_balanced.remove(box)
                    groups["pr3063"].append(address)
                else:
                    assert box in opened and box not in pending
                    pending[box] = (index, address)
                    groups["transferred"].append(address)
        assert len(fine_addresses) == 64
        assert tuple(map(len, groups.values())) == expected_counts
        details[index] = {**origin, "addresses_by_pass": groups, "ordered_ancestry": [],
                          "certificate": certify(bounds, base["encode"])}
    assert FULL_PARENTS[5945][0][1] < FULL_PARENTS[7365][0][0]
    assert not pending_balanced
    boxes = set(pending)
    assert len(boxes) == 44 and boxes.isdisjoint(balanced)
    # The full boxes contain the old transfers. Only the new leaves are subtracted.
    contacts_3063 = Counter()
    for box in boxes:
        contacts_3063.update(contacts(balanced, box))

    before, selected, remaining = sha256(), sha256(), sha256()
    for line, row in base["residual_rows"](post512):
        _, late, endpoints, parent, family = row
        box = tuple(endpoints)
        if box not in opened:
            continue
        before.update(line)
        hit = pending.pop(box, None)
        if hit is None:
            remaining.update(line)
        else:
            index, address = hit
            assert parent == index and late == "" and family == FAMILY
            assert line == base["encode"](row)
            selected.update(line)
            details[index]["ordered_ancestry"].append({
                "tagged_row": row, "cyclic_rst_address": address,
                "row_sha256": sha256(line).hexdigest(),
            })
    assert not pending
    assert before.hexdigest() == report["remaining_tagged_rows_sha256"]
    assert selected.hexdigest() == "f8dc77cd146d80ef522bb4db3c2b58fa1d659f3b8c7aaf73a6bbd6c225fa7a1e"
    assert remaining.hexdigest() == "2932e3159eb3b6358803c1ca04800dd7637a65e0feacf0f88b86038089b61a8c"
    assert FULL_PASS not in excluded
    opened.difference_update(boxes)
    excluded[FULL_PASS] = boxes
    summary = summarize(report, excluded, opened, remaining.hexdigest())
    assert summary["full_cost_excluded"]["boxes"] == 160126
    assert summary["closed_residual"]["boxes"] == 51565
    return {**report, **summary, "full_parent_overlay": {
                "base_partition_sha256": report["partition_sha256"],
                "selected_tagged_rows_sha256": selected.hexdigest(),
                "pr3063_contacts_by_dimension": dict(sorted(contacts_3063.items())),
                "parents": details,
            },
            "by_exclusion_pass": {**report["by_exclusion_pass"], FULL_PASS: base["stats"](boxes)}}
