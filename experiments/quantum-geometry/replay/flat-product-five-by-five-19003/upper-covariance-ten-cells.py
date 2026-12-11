"""Verify and transfer ten closed residual cells in their native post-557 order."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LABEL = "R143_upper_covariance_ten_cells"
PREDECESSOR = "R139_upper_rayleigh_tag557"
TAGS = (147, 185, 529, 530, 543, 544, 545, 552, 553, 811)
SHIFT = Q(1, 1000)
N = 16
KERNEL = runpy.run_path(str(HERE / "upper-covariance-parent129-certificate.py"))
emit, bracket, upper_sqrt, geometry = (KERNEL[name] for name in
    ("emit", "bracket", "upper_sqrt", "geometry"))


def arithmetic(rows):
    assert __debug__ and (KERNEL["GRID"], KERNEL["SCALE"], KERNEL["SHIFT"]) == (
        838860800000, 10**12, Q(1, 125))
    results = []
    minimum = None
    for entry in rows:
        row = entry["row"]
        limits = KERNEL["coordinates"](row[2])
        A = limits["A"] - KERNEL["SHIFT"] + SHIFT
        B = limits["B"] - KERNEL["SHIFT"] + SHIFT
        assert A > B > 0 and B < min(limits["tl"], limits["rl"], Q(1, 2))
        d_edges = [B * Q(i, N) for i in range(N + 1)]
        f_edges = [Q(i, N) for i in range(N + 1)]
        assert (d_edges[0], d_edges[-1], f_edges[0], f_edges[-1]) == (0, B, 0, 1)
        area = Q(0)
        band_hash = sha256()
        worst = None
        for j, (left, right) in enumerate(zip(d_edges, d_edges[1:])):
            # The determinant bound decreases throughout [0,B].
            determinant_sq = (A + left) * (B - left)
            determinant = upper_sqrt(determinant_sq)
            for k, (f0, f1) in enumerate(zip(f_edges, f_edges[1:])):
                area += (right - left) * (f1 - f0)
                band = geometry(limits, right, f0, f1)
                lead_sq = band["V"] * right
                margin = band["floor"] - determinant - upper_sqrt(lead_sq)
                assert margin > 0, (row[:2], j, k, bracket(margin))
                band_hash.update(emit([[j,k], [left,right], [f0,f1], band["floor"],
                                       band["V"], determinant_sq, lead_sq, margin]))
                record = (margin, j, k)
                worst = record if worst is None else min(worst, record)
        assert area == B
        result = dict(row=row[:2], A=str(A), B=str(B), count=N*N, minimum_band=list(worst[1:]),
                      ticks=bracket(worst[0]), bands_sha256=band_hash.hexdigest(), passes=True)
        assert result == entry["shared_upper_certificate"], row[:2]
        results.append(result)
        record = (worst[0], row[:2], *worst[1:])
        minimum = record if minimum is None else min(minimum, record)
    return dict(shift=str(SHIFT), bands_per_axis=N, closed_bands=len(rows)*N*N,
                tick_denominator=KERNEL["SCALE"], minimum_margin_ticks=bracket(minimum[0]),
                minimum_row=minimum[1], minimum_band=list(minimum[2:]), rows=results)


def check_ancestry(bundle, rows, base):
    balanced = runpy.run_path(str(HERE / "balanced.py"))
    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == KERNEL["GRID"]
    cache = {}
    for entry in rows:
        ancestry = entry["ancestry"]
        _, address_suffix, endpoints, parent, family = entry["row"]
        assert address_suffix == "" and family == base["PROBE"]
        assert parent == ancestry["parent"] and parents["cells"][parent] == ancestry["parent_endpoints"]
        if parent not in cache:
            cache[parent] = balanced["parent_markers"](bundle, parent, parents["cells"][parent], base)
        markers, origin = cache[parent]
        address = ancestry["address"]
        assert origin["r116_parent_line_sha256"] == ancestry["R116_parent_line_sha256"]
        assert len(markers) == ancestry["markers"] and len(address) == 6
        assert [marker for marker in markers if marker[0] == address] == [[address, "open", []]]
        assert balanced["decode_address"](parents["cells"][parent], address) == tuple(endpoints)


def check_order(post512, opened, manifest, base):
    incoming, selected, retained = (sha256() for _ in range(3))
    expected = {(entry["row"][0], entry["row"][1]): entry for entry in manifest["rows"]}
    prior_key = None
    seen = set()
    order, incoming_prefix, retained_prefix = [], [], []
    byte_counts = dict(incoming=0, selected=0, retained=0)
    for line, row in base["residual_rows"](post512):
        box = tuple(row[2])
        if box not in opened:
            continue
        key = tuple(row[:2])
        assert box not in seen and (prior_key is None or prior_key < key)
        assert line == base["encode"](row)
        seen.add(box)
        prior_key = key
        incoming.update(line)
        byte_counts["incoming"] += len(line)
        if len(incoming_prefix) < 3:
            incoming_prefix.append(row[:2])
        if key in expected:
            entry = expected.pop(key)
            assert row == entry["row"] and len(seen) == entry["post557_portable_ordinal"]
            assert sha256(line).hexdigest() == entry["sha256"]
            order.append(key[0])
            selected.update(line)
            byte_counts["selected"] += len(line)
        else:
            if len(retained_prefix) < 3:
                retained_prefix.append(row)
            retained.update(line)
            byte_counts["retained"] += len(line)
    before, after = manifest["before"], manifest["after"]
    assert seen == opened and not expected and tuple(order) == TAGS
    assert incoming_prefix == before["prefix"]
    assert retained_prefix == manifest["retained_prefix_rows"]
    assert [row[:2] for row in retained_prefix] == after["prefix"]
    assert byte_counts == dict(incoming=before["uncompressed_bytes"],
                               selected=manifest["transfer"]["uncompressed_bytes"],
                               retained=after["uncompressed_bytes"])
    assert incoming.hexdigest() == before["tagged_sha256"]
    assert selected.hexdigest() == manifest["selected_tagged_sha256"]
    assert retained.hexdigest() == after["tagged_sha256"]
    return byte_counts


def closed_contact_dimension(a, b):
    widths = [min(a[i+1], b[i+1]) - max(a[i], b[i]) for i in (0, 2, 4)]
    if min(widths) < 0:
        return None
    dimension = sum(width > 0 for width in widths)
    assert dimension < 3, (a, b)
    return dimension


def contacts(pairs):
    counts = {str(dimension): 0 for dimension in range(3)}
    for a, b in pairs:
        dimension = closed_contact_dimension(a, b)
        if dimension is not None:
            counts[str(dimension)] += 1
    return counts


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert __debug__
    manifest = base["load"](HERE / "upper-covariance-ten-cells.json")
    rows = manifest["rows"]
    assert tuple(entry["row"][0] for entry in rows) == TAGS
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", KERNEL["GRID"], "open")
    assert report["partition_leaves"] == 211691 and LABEL not in excluded
    assert all(report[key] == report["ordered_residual_stages"][PREDECESSOR][key] == value
               for key, value in manifest["predecessor"].items())
    before, after = manifest["before"], manifest["after"]
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == before["excluded"] == 177439
    assert prior.isdisjoint(opened) and len(opened) == before["count"] == 34252
    assert base["endpoint_digest"](opened) == before["canonical_endpoint_sha256"]
    assert base["endpoint_digest"](prior) == report["excluded_endpoints_sha256"]
    ordered_boxes = [tuple(entry["row"][2]) for entry in rows]
    selected = set(ordered_boxes)
    assert len(selected) == len(rows) == 10 and selected <= opened
    retained = opened - selected
    assert len(retained) == after["count"] == 34242
    assert base["endpoint_digest"](selected) == manifest["selected_endpoints_sha256"]
    assert base["endpoint_digest"](retained) == after["canonical_endpoint_sha256"]
    check_ancestry(bundle, rows, base)
    stream_bytes = check_order(post512, opened, manifest, base)
    disjointness = {
        "prior_exclusion_pairs": len(selected) * len(prior),
        "selected_pairs": len(selected) * (len(selected) - 1) // 2,
        "retained_pairs": len(selected) * len(retained),
        "positive_volume_intersections": 0,
        "selected_closed_contacts_by_dimension": contacts(combinations(ordered_boxes, 2)),
        "rows": [],
    }
    for entry, box in zip(rows, ordered_boxes):
        retained_contacts = contacts((box, other) for other in retained)
        assert retained_contacts == entry["retained_contacts_by_dimension"]
        disjointness["rows"].append({
            "tag": entry["row"][:2],
            "prior_closed_contacts_by_dimension": contacts((box, other) for other in prior),
            "retained_closed_contacts_by_dimension": retained_contacts,
        })
    exact = arithmetic(rows)
    assert exact["minimum_margin_ticks"] == manifest["minimum_margin_ticks"]
    assert exact["minimum_row"] == [147, ""] and exact["minimum_band"] == [0, 15]
    transfer = base["stats"](selected)
    pin = manifest["transfer"]
    assert transfer == dict(boxes=pin["leaf_count"], integer_volume=int(pin["integer_volume"]),
                            coordinate_volume=pin["coordinate_volume"], root_fraction=pin["root_fraction"])
    final = summarize(report, {**excluded, LABEL: selected}, retained, after["tagged_sha256"])
    assert final["full_cost_excluded"]["boxes"] == after["excluded"] == 177449
    for key in ("integer_volume", "coordinate_volume", "root_fraction"):
        assert Q(final["closed_residual"][key]) == Q(after[key])
    opened.difference_update(selected)
    excluded[LABEL] = selected
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transfer,
                    "selected_ordered_tagged_rows_sha256": manifest["selected_tagged_sha256"]},
        },
        "additional_certificates": {**report["additional_certificates"], "ten_cells": exact},
        "upper_covariance_ten_cells": {
            "ordered_ancestry": [{key: entry[key] for key in
                ("row", "sha256", "ancestry", "post557_portable_ordinal")} for entry in rows],
            "selected_endpoints_sha256": manifest["selected_endpoints_sha256"],
            "first_retained_tag": manifest["retained_prefix_rows"][0][:2],
            "retained_prefix_rows": manifest["retained_prefix_rows"],
            "stream_bytes": stream_bytes,
            "disjointness": disjointness,
        },
    }
