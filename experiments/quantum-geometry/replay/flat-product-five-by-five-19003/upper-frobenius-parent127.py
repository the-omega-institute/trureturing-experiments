"""Certify and transfer the sole surviving leaf of closed R115 parent 127."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ARITHMETIC = runpy.run_path(str(HERE / "upper-frobenius-parent127-certificate.py"))
GRID, PARENT, LEAF = (ARITHMETIC[key] for key in ("GRID", "PARENT", "LEAF"))
LABEL = "R135_upper_frobenius_compression_parent127"
PREDECESSOR = "R134_upper_frobenius_compression_parent124"
ADDRESS = "100110"
TAG = (538, "")
AXES = (0, 2, 4)
R116_LINE = "b7ef434393e3f7140451f7d661421f404d588dc9056c55d441afa1c2a79e21da"
INPUT = {
    "partition_sha256": "01e63dbf97661ed521198fa090dc75fd0969c70ea43edfd7cf7ed5cce08d3e89",
    "excluded_endpoints_sha256": "57d3ae0706e1a7c3a98a1916d496cc349ead471c3ec464e235bdc7befb0b280c",
    "remaining_endpoints_sha256": "ea26a2c6836b075105cdbbe23aa331154bd426ec3e595668d0580c46d57ca083",
    "remaining_tagged_rows_sha256": "a8e3914428dd7db80caa49f2440c88041f55cb22826be45642605a29b30d89d2",
}
SELECTED = "9736cf7b672aa013a2fc9aaa0b4c02c5fe48a414ae09c6c08fdbf090fe16cdad"
RETAINED = "6bd3be4544bd4a2cf1950bc4348356086b87e230c8f7dc855d7afa8c55bcc165"


def intersection_widths(a, b):
    return tuple(min(a[i + 1], b[i + 1]) - max(a[i], b[i]) for i in AXES)


def contacts(boxes):
    counts = Counter()
    for box in boxes:
        widths = intersection_widths(LEAF, box)
        if min(widths) >= 0:
            counts[sum(width > 0 for width in widths)] += 1
    assert counts[3] == 0
    return dict(sorted(counts.items()))


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", GRID, "open")
    assert report["partition_leaves"] == 211691
    assert all(report[key] == value for key, value in INPUT.items())
    assert all(report["ordered_residual_stages"][PREDECESSOR][key] == value
               for key, value in INPUT.items())
    assert LABEL not in excluded

    parents = base["load"](bundle / "r115/remaining.json")
    parent = parents["cells"][127]
    assert parents["grid"] == GRID and tuple(parent) == PARENT
    assert all(min(intersection_widths(PARENT, box)) <= 0
               for index, box in enumerate(parents["cells"]) if index != 127)
    named_predecessor_widths = {
        "parent121": intersection_widths(PARENT, parents["cells"][121]),
        "parent124": intersection_widths(PARENT, parents["cells"][124]),
        "row8390": intersection_widths(PARENT, report["boundary_neighbor_row8390"]["tagged_row"][2]),
    }
    assert all(min(widths) < 0 for widths in named_predecessor_widths.values())
    balanced = runpy.run_path(str(HERE / "balanced.py"))
    markers, origin = balanced["parent_markers"](bundle, 127, parent, base)
    assert origin["r116_parent_line_sha256"] == R116_LINE
    decoded = {address: balanced["decode_address"](parent, address)
               for address, _, _ in markers}
    mark_boxes = set(decoded.values())
    assert len(mark_boxes) == len(markers) == 20
    assert all(min(intersection_widths(a, b)) <= 0 for a, b in combinations(mark_boxes, 2))
    assert sum(map(base["volume"], mark_boxes)) == base["volume"](PARENT)
    open_addresses = {address for address, mark, proof in markers if mark == "open" and proof == []}
    assert sorted(open_addresses) == ["100000", "100100", ADDRESS]
    assert len(open_addresses) == sum(mark == "open" for _, mark, _ in markers)
    assert decoded[ADDRESS] == LEAF
    assert {decoded[address] for address in open_addresses} & opened == {LEAF}

    earlier = set().union(*excluded.values())
    assert len(earlier) == sum(map(len, excluded.values())) == report["full_cost_excluded"]["boxes"] == 177430
    assert len(opened) == report["closed_residual"]["boxes"] == 34261
    assert earlier.isdisjoint(opened)
    assert base["endpoint_digest"](earlier) == INPUT["excluded_endpoints_sha256"]
    assert base["endpoint_digest"](opened) == INPUT["remaining_endpoints_sha256"]
    preexisting = []
    for address in sorted(open_addresses - {ADDRESS}):
        box = decoded[address]
        labels = [label for label, boxes in excluded.items() if box in boxes]
        assert len(labels) == 1
        preexisting.append({"address": address, "endpoints": box, "pass": labels[0]})

    hashes = {name: sha256() for name in ("incoming", "selected", "retained")}
    target = [TAG[0], TAG[1], list(LEAF), 127, base["PROBE"]]
    seen = set()
    previous_tag = first_tag = ordinal = None
    for line, row in base["residual_rows"](post512):
        serial, late, endpoints, index, _ = row
        box = tuple(endpoints)
        if box not in opened:
            continue
        tag = (serial, late)
        assert previous_tag is None or previous_tag < tag
        assert box not in seen and line == base["encode"](row)
        if first_tag is None:
            first_tag = tag
        previous_tag = tag
        seen.add(box)
        hashes["incoming"].update(line)
        if serial == TAG[0] or index == 127 or box == LEAF:
            assert row == target and ordinal is None
            ordinal = len(seen)
            hashes["selected"].update(line)
        else:
            hashes["retained"].update(line)
    assert seen == opened and first_tag == (147, "") and ordinal is not None
    digests = {name: digest.hexdigest() for name, digest in hashes.items()}
    assert digests == {"incoming": INPUT["remaining_tagged_rows_sha256"],
                       "selected": SELECTED, "retained": RETAINED}

    remaining = opened - {LEAF}
    disjointness = {
        "prior_exclusion_pairs": len(earlier),
        "prior_closed_contacts_by_dimension": contacts(earlier),
        "retained_pairs": len(remaining),
        "retained_closed_contacts_by_dimension": contacts(remaining),
        "parent124_transfer_pairs": len(excluded[PREDECESSOR]),
        "parent124_transfer_closed_contacts_by_dimension": contacts(excluded[PREDECESSOR]),
        "named_predecessor_intersection_widths": named_predecessor_widths,
        "positive_volume_intersections": 0,
        "duplicate_selection_count": 0,
    }
    assert not disjointness["parent124_transfer_closed_contacts_by_dimension"]
    exact = ARITHMETIC["certify"]()
    assert exact["bands"] == 256 and exact["minimum_ticks"] == [680978531, 680978532]
    assert exact["band_sha256"] == "98f64e75e676f4c71f8d35d9591288e1dbafd2509766ea5c2e5a6bc0dd365dc8"
    certificate = json.loads(ARITHMETIC["encode"](exact))
    transfer = base["stats"]({LEAF})
    assert transfer["coordinate_volume"] == "1/17592186044416"
    assert transfer["root_fraction"] == "1/2199023255552"
    assert earlier | opened == earlier | {LEAF} | remaining
    opened.remove(LEAF)
    excluded[LABEL] = {LEAF}
    final = summarize(report, excluded, opened, RETAINED)
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177431, 34260)
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": SELECTED},
        },
        "additional_certificates": {**report["additional_certificates"], "parent127": certificate},
        "upper_frobenius_parent127": {
            **origin, "R116_marker_count": len(markers), "open_R116_addresses": sorted(open_addresses),
            "preexisting_exclusions": preexisting,
            "ordered_ancestry": {"tagged_row": target, "address": ADDRESS, "row_sha256": SELECTED,
                                 "parent124_ordinal_one_based": ordinal},
            "first_retained_tag": first_tag, "stream_digests": digests, "disjointness": disjointness,
        },
    }
