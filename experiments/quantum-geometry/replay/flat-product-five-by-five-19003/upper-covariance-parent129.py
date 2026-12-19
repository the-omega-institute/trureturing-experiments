"""Transfer the six live leaves of closed R115 parent 129 after parent 127."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LABEL = "R136_upper_covariance_parent129"
PREDECESSOR = "R135_upper_frobenius_compression_parent127"
ARITHMETIC = runpy.run_path(str(HERE / "upper-covariance-parent129-certificate.py"))
GRID, PARENT = ARITHMETIC["GRID"], tuple(ARITHMETIC["PARENT"])
AXES = (0, 2, 4)
INPUT = {
    "partition_sha256": "30db41cf0477a7d0010af52d5245cc84537cff00c964d09b35ad5eccd7c431f5",
    "excluded_endpoints_sha256": "cd5164e650b07159456555a576efe493995e9269cd1591c3019049a47e3d73f2",
    "remaining_endpoints_sha256": "d1294697a8629c3def9bff20d509a88a214605d7d6d343386da6e2b4c8d39a01",
    "remaining_tagged_rows_sha256": "6bd3be4544bd4a2cf1950bc4348356086b87e230c8f7dc855d7afa8c55bcc165",
}
TARGETS = {
    539: "000110", 540: "100010", 541: "100110",
    550: "110000", 551: "110100", 556: "110110",
}
ALREADY_EXCLUDED = {"000000", "000100", "100000", "100100", "100101"}
SELECTED = "36d956c39ed21a64a4d5bdd396b0f9906e86fe06eb01bfed4e493ccc04e5bce8"


def overlaps(a, b):
    return all(max(a[i], b[i]) < min(a[i + 1], b[i + 1]) for i in AXES)


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", GRID, "open")
    assert report["partition_leaves"] == 211691
    assert all(report[key] == report["ordered_residual_stages"][PREDECESSOR][key] == value
               for key, value in INPUT.items())
    earlier = set().union(*excluded.values())
    assert len(earlier) == sum(map(len, excluded.values())) == 177431
    assert len(opened) == 34260 and earlier.isdisjoint(opened) and LABEL not in excluded
    assert base["endpoint_digest"](earlier) == INPUT["excluded_endpoints_sha256"]
    assert base["endpoint_digest"](opened) == INPUT["remaining_endpoints_sha256"]

    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == GRID and tuple(parents["cells"][129]) == PARENT
    assert all(not overlaps(PARENT, box) for i, box in enumerate(parents["cells"]) if i != 129)
    balanced = runpy.run_path(str(HERE / "balanced.py"))
    markers, origin = balanced["parent_markers"](bundle, 129, list(PARENT), base)
    assert origin["r116_parent_line_sha256"] == "1f368a093abd610d71b8d4b3b97bbfc01303ffcf37b1c9802d6331bca0ae1dfc"
    decoded = {address: balanced["decode_address"](PARENT, address) for address, _, _ in markers}
    marker_boxes = set(decoded.values())
    assert len(marker_boxes) == len(decoded) == len(markers) == 27
    assert all(not overlaps(a, b) for a, b in combinations(marker_boxes, 2))
    assert sum(map(base["volume"], marker_boxes)) == base["volume"](PARENT)
    open_addresses = {address for address, mark, proof in markers if mark == "open" and proof == []}
    assert len(open_addresses) == sum(mark == "open" for _, mark, _ in markers) == 11
    assert open_addresses == set(TARGETS.values()) | ALREADY_EXCLUDED
    selected_boxes = {decoded[address] for address in TARGETS.values()}
    assert opened & {decoded[address] for address in open_addresses} == selected_boxes
    preexisting = []
    for address in sorted(ALREADY_EXCLUDED):
        box = decoded[address]
        labels = [label for label, boxes in excluded.items() if box in boxes]
        assert len(labels) == 1
        preexisting.append({"address": address, "endpoints": box, "pass": labels[0]})

    hashes = {name: sha256() for name in ("incoming", "selected", "retained")}
    byte_counts = dict.fromkeys(hashes, 0)
    seen, ancestry = set(), []
    previous = first_tag = first_retained = None
    for line, row in base["residual_rows"](post512):
        serial, suffix, endpoints, parent, family = row
        box, tag = tuple(endpoints), (serial, suffix)
        if box not in opened:
            continue
        assert line == base["encode"](row) and (previous is None or previous < tag)
        assert box not in seen
        seen.add(box)
        if first_tag is None:
            first_tag = tag
        previous = tag
        hashes["incoming"].update(line)
        byte_counts["incoming"] += len(line)
        if parent == 129 or box in selected_boxes or serial in TARGETS:
            assert parent == 129 and serial in TARGETS and suffix == "" and family == base["PROBE"]
            address = TARGETS[serial]
            assert box == decoded[address]
            ancestry.append({"tagged_row": row, "address": address, "row_sha256": sha256(line).hexdigest(),
                             "parent127_ordinal_one_based": len(seen)})
            lane = "selected"
        else:
            assert not overlaps(PARENT, box)
            if first_retained is None:
                first_retained = tag
            lane = "retained"
        hashes[lane].update(line)
        byte_counts[lane] += len(line)
    assert seen == opened and first_tag == first_retained == (147, "")
    assert [entry["tagged_row"][0] for entry in ancestry] == list(TARGETS)
    digests = {name: digest.hexdigest() for name, digest in hashes.items()}
    assert digests["incoming"] == INPUT["remaining_tagged_rows_sha256"] and digests["selected"] == SELECTED
    assert byte_counts == {"incoming": 4201000, "selected": 720, "retained": 4200280}
    assert all(not overlaps(box, other) for box in selected_boxes for other in earlier)
    assert all(not overlaps(a, b) for a, b in combinations(selected_boxes, 2))

    exact = ARITHMETIC["arithmetic"]()
    assert exact["number_of_closed_bands"] == 256 and exact["minimum"]["indices"] == [0, 15]
    assert exact["minimum_margin_ticks"] == [564321355, 564321356]
    assert exact["minimum_squared_margin_ticks"] == [365524568, 365524569]
    assert exact["exact_band_stream_sha256"] == "18a673c4dea752f90aac1d886ea9785146d7df1a179d5a869e516211e46762a0"
    certificate = json.loads(ARITHMETIC["emit"](exact))

    transfer = base["stats"](selected_boxes)
    assert transfer["boxes"] == 6 and transfer["coordinate_volume"] == "3/8796093022208"
    assert transfer["root_fraction"] == "3/1099511627776"
    opened.difference_update(selected_boxes)
    excluded[LABEL] = selected_boxes
    final = summarize(report, excluded, opened, digests["retained"])
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177437, 34254)
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": SELECTED},
        },
        "additional_certificates": {**report["additional_certificates"], "parent129": certificate},
        "upper_covariance_parent129": {
            **origin, "R116_marker_count": len(markers), "open_R116_addresses": sorted(open_addresses),
            "preexisting_exclusions": preexisting, "ordered_ancestry": ancestry,
            "first_retained_tag": first_retained, "stream_digests": digests, "stream_bytes": byte_counts,
            "selected_endpoints_sha256": base["endpoint_digest"](selected_boxes),
            "disjointness": {"prior_exclusion_pairs": len(earlier)*len(selected_boxes),
                             "retained_parent_pairs": len(opened),
                             "selected_pairs": len(selected_boxes)*(len(selected_boxes)-1)//2,
                             "positive_volume_intersections": 0},
        },
    }
