"""Compose the verified tag 52768 exclusion with the native closed 357-cell batch."""

from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABEL = "R148_upper_covariance_tag52768"
PREDECESSOR = "R148_upper_covariance_closed357"
ROW_SHA = "c3ccbaf01e839fe6f3304f721fcc3c3def725fb5b5054a55b7c3960aa91944c3"
CERTIFICATE_SHA = "8af61c33df72c6335f68f228a66c7cde35203970db3fd4c3a38415bfbc39e7cb"
INPUT = {
    "partition_sha256": "133c446655435b164c6bfe22c7dee4df27d20607ed011e9deda3b5c506839de6",
    "excluded_endpoints_sha256": "e37b3b6c66f0cca29bbea99e7637f6a8feec1d558bbed489d7a213964825cee7",
    "remaining_endpoints_sha256": "107e43cbbf8e8c9f8ab10244fe58b87c9d54f40f8f513748b7423bcdaf1b5aba",
    "remaining_tagged_rows_sha256": "3d62fbc2eae0b8386457c9de6be1dc2e4daa978e430c0980239ee6e0b8805ee3",
}
OUTPUT = {
    "partition_sha256": "123b3a26c43e0d262d629e9e56f8fdc83144c2e523b09f1f247ec2bf92e94d96",
    "excluded_endpoints_sha256": "ba8be68b7a847f547e682ea6fdb245b0369f647fbe5d961bb6570f7d6d3183df",
    "remaining_endpoints_sha256": "124e13c82d1542d63add112366fdab2c947e7804033f90fce6b9826dc4e60b60",
    "remaining_tagged_rows_sha256": "55e892bcd9a7b2e7afbd599cf6a6c59c19df589dc3a951597baee30fc96d0f01",
}
AXES = (0, 2, 4)


def closed_contacts(target, boxes):
    counts = dict.fromkeys("0123", 0)
    for box in boxes:
        widths = [min(target[i + 1], box[i + 1]) - max(target[i], box[i]) for i in AXES]
        if min(widths) >= 0:
            counts[str(sum(width > 0 for width in widths))] += 1
    return counts


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert __debug__
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", 838860800000, 211691, "open")
    previous = report["ordered_residual_stages"][PREDECESSOR]
    fields = (*INPUT, "closed_residual", "full_cost_excluded")
    assert all(report[key] == previous[key] for key in fields)
    assert all(report[key] == value for key, value in INPUT.items())
    batch = report["upper_covariance_closed357"]
    batch_certificate = report["additional_certificates"]["closed357"]
    assert batch_certificate["coupled_shift"] == "1/80" and batch_certificate["cells_proved"] == 357
    assert LABEL not in excluded and LABEL not in report["ordered_residual_stages"]
    assert LABEL not in report["by_exclusion_pass"] and "tag52768" not in report["additional_certificates"]
    assert "upper_covariance_tag52768" not in report

    # This is the output of the completed exact R148 proof, pinned as an input.
    raw_certificate = (HERE / "upper-covariance-tag52768-certificate.json").read_bytes()
    assert sha256(raw_certificate).hexdigest() == CERTIFICATE_SHA
    certificate = json.loads(raw_certificate)
    target = certificate["tagged_row"]
    target_box = tuple(target[2])
    raw_target = base["encode"](target)
    assert target[:2] == [52768, ""] and target[4] == base["PROBE"]
    assert sha256(raw_target).hexdigest() == ROW_SHA
    assert [row for row in batch["outside_transfer_rows"] if row[:2] == target[:2]] == [target]
    assert target not in batch["tagged_rows"] and target_box not in excluded[PREDECESSOR]
    projection = bundle / "projection/remaining.jsonl.gz"
    assert base["describe"](projection)["sha256"] == batch["original_projection_stream_sha256"]
    projection_hits = [
        (ordinal, raw, row)
        for ordinal, (raw, row) in enumerate(base["residual_rows"](projection), 1)
        if row[:2] == target[:2] or row[2] == target[2]
    ]
    assert projection_hits == [(certificate["ancestry"]["ordinals_one_based"]["original_projection"],
                                raw_target, target)]

    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177809
    assert prior.isdisjoint(opened) and len(opened) == 33882 and target_box in opened
    assert summarize(report, excluded, opened, INPUT["remaining_tagged_rows_sha256"]) == {
        key: report[key] for key in fields}

    incoming_hash, retained_hash, endpoint_hash = sha256(), sha256(), sha256()
    seen = set()
    incoming_bytes = 0
    ordinal = None
    prefix = []
    previous_key = None
    for raw, row in base["residual_rows"](post512):
        box = tuple(row[2])
        if box not in opened:
            continue
        key = tuple(row[:2])
        assert previous_key is None or previous_key < key
        assert box not in seen and raw == base["encode"](row) and row[4] == base["PROBE"]
        previous_key = key
        seen.add(box)
        incoming_hash.update(raw)
        incoming_bytes += len(raw)
        if key == tuple(target[:2]) or box == target_box:
            assert row == target and raw == raw_target and ordinal is None
            ordinal = len(seen)
        else:
            retained_hash.update(raw)
            endpoint_hash.update(base["encode"](box))
            if len(prefix) < 3:
                prefix.append(row)
    assert seen == opened and ordinal == 33065
    assert incoming_bytes == batch["stream_bytes"]["retained"] == 4154565
    assert incoming_hash.hexdigest() == INPUT["remaining_tagged_rows_sha256"]

    moved = {target_box}
    next_opened = opened - moved
    next_excluded = {**excluded, LABEL: moved}
    all_leaves = prior | opened
    leaf_hash = base["endpoint_digest"](all_leaves)
    assert leaf_hash == previous["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened) and (prior | moved | next_opened) == all_leaves
    transfer = base["stats"](moved)
    assert transfer["coordinate_volume"] == certificate["ancestry"]["leaf_coordinate_volume"]
    final = summarize(report, next_excluded, next_opened, retained_hash.hexdigest())
    assert all(final[key] == value for key, value in OUTPUT.items())
    assert endpoint_hash.hexdigest() == final["remaining_endpoints_sha256"]
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177810, 33881)
    assert final["closed_residual"]["hull"] == report["closed_residual"]["hull"]
    assert final["full_cost_excluded"]["integer_volume"] - report["full_cost_excluded"]["integer_volume"] == transfer["integer_volume"]
    assert report["closed_residual"]["integer_volume"] - final["closed_residual"]["integer_volume"] == transfer["integer_volume"]
    prior_contacts = closed_contacts(target_box, prior)
    retained_contacts = closed_contacts(target_box, next_opened)
    assert prior_contacts == {"0": 0, "1": 3, "2": 6, "3": 0}
    assert retained_contacts == dict.fromkeys("0123", 0)

    result = {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {**report["ordered_residual_stages"], LABEL: {
            **final, "transferred": transfer, "predecessor_partition_sha256": INPUT["partition_sha256"],
            "selected_ordered_tagged_rows_sha256": ROW_SHA, "unchanged_leaf_endpoints_sha256": leaf_hash,
        }},
        "additional_certificates": {**report["additional_certificates"], "tag52768": certificate["arithmetic"]},
        "upper_covariance_tag52768": {
            **certificate["ancestry"], "tagged_row": target, "raw_tagged_line_including_lf": raw_target.decode(),
            "row_sha256": ROW_SHA, "selected_endpoints_sha256": base["endpoint_digest"](moved),
            "post_closed357_ordinal_one_based": ordinal, "retained_prefix_rows": prefix,
            "stream_bytes": {"incoming": incoming_bytes, "selected": len(raw_target),
                             "retained": incoming_bytes - len(raw_target)},
            "intersections": {"prior_compared": len(prior), "retained_compared": len(next_opened),
                              "prior_closed": prior_contacts, "retained_closed": retained_contacts},
        },
    }
    opened.remove(target_box)
    excluded[LABEL] = moved
    return result
