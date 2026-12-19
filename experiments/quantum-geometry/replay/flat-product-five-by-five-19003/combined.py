"""Compose the 512- and 83-cell exclusions on the authenticated R120 cover."""

import gzip
from hashlib import sha256
from itertools import combinations, zip_longest
import json
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE / "replay.py"))
encode, load, stats = (BASE[name] for name in ("encode", "load", "stats"))
AXES = (0, 2, 4)
LABEL_512 = "R120_reduced_probe"
LABEL_83 = "R122_largest_residual"


def overlaps(a, b):
    return all(max(a[i], b[i]) < min(a[i + 1], b[i + 1]) for i in AXES)


def remove_rows(pre, post, selected, opened, output=None):
    """Verify the ordered row subtraction and move whole partition leaves."""
    pending = {(row[0], row[1]): row for row in selected}
    assert len(pending) == len(selected)
    selected_boxes = set()
    selected_hash, remaining_hash = sha256(), sha256()
    for line, row in BASE["residual_rows"](pre):
        key = (row[0], row[1])
        if key in pending:
            assert pending.pop(key) == row
            assert row[1] == "" and row[-1] == BASE["PROBE"]
            box = tuple(row[2])
            opened.remove(box)
            selected_boxes.add(box)
            selected_hash.update(line)
            if output is not None:
                output.write(line)
        else:
            if post is not None:
                assert post.readline() == line
            remaining_hash.update(line)
    assert not pending and len(selected_boxes) == len(selected)
    assert post is None or not post.read(1)
    return selected_boxes, selected_hash.hexdigest(), remaining_hash.hexdigest()


def partition_summary(base, excluded, opened, tagged_hash):
    closed = set().union(*excluded.values())
    closed_stats, open_stats = stats(closed), stats(opened)
    assert closed.isdisjoint(opened)
    assert closed_stats["boxes"] + open_stats["boxes"] == base["partition_leaves"]
    assert closed_stats["integer_volume"] + open_stats["integer_volume"] == base["root"]["integer_volume"]
    digest = sha256()
    for label, boxes in sorted(excluded.items()):
        for box in sorted(boxes):
            digest.update(encode(["excluded", label, box]))
    for box in sorted(opened):
        digest.update(encode(["remaining", BASE["PROBE"], box]))
    return {
        "partition_sha256": digest.hexdigest(),
        "excluded_endpoints_sha256": BASE["endpoint_digest"](closed),
        "remaining_endpoints_sha256": BASE["endpoint_digest"](opened),
        "remaining_tagged_rows_sha256": tagged_hash,
        "full_cost_excluded": closed_stats,
        "closed_residual": {
            **open_stats, "family": BASE["PROBE"],
            "hull": [end for i in AXES for end in (
                min(box[i] for box in opened), max(box[i + 1] for box in opened))] if opened else None,
        },
    }


def checked_overlay(bundle, inputs, work, workers, base, excluded, opened, residual, *,
                    balanced=False, full_parents=False, principal_angle_family=False,
                    upper_frobenius_parent121=False, boundary_neighbor=False,
                    upper_frobenius_parent124=False, upper_frobenius_parent127=False,
                    upper_covariance_parent129=False, upper_rayleigh_tag542=False,
                    upper_rayleigh_tag557=False, upper_covariance_ten_cells=False,
                    upper_rayleigh_tag558=False, upper_covariance_tag49179=False,
                    upper_covariance_tag53420=False, r148_closed_batch=False,
                    upper_covariance_tag52768=False, lower_covariance_tag34466=False,
                    parent143_fixed_rayleigh=False, physical_tag903=False,
                    tag903_then_parent143=False, physical_tag902=False,
                    physical_parent5958=False, physical_four_hulls=False,
                    physical_covariance_batch=False, physical_wide_covariance=False,
                    physical_polar_closure=False):
    assert not physical_polar_closure or physical_wide_covariance
    assert not physical_wide_covariance or physical_covariance_batch
    assert not physical_covariance_batch or physical_four_hulls
    assert not physical_four_hulls or (physical_parent5958 and physical_tag902
                                      and tag903_then_parent143 and physical_tag903)
    assert not physical_parent5958 or (tag903_then_parent143 and physical_tag902)
    assert not physical_tag902 or lower_covariance_tag34466
    assert not physical_tag902 or not physical_tag903 or tag903_then_parent143
    assert not (physical_tag902 and parent143_fixed_rayleigh)
    assert not tag903_then_parent143 or physical_tag903
    assert not (physical_tag903 and parent143_fixed_rayleigh)
    assert not physical_tag903 or lower_covariance_tag34466
    assert not parent143_fixed_rayleigh or r148_closed_batch
    assert not lower_covariance_tag34466 or upper_covariance_tag52768
    assert not upper_covariance_tag52768 or r148_closed_batch
    assert not r148_closed_batch or upper_covariance_tag53420
    assert not upper_covariance_tag53420 or upper_covariance_tag49179
    assert not upper_covariance_tag49179 or upper_rayleigh_tag558
    assert not upper_rayleigh_tag558 or upper_covariance_ten_cells
    assert not upper_covariance_ten_cells or upper_rayleigh_tag557
    assert not upper_rayleigh_tag557 or upper_rayleigh_tag542
    assert not upper_rayleigh_tag542 or upper_covariance_parent129
    assert not upper_covariance_parent129 or upper_frobenius_parent127
    assert not upper_frobenius_parent127 or upper_frobenius_parent124
    assert not upper_frobenius_parent124 or (upper_frobenius_parent121 and boundary_neighbor)
    reduced = inputs / "reduced"
    directory = work / "reduced"
    directory.mkdir()
    (directory / "certificate.json.gz").symlink_to(reduced / "certificate.json.gz")
    subprocess.run([sys.executable, "-IBS", str(HERE / "overlay.py"), str(bundle),
                    str(reduced / "verify_new.py"), str(directory), str(workers)],
                   stdout=sys.stderr, check=True)

    fresh = load(directory / "verified.json")
    expected = load(reduced / "verified.json")
    post = directory / "remaining.jsonl.gz"
    original_post = reduced / "remaining.jsonl.gz"
    assert fresh.pop("remaining_sha256") == BASE["describe"](post)["sha256"]
    assert expected.pop("remaining_sha256") == BASE["describe"](original_post)["sha256"]
    assert fresh == expected
    with gzip.open(post, "rb") as a, gzip.open(original_post, "rb") as b:
        assert all(x == y for x, y in zip_longest(a, b))

    selected = [row for row, _ in BASE["certificate"](reduced / "certificate.json.gz")["rows"]]
    removed = work / "removed-512.jsonl"
    with gzip.open(post, "rb") as stream, removed.open("wb") as output:
        boxes, selected_hash, remaining_hash = remove_rows(residual, stream, selected, opened, output)
    assert len(boxes) == 512 and LABEL_512 not in excluded
    excluded[LABEL_512] = boxes
    middle = partition_summary(base, excluded, opened, remaining_hash)
    original_middle = load(reduced / "partition.json")
    assert base["partition_sha256"] == original_middle["base_partition_sha256"]
    assert selected_hash == original_middle["selected_tagged_rows_sha256"]
    assert all(original_middle[k] == v for k, v in middle.items())

    # The 83-cell checker selects from the freshly reproduced post-512 rows.
    partition_path = work / "middle.json"
    partition_path.write_bytes(encode({
        **middle, "threshold": base["threshold"], "grid": base["grid"],
        "partition_leaves": base["partition_leaves"],
    }))
    result = subprocess.run([sys.executable, "-IBS", str(HERE / "largest.py"),
                             str(bundle), str(inputs), str(residual), str(post),
                             str(removed), str(partition_path), str(workers)],
                            stdout=subprocess.PIPE, check=True)
    exact = json.loads(result.stdout)
    original_exact = load(inputs / "largest/verified.json")
    original_exact.pop("raw_exit_receipts")
    assert exact == original_exact
    geo = exact["geometry"]
    boxes, selected_83_hash, remaining_83_hash = remove_rows(post, None, geo["selected_rows"], opened)
    assert len(boxes) == 83 and LABEL_83 not in excluded
    assert all(not overlaps(a, b) for a, b in combinations(boxes, 2))
    assert max(box[1] for box in excluded[LABEL_512]) < min(box[0] for box in boxes)
    assert selected_83_hash == geo["selected_rows_sha256"]
    assert remaining_83_hash == geo["new_remaining_rows_sha256"]
    assert tuple(fresh["open_probe"]["row"][2]) in opened
    excluded[LABEL_83] = boxes
    final = partition_summary(base, excluded, opened, remaining_83_hash)
    assert final["full_cost_excluded"]["boxes"] == geo["new"]["closed_boxes"]
    for key in ("boxes", "integer_volume", "root_fraction"):
        assert final["closed_residual"][key] == geo["new"]["open_" + key]
    assert final["full_cost_excluded"]["root_fraction"] == geo["new"]["closed_root_fraction"]

    report = {
        **final, "threshold": base["threshold"], "grid": base["grid"], "root": base["root"],
        "partition_leaves": base["partition_leaves"], "global_inclusive_threshold": "open",
        "registered_partition_sha256": base["registered_partition_sha256"],
        "r120_partition_sha256": base["partition_sha256"],
        "by_exclusion_pass": {**base["by_exclusion_pass"],
                              **{label: stats(excluded[label]) for label in (LABEL_512, LABEL_83)}},
        "overlay_512": {
            "boxes": len(excluded[LABEL_512]), "selected_tagged_rows_sha256": selected_hash,
            "remaining_tagged_rows_sha256": remaining_hash, "partition_sha256": middle["partition_sha256"],
            **{key: fresh[key] for key in (
                "cost_triangles", "full_cost_covers", "minimum_margin_bracket_1e12")},
        },
        "overlay_83": {
            "boxes": len(boxes), "selected_tagged_rows_sha256": selected_83_hash,
            **{key: exact[key] for key in (
                "cost_triangles", "boost_checks", "min_boost_margin_bracket_1e12",
                "min_low_margin_bracket_1e12", "internal_r_midpoint_split_row")},
        },
    }
    if balanced or full_parents:
        extension = runpy.run_path(str(HERE / "balanced.py"))
        report = extension["extend"](bundle, post, geo["selected_rows"], report,
                                     excluded, opened, BASE, partition_summary)
        if full_parents:
            report = extension["extend_full_parents"](bundle, post, report, excluded, opened,
                                                       BASE, partition_summary)
    if principal_angle_family:
        extend = runpy.run_path(str(HERE / "principal-angle.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_frobenius_parent121:
        extend = runpy.run_path(str(HERE / "upper-frobenius.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if boundary_neighbor:
        extend = runpy.run_path(str(HERE / "boundary-neighbor.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_frobenius_parent124:
        extend = runpy.run_path(str(HERE / "upper-frobenius-parent124.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_frobenius_parent127:
        extend = runpy.run_path(str(HERE / "upper-frobenius-parent127.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_covariance_parent129:
        extend = runpy.run_path(str(HERE / "upper-covariance-parent129.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_rayleigh_tag542:
        extend = runpy.run_path(str(HERE / "upper-rayleigh-tag542.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_rayleigh_tag557:
        extend = runpy.run_path(str(HERE / "upper-rayleigh-tag557.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_covariance_ten_cells:
        extend = runpy.run_path(str(HERE / "upper-covariance-ten-cells.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_rayleigh_tag558:
        extend = runpy.run_path(str(HERE / "upper-rayleigh-tag558.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_covariance_tag49179:
        extend = runpy.run_path(str(HERE / "upper-covariance-tag49179.py"))["extend"]
        decode_address = runpy.run_path(str(HERE / "balanced.py"))["decode_address"]
        report = extend(
            bundle, post, report, excluded, opened, BASE, partition_summary,
            kernel_path=HERE / "upper-covariance-parent129-certificate.py",
            decode_address=decode_address,
        )
    if upper_covariance_tag53420:
        extend = runpy.run_path(str(HERE / "upper-covariance-tag53420.py"))["extend"]
        report = extend(
            bundle, post, report, excluded, opened, BASE, partition_summary,
            kernel_path=HERE / "upper-covariance-parent129-certificate.py",
            decode_address=decode_address,
        )
    if r148_closed_batch:
        extend = runpy.run_path(str(HERE / "upper-covariance-closed357.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if upper_covariance_tag52768:
        extend = runpy.run_path(str(HERE / "upper-covariance-tag52768.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if lower_covariance_tag34466:
        extend = runpy.run_path(str(HERE / "lower-covariance-tag34466.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    return physical_extensions(bundle, post, report, excluded, opened,
                               physical_tag903=physical_tag903,
                               parent143_fixed_rayleigh=parent143_fixed_rayleigh,
                               tag903_then_parent143=tag903_then_parent143,
                               physical_tag902=physical_tag902,
                               physical_parent5958=physical_parent5958,
                               physical_four_hulls=physical_four_hulls,
                               physical_covariance_batch=physical_covariance_batch,
                               physical_wide_covariance=physical_wide_covariance,
                               physical_polar_closure=physical_polar_closure)


def physical_extensions(bundle, post, report, excluded, opened, *,
                        physical_tag903=False, parent143_fixed_rayleigh=False,
                        tag903_then_parent143=False, physical_tag902=False,
                        physical_parent5958=False, physical_four_hulls=False,
                        physical_covariance_batch=False, physical_wide_covariance=False,
                        physical_polar_closure=False):
    """Run the selected native suffix on the live post-tag34466 cover."""
    if (physical_covariance_batch or physical_wide_covariance or physical_polar_closure) and not __debug__:
        raise SystemExit("Enable assertions for the physical covariance transfers.")
    assert not physical_polar_closure or physical_wide_covariance
    assert not physical_wide_covariance or physical_covariance_batch
    assert not physical_covariance_batch or physical_four_hulls
    assert not physical_four_hulls or (physical_parent5958 and physical_tag902
                                      and tag903_then_parent143 and physical_tag903)
    if parent143_fixed_rayleigh or tag903_then_parent143 or physical_tag902 or physical_parent5958:
        decode = runpy.run_path(str(HERE / "balanced.py"))["decode_address"]
    if physical_tag903:
        extend = runpy.run_path(str(HERE / "physical-tag903.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    if parent143_fixed_rayleigh or tag903_then_parent143:
        extend = runpy.run_path(str(HERE / "upper-rayleigh-parent143.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary,
                        decode_address=decode, after_tag903=tag903_then_parent143)
    if physical_tag902:
        extend = runpy.run_path(str(HERE / "physical-tag902.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary,
                        decode_address=decode)
    if physical_parent5958:
        extend = runpy.run_path(str(HERE / "physical-parent5958.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary,
                        decode_address=decode)
    if physical_four_hulls:
        extend = runpy.run_path(str(HERE / "physical-four-hulls.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary,
                        decode_address=decode)
    if physical_covariance_batch:
        extend = runpy.run_path(str(HERE / "physical-covariance-batch.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary,
                        decode_address=decode)
    if physical_wide_covariance:
        extend = runpy.run_path(str(HERE / "physical-wide-covariance.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary,
                        decode_address=decode)
    if physical_polar_closure:
        extend = runpy.run_path(str(HERE / "physical-polar.py"))["extend"]
        report = extend(bundle, post, report, excluded, opened, BASE, partition_summary)
    return report
