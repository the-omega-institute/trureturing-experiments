"""Compose the two exact 19.003 overlays on the registered R117 cover."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import file_digest, sha256
from itertools import zip_longest
import gzip
import json
from math import prod
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
GRID = 838860800000
ROOT = (0, GRID // 4, 0, GRID // 2, 0, GRID)
PROBE = "R115_open_original_probe_1"
UNTOUCHED = "R115_untouched"
PROJECTION_PASS = "R118_projection"
UNTOUCHED_PASS = "R119_untouched"


def load(path):
    with path.open() as stream:
        return json.load(stream)


def certificate(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def describe(path):
    with path.open("rb") as stream:
        return {"bytes": path.stat().st_size, "sha256": file_digest(stream, "sha256").hexdigest()}


def pin(path, expected):
    assert path.is_absolute() and describe(path) == expected, path


def encode(row):
    return json.dumps(row, separators=(",", ":"), allow_nan=False).encode() + b"\n"


def volume(box):
    assert len(box) == 6 and all(type(end) is int for end in box), box
    assert all(ROOT[i] <= box[i] < box[i + 1] <= ROOT[i + 1] for i in (0, 2, 4)), box
    return prod(box[i + 1] - box[i] for i in (0, 2, 4))


def stats(boxes):
    value = sum(map(volume, boxes))
    return {
        "boxes": len(boxes),
        "integer_volume": value,
        "coordinate_volume": str(Fraction(value, GRID**3)),
        "root_fraction": str(Fraction(value, volume(ROOT))),
    }


def endpoint_digest(boxes):
    digest = sha256()
    for box in sorted(boxes):
        digest.update(encode(box))
    return digest.hexdigest()


def residual_rows(path):
    with gzip.open(path, "rb") as stream:
        for line in stream:
            yield line, json.loads(line)


def compare_overlay_outputs(name, directory, source):
    actual = load(directory / "verified.json")
    expected = load(source["verified.json"])
    # gzip bytes can depend on zlib. Each report must name its own stream.
    actual_residual = directory / "remaining.jsonl.gz"
    expected_residual = source["remaining.jsonl.gz"]
    assert actual.pop("remaining_sha256") == describe(actual_residual)["sha256"]
    assert expected.pop("remaining_sha256") == describe(expected_residual)["sha256"]
    assert actual == expected, name
    with gzip.open(actual_residual, "rb") as fresh, gzip.open(expected_residual, "rb") as original:
        for a, b in zip_longest(fresh, original):
            assert a == b, name


def check_overlays(work, sources, workers, bundle):
    for name in ("projection", "untouched"):
        directory = work / name
        directory.mkdir()
        source = sources[name]
        (directory / "certificate.json.gz").symlink_to(source["certificate.json.gz"])
        if bundle is None:
            shutil.copyfile(source["verify.py"], directory / "verify.py")
            if name == "projection":
                (directory / "model.py").symlink_to(source["model.py"])
            command = [sys.executable, "-EBs", str(directory / "verify.py"), "--workers", str(workers)]
        else:
            command = [sys.executable, "-IBS", str(HERE / "overlay.py"),
                       str(bundle), str(source["verify.py"]), str(directory), str(workers)]
        subprocess.run(command, stdout=sys.stderr, check=True)
        compare_overlay_outputs(name, directory, source)


def projection_rows(path):
    data = certificate(path)
    assert data["threshold"] == "19003/1000" and data["grid"] == GRID
    assert data["family"] == PROBE
    rows = [[index, "", box, parent, PROBE] for index, box, parent, _, _ in data["rows"]]
    assert len(rows) == 1024
    return rows


def untouched_rows(path):
    data = certificate(path)
    assert data["threshold"] == "19003/1000" and data["grid"] == GRID
    assert data["family"] == UNTOUCHED
    rows = [row for row, _ in data["rows"]]
    assert len(rows) == 796 and all(row[-1] == UNTOUCHED for row in rows)
    return rows


def compose(stream, projection, untouched, base_residual, final_residual, expected,
            finalize=None):
    projection_boxes = {tuple(row[2]) for row in projection}
    untouched_boxes = {tuple(row[2]) for row in untouched}
    assert len(projection_boxes) == len(projection) and len(untouched_boxes) == len(untouched)
    assert projection_boxes.isdisjoint(untouched_boxes)

    registered_hash = sha256()
    excluded = defaultdict(set)
    remaining = defaultdict(set)
    all_boxes = set()
    for line in stream:
        registered_hash.update(line)
        status, label, coordinates = json.loads(line)
        box = tuple(coordinates)
        volume(box)
        assert box not in all_boxes and status in ("excluded", "remaining")
        all_boxes.add(box)
        (excluded if status == "excluded" else remaining)[label].add(box)
    assert registered_hash.hexdigest() == expected["registered_partition_sha256"]
    assert len(all_boxes) == 211691
    assert set(remaining) == {PROBE, UNTOUCHED}
    assert projection_boxes <= remaining[PROBE]
    assert untouched_boxes == remaining[UNTOUCHED]
    assert not ({PROJECTION_PASS, UNTOUCHED_PASS} & excluded.keys())

    remaining[PROBE].difference_update(projection_boxes)
    expected_untouched = {(row[0], row[1]): row for row in untouched}
    assert len(expected_untouched) == len(untouched)
    projection_keys = {(row[0], row[1]) for row in projection}
    assert len(projection_keys) == len(projection) and projection_keys.isdisjoint(expected_untouched)

    seen_keys = set()
    seen_boxes = set()
    final_rows = residual_rows(final_residual)
    final_rows_hash = sha256()
    base_rows_hash = sha256()
    for line, row in residual_rows(base_residual):
        base_rows_hash.update(line)
        index, address, bounds, _, family = row
        key, box = (index, address), tuple(bounds)
        assert key not in seen_keys and box not in seen_boxes and key not in projection_keys
        assert box in remaining[family]
        seen_keys.add(key)
        seen_boxes.add(box)
        if family == UNTOUCHED:
            assert row == expected_untouched.pop(key)
        else:
            final_line, final_row = next(final_rows)
            assert row == final_row and line == final_line
            final_rows_hash.update(line)
    assert not expected_untouched and next(final_rows, None) is None
    assert seen_boxes == remaining[PROBE] | remaining[UNTOUCHED]
    assert base_rows_hash.hexdigest() == expected["r118_residual_rows_sha256"]

    def partition_digest():
        digest = sha256()
        for status, groups in (("excluded", excluded), ("remaining", remaining)):
            for label, boxes in sorted(groups.items()):
                for box in sorted(boxes):
                    digest.update(encode([status, label, box]))
        return digest.hexdigest()

    excluded[PROJECTION_PASS] = projection_boxes
    assert partition_digest() == expected["r118_partition_sha256"]
    excluded[UNTOUCHED_PASS] = untouched_boxes
    del remaining[UNTOUCHED]
    closed = set().union(*excluded.values())
    opened = remaining[PROBE]
    closed_stats, open_stats = stats(closed), stats(opened)
    assert closed.isdisjoint(opened) and closed | opened == all_boxes
    assert closed_stats["integer_volume"] + open_stats["integer_volume"] == volume(ROOT)
    assert closed_stats["boxes"] == 159438 and open_stats["boxes"] == 52253
    assert closed_stats["root_fraction"] == "1099511599035/1099511627776"
    assert open_stats["root_fraction"] == "28741/1099511627776"
    hull = [end for i in (0, 2, 4) for end in
            (min(box[i] for box in opened), max(box[i + 1] for box in opened))]
    report = {
        "threshold": "19003/1000",
        "grid": GRID,
        "root": stats([ROOT]),
        "partition_leaves": len(all_boxes),
        "registered_partition_sha256": registered_hash.hexdigest(),
        "partition_sha256": partition_digest(),
        "excluded_endpoints_sha256": endpoint_digest(closed),
        "remaining_endpoints_sha256": endpoint_digest(opened),
        "remaining_tagged_rows_sha256": final_rows_hash.hexdigest(),
        "by_exclusion_pass": {name: stats(boxes) for name, boxes in sorted(excluded.items())},
        "full_cost_excluded": closed_stats,
        "closed_residual": {"family": PROBE, "hull": hull, **open_stats},
    }

    if finalize is not None:
        return finalize(report, excluded, opened, final_residual)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", required=True, type=Path, help="absolute private scratch directory")
    parser.add_argument("--inputs", type=Path, help="absolute path to the relocated R120 inputs")
    parser.add_argument("--overlay-inputs", type=Path, help="absolute 512- and 83-cell input directory")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--balanced", action="store_true", help="add the exact R124/R125 exclusions")
    mode.add_argument("--full-parents", action="store_true", help="add R124/R125 and the exact R129 full parents")
    mode.add_argument("--principal-angle-family", action="store_true",
                      help="replay the full parents, R126–R128, row 901, and parent 1014")
    mode.add_argument("--upper-frobenius-parent121", action="store_true",
                      help="add the certified upper Frobenius compression on parent 121")
    mode.add_argument("--boundary-plus-parent121", action="store_true",
                      help="add parent 121 and the exact boundary leaf 8390")
    mode.add_argument("--boundary-plus-parent121-plus-parent124", action="store_true",
                      help="add parent 124 to the boundary and parent 121 replay")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127", action="store_true",
                      help="add certified parent 127 after the parent 124 replay")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129",
                      action="store_true", help="add certified parent 129 after the parent 127 replay")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542",
                      action="store_true", help="add the certified tag 542 leaf after parent 129")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542-plus-tag557",
                      action="store_true", help="add the certified tag 557 leaf after tag 542")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542-plus-tag557-plus-ten-cells",
                      dest="upper_covariance_ten_cells", action="store_true",
                      help="add the ten certified residual cells after tag 557")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542-plus-tag557-plus-ten-cells-plus-tag558",
                      dest="upper_rayleigh_tag558", action="store_true",
                      help="transfer the certified tag 558 leaf after the ten cells")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542-plus-tag557-plus-ten-cells-plus-tag558-plus-tag49179",
                      dest="upper_covariance_tag49179", action="store_true",
                      help="transfer closed tag 49179 after tag 558")
    mode.add_argument("--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542-plus-tag557-plus-ten-cells-plus-tag558-plus-tag49179-plus-tag53420",
                      dest="upper_covariance_tag53420", action="store_true",
                      help="transfer closed tag 53420 after tag 49179")
    mode.add_argument("--r148-closed-batch", action="store_true",
                      help="transfer the R148 closed 357-cell batch after tag 53420")
    mode.add_argument("--r148-closed-batch-plus-tag52768", action="store_true",
                      help="transfer closed tag 52768 after the R148 closed 357-cell batch")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466", action="store_true",
                      help="transfer closed tag 34466 after tag 52768")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903",
                      action="store_true", dest="physical_tag903",
                      help="exclude the whole closed tag903 cell after tag34466")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143",
                      action="store_true", dest="tag903_then_parent143",
                      help="exclude closed tag903, then the six closed parent 143 leaves")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag902",
                      action="store_true", dest="physical_tag902",
                      help="transfer closed tag902 after tag34466")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902",
                      action="store_true", dest="composed_tag902",
                      help="transfer closed tag902 after tag903 and parent143")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902-plus-parent5958",
                      action="store_true", dest="physical_parent5958",
                      help="transfer closed parent5958 after tag903, parent143 and tag902")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902-plus-parent5958-plus-four-hulls",
                      action="store_true", dest="physical_four_hulls",
                      help="transfer R157 closed parents 5957, 5961, 6335 and 6336 after parent5958")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902-plus-parent5958-plus-four-hulls-plus-six-parent-batch",
                      action="store_true", dest="physical_covariance_batch",
                      help="transfer 206 leaves of the six closed R160 parents after the four-hull stage")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902-plus-parent5958-plus-four-hulls-plus-six-parent-batch-plus-wide-covariance",
                      action="store_true", dest="physical_wide_covariance",
                      help="transfer 6083 leaves in the two closed R163 regions after the six-parent stage")
    mode.add_argument("--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902-plus-parent5958-plus-four-hulls-plus-six-parent-batch-plus-wide-covariance-plus-polar-closure",
                      action="store_true", dest="physical_polar_closure",
                      help="certify all 27404 canonical leaves remaining after R163")
    parser.add_argument("--parent143-fixed-rayleigh", action="store_true",
                        help="transfer six closed parent 143 leaves on the selected R148 batch branch")
    parser.add_argument("--workers", default=12, type=int)
    args = parser.parse_args()
    if not __debug__ or not args.scratch.is_absolute() or args.workers < 1:
        parser.error("enable assertions and supply an absolute scratch path and positive worker count")

    relocation = None
    if args.inputs is not None:
        if not args.inputs.is_absolute() or not args.inputs.is_dir():
            parser.error("--inputs must be an existing absolute bundle directory")
        relocation = load(HERE / "relocation.json")
        assert relocation["format"] == 1
        for filename, expected in relocation["files"].items():
            path = args.inputs / filename
            if not path.is_file():
                parser.error(f"Missing pinned input {filename}: {path}")
            pin(path, expected)

    wide_covariance = args.physical_wide_covariance or args.physical_polar_closure
    six_parent = args.physical_covariance_batch or wide_covariance
    four_hulls = args.physical_four_hulls or six_parent
    parent5958 = args.physical_parent5958 or four_hulls
    composed_tag902 = args.composed_tag902 or parent5958
    tag903_then_parent143 = args.tag903_then_parent143 or composed_tag902
    tag903 = args.physical_tag903 or tag903_then_parent143
    tag902 = args.physical_tag902 or composed_tag902
    if tag902 and args.parent143_fixed_rayleigh:
        parser.error("Select the explicit composed mode for tag902 with parent143.")
    if tag903 and args.parent143_fixed_rayleigh:
        parser.error("--parent143-fixed-rayleigh is for the legacy branch. "
                     "Select the explicit --r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143 mode.")
    tag34466 = args.r148_closed_batch_plus_tag52768_plus_tag34466 or tag903 or tag902
    tag52768 = args.r148_closed_batch_plus_tag52768 or tag34466
    closed_batch = args.r148_closed_batch or tag52768
    if args.parent143_fixed_rayleigh and not closed_batch:
        parser.error("--parent143-fixed-rayleigh requires a --r148-closed-batch mode")
    tag53420 = args.upper_covariance_tag53420 or closed_batch
    tag49179 = args.upper_covariance_tag49179 or tag53420
    tag558 = args.upper_rayleigh_tag558 or tag49179
    ten_cells = args.upper_covariance_ten_cells or tag558
    tag557 = args.boundary_plus_parent121_plus_parent124_plus_parent127_plus_parent129_plus_tag542_plus_tag557 or ten_cells
    tag542 = args.boundary_plus_parent121_plus_parent124_plus_parent127_plus_parent129_plus_tag542 or tag557
    parent129 = args.boundary_plus_parent121_plus_parent124_plus_parent127_plus_parent129 or tag542
    parent127 = args.boundary_plus_parent121_plus_parent124_plus_parent127 or parent129
    parent124 = args.boundary_plus_parent121_plus_parent124 or parent127
    boundary = args.boundary_plus_parent121 or parent124
    upper_frobenius = args.upper_frobenius_parent121 or boundary
    principal_angle = args.principal_angle_family or upper_frobenius
    if (args.balanced or args.full_parents or principal_angle) and args.overlay_inputs is None:
        parser.error("the selected extension requires --overlay-inputs")

    combined = None
    if args.overlay_inputs is not None:
        if relocation is None or not args.overlay_inputs.is_absolute() or not args.overlay_inputs.is_dir():
            parser.error("--overlay-inputs requires --inputs and an existing absolute directory")
        combined = runpy.run_path(str(HERE / "combined.py"))["checked_overlay"]
        for name, expected in load(HERE / "overlay-inputs.json").items():
            path = args.overlay_inputs / name
            if not path.is_file():
                parser.error(f"Missing pinned overlay input {name}: {path}")
            pin(path, expected)

    inputs = load(HERE / "pins.json")
    registered = HERE.with_name("flat-product-five-by-five-partial")
    for name, expected in inputs["registered_files"].items():
        pin(registered / name, expected)

    sources = {}
    for name, entries in inputs["original_inputs"].items():
        sources[name] = {}
        for filename, entry in entries.items():
            path = (Path(entry["path"]) if relocation is None else
                    args.inputs / relocation["overlays"][name][filename])
            pin(path, {key: entry[key] for key in ("bytes", "sha256")})
            sources[name][filename] = path

    with TemporaryDirectory(dir=args.scratch) as work:
        work = Path(work)
        check_overlays(work, sources, args.workers, args.inputs)
        command = [sys.executable, "-EBs", str(registered / "replay.py"),
                   "--workers", str(args.workers), "--boxes"]
        if relocation is not None:
            geometry_paths = work / "geometry-pins.json"
            geometry_paths.write_text(json.dumps({
                name: str(args.inputs / filename)
                for name, filename in relocation["geometry"].items()
            }))
            command.extend(("--geometry-pins", str(geometry_paths)))
        def finalize(report, excluded, opened, residual):
            return combined(args.inputs, args.overlay_inputs, work, args.workers,
                            report, excluded, opened, residual, balanced=args.balanced,
                            full_parents=args.full_parents or principal_angle,
                            principal_angle_family=principal_angle,
                            upper_frobenius_parent121=upper_frobenius,
                            boundary_neighbor=boundary, upper_frobenius_parent124=parent124,
                            upper_frobenius_parent127=parent127, upper_covariance_parent129=parent129,
                            upper_rayleigh_tag542=tag542, upper_rayleigh_tag557=tag557,
                            upper_covariance_ten_cells=ten_cells, upper_rayleigh_tag558=tag558,
                            upper_covariance_tag49179=tag49179,
                            upper_covariance_tag53420=tag53420,
                            r148_closed_batch=closed_batch,
                            upper_covariance_tag52768=tag52768,
                            lower_covariance_tag34466=tag34466,
                            parent143_fixed_rayleigh=args.parent143_fixed_rayleigh,
                            physical_tag903=tag903,
                            tag903_then_parent143=tag903_then_parent143,
                            physical_tag902=tag902,
                            physical_parent5958=parent5958,
                            physical_four_hulls=four_hulls,
                            physical_covariance_batch=six_parent,
                            physical_wide_covariance=wide_covariance,
                            physical_polar_closure=args.physical_polar_closure)

        with subprocess.Popen(command, stdout=subprocess.PIPE) as process:
            report = compose(
                process.stdout,
                projection_rows(sources["projection"]["certificate.json.gz"]),
                untouched_rows(sources["untouched"]["certificate.json.gz"]),
                work / "projection" / "remaining.jsonl.gz",
                work / "untouched" / "remaining.jsonl.gz",
                inputs["intermediate_digests"],
                finalize if combined is not None else None,
            )
            if process.wait() != 0:
                raise subprocess.CalledProcessError(process.returncode, command)
    print(json.dumps(report, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
