"""Transfer the two closed R163 covariance regions after the six-parent batch."""

from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = "R160_physical_covariance_batch"
PREVIOUS_CERTIFICATE = "six_parent_simultaneous_covariance"
LABEL = "R163_physical_wide_covariance"
SECTION = "physical_wide_covariance"
CERTIFICATE = "wide_lower_covariance"
EXPECTATIONS_SHA = "af772881b2e03c3a1519bf0683846c5208bd3d45750f9e21d725bc6615030691"
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
R101_SHA = "03e3d7179e923f931d00e7c782f3785ab9bbb6a2e07648b630c17a05388cd8f5"
R101_READBACK_SHA = "51d2b68d8f874744895fed45d491fff0bc22e50ad65b9aa2ec022b5127fe618a"
FLOOR_INCREMENT = Q(43, 2000)


def pin(path, expected_sha):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == expected_sha, path
    return raw


def document(value):
    return (json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def covariance_bound(p, b, a, budget, upper_sqrt, target):
    """Maximize the shared-slack bound on the closed interval 0 <= x <= budget."""
    assert min(p, b, a, budget, target) > 0
    if b*a >= p*budget:
        u, v = p*a, b*budget
        residual = target**2 - u - v
        assert residual > 0 and residual**2 > 4*u*v
        return upper_sqrt(u) + upper_sqrt(v), "x=0"
    cap = (p+b)*(a+budget)
    assert target**2 > cap
    return upper_sqrt(cap), "interior"


def arithmetic(box, margin, model, grid):
    coords = model["coordinates"]
    c = coords(box)
    assert 0 < c["eps_hi"] < 2 and margin > 0
    sl, sh, tl, th, rl, rh = (Q(end, grid) for end in box)
    assert tuple(c[key] for key in ("sl", "sh", "tl", "th", "rl", "rh")) == (sl, sh, tl, th, rl, rh)
    hlo = Q(3, 1000) + 3*sl**2
    assert Q(5128, 1721) < 3 < Q(19003, 1000) - 4*(4-sl**2)
    # The physical lower endpoint is 3+h+43/2000 in the actual (u,v) compression.
    a_max = 1 - 2*tl + rh - FLOOR_INCREMENT
    b_max = 2*th - rl - hlo - FLOOR_INCREMENT
    assert 0 < b_max < min(tl, rl, Q(1, 2)) and 1-2*th+rl-FLOOR_INCREMENT > 0
    bands, pieces = 12, 32
    branches = Counter()
    worst = None
    for j, k in product(range(bands), repeat=2):
        d_lo, d_hi = b_max*Q(j, bands), b_max*Q(j+1, bands)
        geo = model["geometry"](c, d_hi, Q(k, bands), Q(k+1, bands))
        coeff = 1 + (1+geo["G"])/geo["g"]**2
        for l in range(pieces):
            left = d_lo + (d_hi-d_lo)*Q(l, pieces)
            right = d_lo + (d_hi-d_lo)*Q(l+1, pieces)
            upper, branch = covariance_bound(b_max-left, coeff*right, a_max+right, geo["R"],
                                             model["upper_sqrt"], geo["floor"]-margin)
            branches[branch] += 1
            entry = (geo["floor"]-upper, [j, k, l], branch)
            worst = entry if worst is None else min(worst, entry)
    assert worst[0] > margin
    assert sum(branches.values()) == bands**2*pieces
    return dict(uniform_margin=str(margin), worst_gap_ticks=model["bracket"](worst[0]),
                worst_band=worst[1], branches=dict(branches), bands=[bands, bands, pieces])


def statistics(boxes, table, entries, base):
    assert len(boxes) == len(entries)
    return dict(count=len(boxes), coordinate_volume=base["stats"](boxes)["coordinate_volume"],
                endpoints_sha256=base["endpoint_digest"](boxes), first_tag=entries[0]["tag"],
                tagged_sha256=sha256(b"".join(table[tuple(row["endpoints"])] for row in entries)).hexdigest())


def select_regions(bundle, opened, excluded, shared, base, decode_address, expectations):
    regions = expectations["regions"]
    left, right = (region["box"] for region in regions)
    axes, width = shared["AXES"], shared["min_width"]
    grid = base["GRID"]
    separation = Q(right[2]-left[3], grid)
    assert separation > 0 and str(separation) == expectations["combined"]["t_separation"]
    parents = shared["load_parents"](bundle, base)
    selected_boxes = []
    for region in regions:
        hull = region["box"]
        assert all(hull[i] < hull[i+1] for i in axes)
        hits = {box for box in opened if width(hull, box) > 0}
        assert all(all(hull[i] <= box[i] < box[i+1] <= hull[i+1] for i in axes) for box in hits)
        for parent, gap in region["earlier_hull_gaps"].items():
            assert Q(-width(hull, parents[int(parent)]), grid) == Q(gap) > 0
        for prior in (PREVIOUS, "R157_physical_four_hulls", "R156_physical_parent5958"):
            assert all(width(hull, box) < 0 for box in excluded[prior])
        selected_boxes.append(hits)

    # Decode full marker trees for all selected families and then restrict to the new boxes.
    moved = set().union(*selected_boxes)
    parent_ids = {parent for region in regions for parent, _ in region["parent_leaf_counts"]}
    hulls = {parent: tuple(parents[parent]) for parent in sorted(parent_ids)}
    families = {}
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as stream:
        next(stream)
        for parent, raw in enumerate(stream):
            if parent in hulls:
                _, markers = json.loads(raw)
                opened_count = sum(kind == "open" for _, kind, _ in markers)
                families[str(parent)] = dict(hull=list(hulls[parent]), line_sha=sha256(raw).hexdigest(),
                                             open=opened_count, support=len(markers)-opened_count)
    decoded, _ = shared["decode_markers"](bundle, hulls, families, base, decode_address)
    selected = {parent: {box: address for box, address in rows.items() if box in moved}
                for parent, rows in decoded.items()}
    assert set().union(*(set(rows) for rows in selected.values())) == moved
    table, metadata = shared["read_projection_rows"](bundle, base, selected, whole_parents=False)
    indexed = sorted(((parent, row) for parent, rows in metadata.items() for row in rows),
                     key=lambda record: record[1]["projection_ordinal_one_based"])
    tags = [row["tag"] for _, row in indexed]
    assert tags == sorted(tags) and len({tuple(tag) for tag in tags}) == len(moved)
    for region, hits in zip(regions, selected_boxes, strict=True):
        region_rows = [(parent, row) for parent, row in indexed if tuple(row["endpoints"]) in hits]
        counts = Counter(parent for parent, _ in region_rows)
        assert counts == dict(region["parent_leaf_counts"])
        assert statistics(hits, table, [row for _, row in region_rows], base) == region["picked"]
    assert statistics(moved, table, [row for _, row in indexed], base) == expectations["combined"]["selected"]
    return table, metadata


def extend(bundle, post, report, excluded, opened, base, summarize, *, decode_address):
    if not __debug__:
        raise SystemExit("Enable assertions for the R163 wide covariance transfer.")
    expectations = json.loads(pin(HERE / "physical-wide-covariance-expectations.json", EXPECTATIONS_SHA))
    stages = report["ordered_residual_stages"]
    passes = report["by_exclusion_pass"]
    certs = report["additional_certificates"]
    assert LABEL not in stages and LABEL not in passes and LABEL not in excluded
    assert SECTION not in report and CERTIFICATE not in certs
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", base["GRID"], 211691, "open")
    predecessor = expectations["predecessor"]
    assert stages[PREVIOUS] == predecessor and passes[PREVIOUS] == predecessor["transferred"]
    four_hulls = stages["R157_physical_four_hulls"]
    parent5958 = stages["R156_physical_parent5958"]
    assert predecessor["predecessor_partition_sha256"] == four_hulls["partition_sha256"]
    assert four_hulls["predecessor_partition_sha256"] == parent5958["partition_sha256"]
    assert [predecessor["transferred"]["boxes"], four_hulls["transferred"]["boxes"],
            parent5958["transferred"]["boxes"]] == [206, 116, 63]
    assert sha256(document(certs[PREVIOUS_CERTIFICATE])).hexdigest() == expectations["predecessor_certificate_sha256"]
    live = summarize(report, excluded, opened, report["remaining_tagged_rows_sha256"])
    assert all(value == report[key] == predecessor[key] for key, value in live.items())
    assert (live["full_cost_excluded"]["boxes"], live["closed_residual"]["boxes"]) == (178204, 33487)

    shared = runpy.run_path(str(HERE / "physical-four-hulls.py"))
    table, metadata = select_regions(bundle, opened, excluded, shared, base, decode_address, expectations)
    incoming, selected, retained, first = shared["stable_split"](post, opened, table, base, parents=())
    combined = expectations["combined"]
    assert incoming == predecessor["remaining_tagged_rows_sha256"]
    assert selected == combined["selected"]["tagged_sha256"]
    assert retained == combined["remaining"]["tagged_sha256"]
    assert first == combined["remaining"]["first_tag"] == predecessor["first_survivor"]
    moved = set(table)
    next_opened = opened - moved
    assert base["endpoint_digest"](next_opened) == combined["remaining"]["endpoints_sha256"]
    assert base["stats"](next_opened)["coordinate_volume"] == combined["remaining"]["coordinate_volume"]
    prior = set().union(*excluded.values())
    assert prior.isdisjoint(opened) and moved <= opened
    leaf_hash = base["endpoint_digest"](prior | opened)
    assert leaf_hash == predecessor["unchanged_leaf_endpoints_sha256"]
    assert prior | moved | next_opened == prior | opened

    transfer = base["stats"](moved)
    final = summarize(report, {**excluded, LABEL: moved}, next_opened, retained)
    assert transfer["boxes"] == combined["selected"]["count"] == 6083
    assert final["closed_residual"]["boxes"] == combined["remaining"]["count"] == 27404
    assert final["full_cost_excluded"]["boxes"] == combined["prospective_excluded"] == 184287
    for field, sign in (("closed_residual", -1), ("full_cost_excluded", 1)):
        for unit in ("boxes", "integer_volume"):
            assert final[field][unit] == live[field][unit] + sign * transfer[unit]

    r101 = HERE / "r101-floor.py"
    pin(r101, R101_SHA)
    r101_result = runpy.run_path(str(r101))["readback"]()
    assert sha256(document(r101_result)).hexdigest() == R101_READBACK_SHA
    kernel = HERE / "upper-covariance-parent129-certificate.py"
    pin(kernel, KERNEL_SHA)
    arithmetic_model = runpy.run_path(str(kernel))
    assert arithmetic_model["GRID"] == base["GRID"] and arithmetic_model["SCALE"] == 10**12
    exact, regions = [], []
    for region in expectations["regions"]:
        margin = Q(region["margin"])
        proof = arithmetic(region["box"], margin, arithmetic_model, base["GRID"])
        assert proof == {k: v for k, v in region["arithmetic"].items() if k != "region"}
        exact.append(proof)
        regions.append({k: region[k] for k in ("box", "picked", "parent_leaf_counts", "earlier_hull_gaps")}
                       | {"strict_determinant_upper_bound": str(-margin**2)})

    stage = {
        **final, "transferred": transfer, "predecessor_partition_sha256": live["partition_sha256"],
        "selected_ordered_tagged_rows_sha256": selected,
        "selected_endpoints_sha256": combined["selected"]["endpoints_sha256"],
        "unchanged_leaf_endpoints_sha256": leaf_hash, "first_survivor": first,
    }
    result = {
        **report, **final, "by_exclusion_pass": {**passes, LABEL: transfer},
        "ordered_residual_stages": {**stages, LABEL: stage},
        "additional_certificates": {**certs, CERTIFICATE: dict(
            physical_floor_increment=str(FLOOR_INCREMENT), r101_readback_sha256=R101_READBACK_SHA,
            regions=exact)},
        SECTION: dict(predecessor_label=PREVIOUS, regions=regions,
                      t_separation=combined["t_separation"], projection_rows=metadata),
    }
    opened.difference_update(moved)
    excluded[LABEL] = moved
    return result
