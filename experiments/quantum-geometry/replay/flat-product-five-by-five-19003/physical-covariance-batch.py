"""Transfer the six-parent same-frame covariance exclusion after the four hulls."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENTS = (2305, 2306, 2307, 2702, 2703, 2704)
COUNTS = dict(zip(PARENTS, (22, 48, 63, 3, 22, 48)))
PREVIOUS = "R157_physical_four_hulls"
PARENT5958 = "R156_physical_parent5958"
PREVIOUS_CERTIFICATE = "four_hulls_simultaneous_covariance"
LABEL = "R160_physical_covariance_batch"
CERTIFICATE = "six_parent_simultaneous_covariance"
SECTION = "physical_covariance_batch"
MARGIN = Q(33, 10000)
EXPECTATIONS_SHA = "b9622fd7b1b98b2ea47180d8aa55e5e4aaa9668f24d42fe479b536b1b2e33e5f"


def expect():
    raw = (HERE / "physical-covariance-batch-expectations.json").read_bytes()
    assert sha256(raw).hexdigest() == EXPECTATIONS_SHA
    return json.loads(raw)


def verify_geometry(parents, hulls, selected, support, excluded, opened, base, shared, expected):
    min_width, axes = shared["min_width"], shared["AXES"]
    hull = tuple(end for i in axes for end in (
        min(box[i] for box in hulls.values()), max(box[i + 1] for box in hulls.values())))
    assert list(hull) == expected["hull"]
    assert all(min_width(a, b) <= 0 for a, b in combinations(hulls.values(), 2))
    assert sum(map(base["volume"], hulls.values())) == base["volume"](hull)
    assert tuple(i for i, box in enumerate(parents) if min_width(hull, box) > 0) == PARENTS
    # Closed tiles cover the joint hull, including all internal faces.
    prior = set().union(*excluded.values())
    inherited = set().union(*support.values())
    moved = set().union(*selected.values())
    assert len(prior) == sum(map(len, excluded.values())) and prior.isdisjoint(opened)
    assert inherited <= excluded["R116"] and moved <= opened
    assert {box for box in prior if min_width(hull, box) > 0} == inherited
    assert {box for box in opened if min_width(hull, box) > 0} == moved

    def gap(width):
        assert width < 0
        return str(Q(-width, base["GRID"]))

    blocked = (*shared["PARENTS"], 143, 5958)
    parent_gaps = {str(i): gap(min_width(hull, parents[i])) for i in blocked}
    assert parent_gaps == expected["blocked_parent_gaps"]
    transfer_gaps = {label: gap(max(min_width(hull, box) for box in excluded[label]))
                     for label in (*expected["transfer_gaps"], PREVIOUS)}
    assert {label: transfer_gaps[label] for label in expected["transfer_gaps"]} == expected["transfer_gaps"]
    return hull, prior, dict(blocked_parent_gaps=parent_gaps, transfer_gaps=transfer_gaps,
                             inherited_R116_support_count=len(inherited))


def extend(bundle, post, report, excluded, opened, base, summarize, *, decode_address):
    if not __debug__:
        raise SystemExit("Enable assertions for the R160 six-parent transfer.")
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", base["GRID"], 211691, "open")
    expected = expect()
    stages = report["ordered_residual_stages"]
    passes = report["by_exclusion_pass"]
    certs = report["additional_certificates"]
    assert LABEL not in stages and LABEL not in passes and LABEL not in excluded
    assert SECTION not in report and CERTIFICATE not in certs
    predecessor = expected["predecessor"]
    assert stages.get(PREVIOUS) == predecessor and passes.get(PREVIOUS) == predecessor["transferred"]
    assert stages[PARENT5958]["partition_sha256"] == predecessor["predecessor_partition_sha256"]
    previous_certificate = (json.dumps(certs[PREVIOUS_CERTIFICATE], sort_keys=True,
                                       indent=2, allow_nan=False) + "\n").encode()
    assert sha256(previous_certificate).hexdigest() == expected["previous_certificate_sha256"]

    live = summarize(report, excluded, opened, report["remaining_tagged_rows_sha256"])
    assert all(value == report[key] == predecessor[key] for key, value in live.items())
    assert (live["full_cost_excluded"]["boxes"], live["closed_residual"]["boxes"]) == (177998, 33693)

    shared = runpy.run_path(str(HERE / "physical-four-hulls.py"))
    parents = shared["load_parents"](bundle, base)
    hulls = {parent: tuple(parents[parent]) for parent in PARENTS}
    selected, support = shared["decode_markers"](
        bundle, hulls, expected["families"], base, decode_address)
    assert {parent: len(boxes) for parent, boxes in selected.items()} == COUNTS
    hull, prior, geometry = verify_geometry(
        parents, hulls, selected, support, excluded, opened, base, shared, expected)
    table, metadata = shared["projection_rows"](bundle, expected, base, selected)
    incoming, picked, retained, first = shared["stable_split"](
        post, opened, table, base, parents=PARENTS)
    assert incoming == predecessor["remaining_tagged_rows_sha256"]
    assert picked == expected["selected"]["tagged_sha256"]
    assert first == expected["first_survivor"] == predecessor["first_survivor"] == [562, ""]

    moved = set(table)
    next_opened = opened - moved
    leaf_hash = base["endpoint_digest"](prior | opened)
    assert leaf_hash == predecessor["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened)
    assert prior | moved | next_opened == prior | opened
    assert base["endpoint_digest"](moved) == expected["selected"]["endpoints_sha256"]

    transfer = base["stats"](moved)
    assert transfer == expected["transferred"]
    assert transfer["boxes"] == 206 and transfer["coordinate_volume"] == "103/8796093022208"
    final = summarize(report, {**excluded, LABEL: moved}, next_opened, retained)
    assert final == expected["final"]
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (178204, 33487)
    for field, sign in (("closed_residual", -1), ("full_cost_excluded", 1)):
        for unit in ("boxes", "integer_volume"):
            assert final[field][unit] == live[field][unit] + sign * transfer[unit]

    arithmetic = runpy.run_path(str(HERE / "physical-four-hulls-certificate.py"))
    kernel = HERE / "upper-covariance-parent129-certificate.py"
    exact = json.loads(arithmetic["encode"](arithmetic["arithmetic"](kernel, hull, MARGIN)))
    assert exact == expected["arithmetic"]
    stage = {
        **final, "transferred": transfer, "predecessor_partition_sha256": live["partition_sha256"],
        "selected_ordered_tagged_rows_sha256": picked,
        "selected_endpoints_sha256": expected["selected"]["endpoints_sha256"],
        "unchanged_leaf_endpoints_sha256": leaf_hash, "first_survivor": first,
    }
    result = {
        **report, **final,
        "by_exclusion_pass": {**passes, LABEL: transfer},
        "ordered_residual_stages": {**stages, LABEL: stage},
        "additional_certificates": {**certs, CERTIFICATE: exact},
        SECTION: dict(predecessor_label=PREVIOUS, hull=hull, parent_hulls=hulls,
                      geometry=geometry, projection_rows=metadata, first_survivor=first,
                      shift_tolerance=str(arithmetic["SHIFT"]),
                      lower_shift_offset=str(arithmetic["THETA"]),
                      strict_determinant_upper_bound=str(-MARGIN**2)),
    }
    opened.difference_update(moved)
    excluded[LABEL] = moved
    return result
