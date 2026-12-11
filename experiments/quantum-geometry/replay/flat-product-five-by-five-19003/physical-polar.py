"""Certify and transfer the fixed post-R163 canonical residual."""

from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABEL = "R164_physical_polar_closure"
SECTION = "physical_polar_closure"
CERTIFICATE = "polar_completion_trace"
PREVIOUS = "R163_physical_wide_covariance"
MARGIN = Q(1, 20)
BANDS = 8
SUMMARY_SHA = "e692a62cb3a38538e49d7c639636d9486e1054fe64e8e06e11f58f8a476369cd"
PREVIOUS_SHA = "523fd1cac33bd75e59bcc6b9246e2721e5502d7a82fb8065494564ed9e8ad298"
REGISTERED_SHA = "d6c2d6bb6fa26a843c79b7b61d834c5812de93a927db8f538546bf23fbbef810"
DEPS = {
    "physical-wide-covariance.py": "8bcffb82c39bf5894821582b95d92c366a54189fc566b9d6baf90ecc246f9884",
    "physical-four-hulls.py": "3621da0cf9cef81a6799d907d66c914f079ce1288b9ac89a515502d80f12ee41",
    "upper-covariance-parent129-certificate.py": "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31",
    "balanced.py": "826e7826a7aa639ec01e20a55b90614fba84dc38de43cdc4b61256d6e5a6758e",
}


def pin(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest, path
    return raw


def supplier(name):
    path = HERE / name
    raw = pin(path, DEPS[name])
    scope = {"__name__": "<pinned>", "__file__": str(path)}
    exec(compile(raw, str(path), "exec"), scope)
    return scope


def polar_floor(coords, geometry, lower_sqrt, upper_sqrt):
    loss_per_budget = max(1/(2*coords["rho_i"]), 1/(2*coords["rho_b"]),
                          1/(2*coords["gamma_i"]), 1/(2*coords["gamma_b"]),
                          1/geometry["mui"], 1/geometry["mub"])
    loss = geometry["R"] * loss_per_budget
    assert 0 <= loss < 1, ("polar loss", loss)
    error = loss/(1+lower_sqrt(1-loss))
    symmetric = geometry["om"] - error/2
    skew = geometry["sz"] + error/2
    assert 0 < symmetric <= 1 and skew >= 0, ("polar block", symmetric, skew)
    axis_square = (1+upper_sqrt(1-symmetric**2))/2
    ratio = axis_square*(skew/symmetric)**2
    abs_trace = (1-3*ratio)/(1+ratio)-error
    assert abs_trace > 0, ("polar trace", abs_trace)
    return coords["bt_lo"]*abs_trace-coords["delta_hi"]*geometry["sm"]


def arithmetic_suppliers():
    model = supplier("upper-covariance-parent129-certificate.py")
    model["SHIFT"] = Q(0)
    assert model["SCALE"] == 10**12
    return model, supplier("physical-wide-covariance.py")["covariance_bound"]


def certify(box, model, covariance_bound):
    coords = model["coordinates"](box)
    a_max = 1-2*coords["tl"]+coords["rh"]-Q(43, 2000)
    b_max = 2*coords["th"]-coords["rl"]-coords["hlo"]-Q(43, 2000)
    assert Q(5128, 1721) < 3 < Q(19003, 1000)-4*(4-coords["sl"]**2)
    assert a_max > b_max > 0 and b_max < min(coords["tl"], coords["rl"], Q(1, 2))
    assert 1-2*coords["th"]+coords["rl"]-Q(43, 2000) > 0
    lower, upper = model["lower_sqrt"], model["upper_sqrt"]
    minimum = old_minimum = None
    x_zero_bands = 0
    for j, k in product(range(BANDS), repeat=2):
        left, right = b_max*Q(j, BANDS), b_max*Q(j+1, BANDS)
        geo = model["geometry"](coords, right, Q(k, BANDS), Q(k+1, BANDS))
        tail = (1+(1+geo["G"])/geo["g"]**2)*right
        floor = polar_floor(coords, geo, lower, upper)
        # A_+ > B_+ makes the diagonal product decrease with D,
        # so the left endpoint bounds both factors as a product.
        cap, branch = covariance_bound(b_max-left, tail, a_max+left, geo["R"], upper, floor-MARGIN)
        gap, old_gap = floor-cap, geo["floor"]-cap
        assert gap > MARGIN, (j, k, gap)
        entry = (gap, j, k)
        minimum = entry if minimum is None else min(minimum, entry)
        old_minimum = old_gap if old_minimum is None else min(old_minimum, old_gap)
        x_zero_bands += branch == "x=0"
    gap, j, k = minimum
    return dict(margin=str(gap), worst_band=[j,k], old_floor_margin=str(old_minimum),
                x_zero_bands=x_zero_bands)


def completion_summary(reports, incoming, empty, model):
    encoded = (json.dumps(reports, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()
    margin, parent = min((Q(r["margin"]), p) for p, r in reports.items())
    worst = reports[parent]
    controls = {}
    for name, limit in (("below_target", MARGIN), ("nonpositive", Q(0))):
        failed = [r for r in reports.values() if Q(r["old_floor_margin"]) <= limit]
        controls["parents_"+name] = len(failed)
        controls["leaves_"+name] = sum(r["leaf_count"] for r in failed)
    return dict(target_margin=str(MARGIN), determinant_margin=str(MARGIN**2), total=211691,
                pre=incoming, selected=incoming, remaining=empty, prospective_excluded=211691,
                parents_considered=len(reports), certified_parents=len(reports),
                bands=BANDS**2*len(reports), x_zero_bands=sum(r["x_zero_bands"] for r in reports.values()),
                parent_report_sha256=sha256(encoded).hexdigest(), rejected={},
                minimum=dict(parent=parent, box=worst["box"], band=worst["worst_band"],
                             ticks=model["bracket"](margin)), prior_floor_control=controls)


def canonical_rows(bundle, opened, base, shared):
    parents = shared["load_parents"](bundle, base)
    assert len(parents) == 7489
    decode = supplier("balanced.py")["decode_address"]
    # Canonical parents come from the original ordered projection. The fixed
    # live residual determines which open marker addresses can transfer.
    owner = {}
    for _, row in base["residual_rows"](bundle/"projection/remaining.jsonl.gz"):
        box = tuple(row[2])
        if box in opened:
            assert box not in owner
            owner[box] = row[3]
    assert owner.keys() == opened
    hulls = {p: tuple(parents[p]) for p in sorted(set(owner.values()))}
    families = {}
    with gzip.open(bundle/"r116/certificate.jsonl.gz", "rb") as stream:
        next(stream)
        for parent, raw in enumerate(stream):
            if parent in hulls:
                _, markers = json.loads(raw)
                count = sum(kind == "open" for _, kind, _ in markers)
                families[str(parent)] = dict(hull=list(hulls[parent]), line_sha=sha256(raw).hexdigest(),
                                             open=count, support=len(markers)-count)
    decoded, _ = shared["decode_markers"](bundle, hulls, families, base, decode)
    selected = {p: {box: address for box, address in rows.items() if owner.get(box) == p}
                for p, rows in decoded.items()}
    assert sum(map(len, selected.values())) == len(opened)
    table, metadata = shared["read_projection_rows"](bundle, base, selected, whole_parents=False)
    assert table.keys() == opened
    return parents, table, metadata


def extend(bundle, post, report, excluded, opened, base, summarize):
    if not __debug__:
        raise SystemExit("Enable assertions for the R164 polar closure.")
    wide = supplier("physical-wide-covariance.py")
    assert sha256(wide["document"](report)).hexdigest() == PREVIOUS_SHA, "unexpected R163 native report"
    assert report["registered_partition_sha256"] == REGISTERED_SHA
    expected = json.loads(pin(HERE/"physical-polar-expectations.json", SUMMARY_SHA))
    stages, passes, certs = (report[k] for k in
                             ("ordered_residual_stages", "by_exclusion_pass", "additional_certificates"))
    assert LABEL not in stages and LABEL not in passes and LABEL not in excluded
    assert SECTION not in report and CERTIFICATE not in certs
    previous = stages[PREVIOUS]
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", 838860800000, 211691, "open")
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 184287 and prior.isdisjoint(opened)
    assert len(excluded[PREVIOUS]) == passes[PREVIOUS]["boxes"] == 6083
    leaf_sha = base["endpoint_digest"](prior | opened)
    assert leaf_sha == previous["unchanged_leaf_endpoints_sha256"]
    live = summarize(report, excluded, opened, report["remaining_tagged_rows_sha256"])
    assert all(value == report[k] == previous[k] for k, value in live.items())

    shared = supplier("physical-four-hulls.py")
    parents, table, metadata = canonical_rows(bundle, opened, base, shared)
    incoming, selected, remaining, first = shared["stable_split"](post, opened, table, base, parents=())
    identity = expected["pre"]
    entries = sorted((row for rows in metadata.values() for row in rows),
                     key=lambda row: row["projection_ordinal_one_based"])
    assert [tuple(row["tag"]) for row in entries] == sorted({tuple(row["tag"]) for row in entries})
    assert identity == wide["statistics"](opened, table, entries, base)
    assert incoming == selected == identity["tagged_sha256"] == live["remaining_tagged_rows_sha256"]
    assert first is None and remaining == sha256(b"").hexdigest()

    model, bound = arithmetic_suppliers()
    assert model["GRID"] == base["GRID"]
    reports = {}
    for parent, rows in metadata.items():
        try:
            result = certify(parents[parent], model, bound)
        except AssertionError as exc:
            raise AssertionError(f"R164 parent {parent} arithmetic failed: {exc}") from exc
        reports[parent] = {**result, "box":parents[parent], "leaf_count":len(rows)}
    actual = completion_summary(reports, identity, dict(count=0, first_tag=None, coordinate_volume="0",
                                                        tagged_sha256=remaining, endpoints_sha256=remaining), model)
    assert actual == expected, "polar certificate fingerprints differ"

    moved = set(table)
    transfer = base["stats"](moved)
    final = summarize(report, {**excluded, LABEL: moved}, set(), remaining)
    assert final["excluded_endpoints_sha256"] == leaf_sha
    assert final["full_cost_excluded"]["boxes"] == 211691
    assert final["full_cost_excluded"]["integer_volume"] == report["root"]["integer_volume"]
    assert final["closed_residual"]["boxes"] == 0 and final["closed_residual"]["hull"] is None
    for unit in ("boxes", "integer_volume"):
        assert transfer[unit] == live["closed_residual"][unit]
        assert final["full_cost_excluded"][unit] == live["full_cost_excluded"][unit] + transfer[unit]
    stage = {**final, "transferred":transfer, "predecessor_partition_sha256":previous["partition_sha256"],
             "selected_ordered_tagged_rows_sha256":selected, "selected_endpoints_sha256":identity["endpoints_sha256"],
             "unchanged_leaf_endpoints_sha256":leaf_sha, "first_survivor":None}
    result = {**report, **final, "global_inclusive_threshold":"closed",
              "by_exclusion_pass":{**passes, LABEL:transfer},
              "ordered_residual_stages":{**stages, LABEL:stage},
              "additional_certificates":{**certs, CERTIFICATE:{**actual, "parents":reports}},
              SECTION:dict(predecessor_label=PREVIOUS, projection_rows=metadata, selected=identity,
                           strict_determinant_upper_bound=str(-MARGIN**2))}
    opened.clear()
    excluded[LABEL] = moved
    return result
