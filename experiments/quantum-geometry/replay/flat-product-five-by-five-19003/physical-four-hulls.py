"""Transfer the 116 certified R157 open leaves after closed parent 5958."""

from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
AXES = (0, 2, 4)
GRID = 838860800000
PROBE = "R115_open_original_probe_1"
PARENTS = (5957, 5961, 6335, 6336)
COUNTS = dict(zip(PARENTS, (45, 7, 19, 45)))
LABEL = "R157_physical_four_hulls"
PARENT5958 = "R156_physical_parent5958"
TAG902 = "R155_physical_tag902"
CERTIFICATE = "four_hulls_simultaneous_covariance"
SECTION = "physical_four_hulls"
EXPECTATIONS_SHA = "b785881dd7a157903c17eb2191cf3e65403168cea389db30a61bbd6303d0fbae"
SOURCE_PINS = {
    "r115/remaining.json": "ced9cecea98201f9133734b633678ed6e3a6c44f9b36ba700f70b871d15e06cc",
    "r116/certificate.jsonl.gz": "4882a9af9f7912b460b92357943fbd70c257473577fcce7753b6a053b686dce3",
    "projection/remaining.jsonl.gz": "a2f550a35b37fbedfdc7ca4ae316dd0cb322ba28fa99c8158f2eb3c883345fd8",
}
RESERVED = {
    "closed357": "R148_upper_covariance_closed357",
    "52768": "R148_upper_covariance_tag52768",
    "34466": "R151_lower_covariance_tag34466",
    "49179": "R146_upper_covariance_tag49179",
    "53420": "R147_upper_covariance_tag53420",
    "903": "R154_physical_tag903",
    "parent143": "R153_fixed_rayleigh_parent143",
    "902": TAG902,
}


def min_width(a, b):
    return min(min(a[i + 1], b[i + 1]) - max(a[i], b[i]) for i in AXES)


def covers_tree(addresses, prefix=""):
    if prefix in addresses:
        return not any(a != prefix and a.startswith(prefix) for a in addresses)
    return any(a.startswith(prefix) for a in addresses) and all(
        covers_tree(addresses, prefix + bit) for bit in "01")


def expect():
    raw = (HERE / "physical-four-hulls-expectations.json").read_bytes()
    assert sha256(raw).hexdigest() == EXPECTATIONS_SHA
    return json.loads(raw)


def load_parents(bundle, base):
    for name, digest in SOURCE_PINS.items():
        assert base["describe"](bundle / name)["sha256"] == digest, name
    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == GRID
    return parents["cells"]


def decode_families(bundle, expected, base, decode_address):
    parents = load_parents(bundle, base)
    hulls = {parent: tuple(parents[parent]) for parent in PARENTS}
    parent5958_hull = tuple(parents[5958])
    assert all(min_width(a, b) <= 0 for a, b in combinations(hulls.values(), 2))
    assert all(min_width(box, parent5958_hull) == 0 for box in hulls.values())
    left, right = hulls[5957], hulls[6335]
    assert left[1] == right[0] and left[2:] == right[2:]
    joint = (left[0], right[1], *left[2:])
    assert list(joint) == expected["joint_hull"]
    assert base["volume"](joint) == base["volume"](left) + base["volume"](right)

    selected, support = decode_markers(bundle, hulls, expected["families"], base, decode_address)
    assert {parent: len(boxes) for parent, boxes in selected.items()} == COUNTS
    return hulls, joint, selected, support


def decode_markers(bundle, hulls, families, base, decode_address):
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as stream:
        assert json.loads(next(stream)) == dict(
            grid=GRID, eta="3/1000", depth=6, source_sha256=SOURCE_PINS["r115/remaining.json"])
        records = {i: raw for i, raw in enumerate(stream) if i in hulls}
    assert records.keys() == hulls.keys()

    selected, support = {}, {}
    for parent, hull in hulls.items():
        family = families[str(parent)]
        assert list(hull) == family["hull"]
        assert sha256(records[parent]).hexdigest() == family["line_sha"]
        index, markers = json.loads(records[parent])
        addresses = {address for address, _, _ in markers}
        assert index == parent and len(addresses) == len(markers)
        assert all(len(a) <= 6 and set(a) <= {"0", "1"} for a in addresses)
        assert covers_tree(addresses)
        decoded = {tuple(decode_address(hull, address)): (address, kind, proof)
                   for address, kind, proof in markers}
        assert len(decoded) == len(markers)
        assert all(all(hull[i] <= box[i] < box[i + 1] <= hull[i + 1] for i in AXES)
                   for box in decoded)
        assert all(min_width(a, b) <= 0 for a, b in combinations(decoded, 2))
        assert sum(map(base["volume"], decoded)) == base["volume"](hull)
        selected[parent], support[parent] = {}, set()
        for box, (address, kind, proof) in decoded.items():
            if kind == "open":
                assert proof == []
                selected[parent][box] = address
            else:
                assert kind == "projector-support" and len(proof) == 2
                support[parent].add(box)
        assert len(selected[parent]) == family["open"]
        assert len(support[parent]) == family["support"]
    return selected, support


def read_projection_rows(bundle, base, selected, *, whole_parents):
    owner = {box: parent for parent, boxes in selected.items() for box in boxes}
    assert len(owner) == sum(map(len, selected.values()))
    table, metadata = {}, {parent: [] for parent in selected}
    source = bundle / "projection/remaining.jsonl.gz"
    for index, (raw, row) in enumerate(base["residual_rows"](source), 1):
        box, parent = tuple(row[2]), row[3]
        if box not in owner and (not whole_parents or parent not in selected):
            continue
        assert owner[box] == parent and box not in table
        assert raw == base["encode"](row) and row[-1] == PROBE
        table[box] = raw
        metadata[parent].append(dict(tag=row[:2], endpoints=row[2],
                                     address=selected[parent][box],
                                     projection_ordinal_one_based=index,
                                     raw_sha256=sha256(raw).hexdigest()))
    assert table.keys() == owner.keys()
    return table, metadata


def projection_rows(bundle, expected, base, selected):
    table, metadata = read_projection_rows(bundle, base, selected, whole_parents=True)
    for parent in selected:
        family = expected["families"][str(parent)]
        entries = metadata[parent]
        boxes = selected[parent]
        assert [r["tag"] for r in entries] == sorted(r["tag"] for r in entries)
        document = json.dumps(entries, sort_keys=True, separators=(",", ":")) + "\n"
        assert sha256(document.encode()).hexdigest() == family["projection_metadata_sha256"]
        assert family["stats"] == {
            "count": len(boxes), "first_tag": entries[0]["tag"],
            "coordinate_volume": base["stats"](boxes)["coordinate_volume"],
            "endpoints_sha256": base["endpoint_digest"](boxes),
            "tagged_sha256": sha256(b"".join(table[tuple(row["endpoints"])] for row in entries)).hexdigest(),
        }
    return table, metadata


def stable_split(post, opened, table, base, *, parents=PARENTS):
    incoming, selected, retained = sha256(), sha256(), sha256()
    seen, hits = set(), set()
    last, first = None, None
    for raw, row in base["residual_rows"](post):
        box = tuple(row[2])
        if box not in opened:
            continue
        tag = tuple(row[:2])
        assert box not in seen and (last is None or last < tag)
        assert raw == base["encode"](row) and row[-1] == PROBE
        last = tag
        seen.add(box)
        incoming.update(raw)
        if box in table or row[3] in parents:
            assert raw == table[box]
            hits.add(box)
            selected.update(raw)
        else:
            if first is None:
                first = row[:2]
            retained.update(raw)
    assert seen == opened and hits == table.keys()
    return incoming.hexdigest(), selected.hexdigest(), retained.hexdigest(), first


def verify_geometry(hulls, selected, support, excluded, opened, expected):
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) and prior.isdisjoint(opened)
    report = {}
    for parent, hull in hulls.items():
        inherited = support[parent]
        moved = selected[parent].keys()
        assert inherited <= excluded["R116"] and moved <= opened
        # Contacts on a closed face are allowed. Positive-volume intersections
        # with the old classes must be precisely the original R116 supports.
        assert {box for box in prior if min_width(hull, box) > 0} == inherited
        assert {box for box in opened if min_width(hull, box) > 0} == moved
        gaps = {name: str(Fraction(min(-min_width(hull, box) for box in excluded[label]), GRID))
                for name, label in RESERVED.items()}
        assert gaps == expected["families"][str(parent)]["prior_gaps"]
        assert all(Fraction(gap) > 0 for gap in gaps.values())
        predecessor_width = max(min_width(hull, box) for box in excluded[PARENT5958])
        assert predecessor_width <= 0
        report[str(parent)] = dict(reserved_closed_coordinate_gaps=gaps,
                                   parent5958_intersection="boundary" if predecessor_width == 0 else "empty",
                                   inherited_R116_support_count=len(inherited))
    return prior, report


def extend(bundle, post, report, excluded, opened, base, summarize, *, decode_address):
    if not __debug__:
        raise SystemExit("Enable assertions for the four-hull transfer.")
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    expected = expect()
    stages = report["ordered_residual_stages"]
    passes = report["by_exclusion_pass"]
    certs = report["additional_certificates"]
    assert LABEL not in stages and LABEL not in passes and LABEL not in excluded
    assert SECTION not in report and CERTIFICATE not in certs
    predecessor = expected["predecessor"]
    assert stages[PARENT5958] == predecessor
    assert stages[TAG902]["partition_sha256"] == predecessor["predecessor_partition_sha256"]
    live = summarize(report, excluded, opened, report["remaining_tagged_rows_sha256"])
    assert all(value == report[key] == predecessor[key] for key, value in live.items())
    assert (live["full_cost_excluded"]["boxes"], live["closed_residual"]["boxes"]) == (177882, 33809)

    hulls, joint, selected, supports = decode_families(bundle, expected, base, decode_address)
    table, metadata = projection_rows(bundle, expected, base, selected)
    prior, geometry = verify_geometry(hulls, selected, supports, excluded, opened, expected)
    incoming, picked, retained, first = stable_split(post, opened, table, base)
    assert incoming == predecessor["remaining_tagged_rows_sha256"]
    assert picked == expected["selected_tagged_sha256"]
    assert first == expected["first_survivor"] == report["physical_parent5958"]["retained_prefix_rows"][0][:2] == [562, ""]
    moved = set(table)
    next_opened = opened - moved
    leaf_hash = base["endpoint_digest"](prior | opened)
    assert leaf_hash == predecessor["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened)
    assert (prior | moved | next_opened) == (prior | opened)
    assert base["endpoint_digest"](moved) == expected["selected_endpoints_sha256"]

    transfer = base["stats"](moved)
    final = summarize(report, {**excluded, LABEL: moved}, next_opened, retained)
    assert transfer == expected["transferred"]
    assert transfer["coordinate_volume"] == "29/4398046511104"
    assert final == expected["final"]
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177998, 33693)
    for field, sign in (("closed_residual", -1), ("full_cost_excluded", 1)):
        for unit in ("boxes", "integer_volume"):
            assert final[field][unit] == live[field][unit] + sign * transfer[unit]

    arithmetic = runpy.run_path(str(HERE / "physical-four-hulls-certificate.py"))
    exact = arithmetic["certificate"](hulls, joint)
    assert exact == expected["certificates"]
    stage = {
        **final, "transferred": transfer, "predecessor_partition_sha256": live["partition_sha256"],
        "selected_ordered_tagged_rows_sha256": picked, "selected_endpoints_sha256": expected["selected_endpoints_sha256"],
        "unchanged_leaf_endpoints_sha256": leaf_hash, "first_survivor": first,
    }
    result = {
        **report, **final,
        "by_exclusion_pass": {**passes, LABEL: transfer},
        "ordered_residual_stages": {**stages, LABEL: stage},
        "additional_certificates": {**certs, CERTIFICATE: exact},
        SECTION: dict(predecessor_label=PARENT5958, first_survivor=first,
                      hulls=hulls, joint_hull_5957_6335=joint, geometry=geometry,
                      projection_rows=metadata, exact_share=dict(
                          parents=[5957, 6335], certificate="joint_5957_6335",
                          includes_shared_face=True)),
    }
    opened.difference_update(moved)
    excluded[LABEL] = moved
    return result
