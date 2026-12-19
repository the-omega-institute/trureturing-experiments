"""Transfer the certified closed parent 5958 leaves on the composed partition."""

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
PARENT = 5958
BOX = (41779200000, 41881600000, 113459200000, 113664000000, 138342400000, 138444800000)
ALREADY_CLOSED = (41856000000, 41881600000, 113612800000, 113664000000, 138342400000, 138368000000)
LABEL = "R156_physical_parent5958"
EXPECTED_EXCLUDED = 177882
EXPECTED_REMAINING = 33809
PREDECESSOR = "R155_physical_tag902"
PARENT143 = "R153_fixed_rayleigh_parent143"
CERTIFICATE = "parent5958_simultaneous_covariance"
SECTION = "physical_parent5958"
PINS = {
    "r115/remaining.json": "ced9cecea98201f9133734b633678ed6e3a6c44f9b36ba700f70b871d15e06cc",
    "r116/certificate.jsonl.gz": "4882a9af9f7912b460b92357943fbd70c257473577fcce7753b6a053b686dce3",
    "projection/remaining.jsonl.gz": "a2f550a35b37fbedfdc7ca4ae316dd0cb322ba28fa99c8158f2eb3c883345fd8",
}
PARENT_LINE_SHA = "bab44e28db1469890485a0ef0557de41b74c30005028d7f40adb1936229f3627"
EXPECTATIONS_SHA = "1f59d6c2237c276e4a65161c25ed49aa6354e81bdef95874ede0d2f51ab5da77"
RESERVED = {
    "closed357": "R148_upper_covariance_closed357",
    "52768": "R148_upper_covariance_tag52768",
    "34466": "R151_lower_covariance_tag34466",
    "49179": "R146_upper_covariance_tag49179",
    "53420": "R147_upper_covariance_tag53420",
    "903": "R154_physical_tag903",
    "parent143_six": PARENT143,
    "902": PREDECESSOR,
}


def widths(a, b):
    return tuple(min(a[i+1], b[i+1]) - max(a[i], b[i]) for i in AXES)


def ancestry(bundle, base, decode_address):
    for name, digest in PINS.items():
        assert base["describe"](bundle / name)["sha256"] == digest, name
    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == GRID and tuple(parents["cells"][PARENT]) == BOX
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as stream:
        assert json.loads(next(stream)) == dict(
            grid=GRID, eta="3/1000", depth=6, source_sha256=PINS["r115/remaining.json"])
        raw_parent = next(raw for index, raw in enumerate(stream) if index == PARENT)
    assert sha256(raw_parent).hexdigest() == PARENT_LINE_SHA
    parent, markers = json.loads(raw_parent)
    assert parent == PARENT and len(markers) == 64
    assert {address for address, _, _ in markers} == {format(i, "06b") for i in range(64)}
    decoded = {tuple(decode_address(BOX, address)): (address, kind, proof)
               for address, kind, proof in markers}
    assert len(decoded) == 64
    assert all(all(BOX[i] <= box[i] < box[i+1] <= BOX[i+1] for i in AXES) for box in decoded)
    assert all(min(widths(a, b)) <= 0 for a, b in combinations(decoded, 2))
    assert sum(map(base["volume"], decoded)) == base["volume"](BOX)
    assert decoded[ALREADY_CLOSED][:2] == ("011011", "projector-support")
    moved = {box: address for box, (address, kind, proof) in decoded.items()
             if kind == "open" and proof == []}
    assert set(moved) == decoded.keys() - {ALREADY_CLOSED}
    return moved


def ordered_subtraction(base, post512, opened, table):
    incoming, selected, retained = sha256(), sha256(), sha256()
    seen, hits, prefix = set(), [], []
    last = None
    sizes = dict(incoming=0, selected=0, retained=0)
    for raw, row in base["residual_rows"](post512):
        box = tuple(row[2])
        if box not in opened:
            assert row[3] != PARENT or box not in table
            continue
        key = tuple(row[:2])
        assert raw == base["encode"](row) and row[-1] == PROBE
        assert box not in seen and (last is None or last < key)
        seen.add(box)
        last = key
        incoming.update(raw)
        sizes["incoming"] += len(raw)
        if box in table or row[3] == PARENT:
            assert row == table[box] and raw == base["encode"](table[box])
            selected.update(raw)
            sizes["selected"] += len(raw)
            hits.append(row)
        else:
            retained.update(raw)
            sizes["retained"] += len(raw)
            if len(prefix) < 3:
                prefix.append(row)
    assert seen == opened and hits == list(table.values())
    return incoming.hexdigest(), selected.hexdigest(), retained.hexdigest(), prefix, sizes


def extend(bundle, post512, report, excluded, opened, base, summarize, *, decode_address):
    """Append one predecessor-linked stage after tag903, parent143 and tag902."""
    if not __debug__:
        raise SystemExit("Enable assertions for the parent 5958 transfer.")
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    raw_expectations = (HERE / "physical-parent5958-expectations.json").read_bytes()
    assert sha256(raw_expectations).hexdigest() == EXPECTATIONS_SHA
    expectations = json.loads(raw_expectations)
    stages = report["ordered_residual_stages"]
    passes = report["by_exclusion_pass"]
    certificates = report["additional_certificates"]
    assert LABEL not in excluded and LABEL not in stages and LABEL not in passes
    assert CERTIFICATE not in certificates and SECTION not in report

    before = expectations[PREDECESSOR]
    expected = expectations[LABEL]
    ancestor = expectations[PARENT143]
    assert stages[PREDECESSOR]["predecessor_partition_sha256"] == ancestor["partition_sha256"]
    assert stages[PARENT143]["partition_sha256"] == ancestor["partition_sha256"]
    assert stages[PARENT143]["predecessor_partition_sha256"] == stages[RESERVED["903"]]["partition_sha256"]
    assert stages[PREDECESSOR]["selected_ordered_tagged_rows_sha256"] == before["selected_ordered_tagged_rows_sha256"]
    live = summarize(report, excluded, opened, report["remaining_tagged_rows_sha256"])
    assert all(value == report[key] == stages[PREDECESSOR][key] == before[key]
               for key, value in live.items())

    decoded = ancestry(bundle, base, decode_address)
    table = {tuple(entry["endpoints"]): [*entry["tag"], entry["endpoints"], PARENT, PROBE]
             for entry in expectations["rows"]}
    moved = set(table)
    assert moved == decoded.keys() and moved <= opened and len(moved) == 63
    for entry in expectations["rows"]:
        assert decoded[tuple(entry["endpoints"])] == entry["address"]

    projection = []
    for index, (raw, row) in enumerate(base["residual_rows"](bundle / "projection/remaining.jsonl.gz"), 1):
        box = tuple(row[2])
        if box in table or row[3] == PARENT:
            assert row == table[box] and raw == base["encode"](row)
            projection.append(dict(tag=row[:2], endpoints=row[2], address=decoded[box],
                                   projection_ordinal_one_based=index, raw_sha256=sha256(raw).hexdigest()))
    assert projection == expectations["rows"]
    incoming, selected, retained, prefix, sizes = ordered_subtraction(base, post512, opened, table)
    assert incoming == before["remaining_tagged_rows_sha256"]
    assert selected == expected["selected_ordered_tagged_rows_sha256"]
    assert prefix[0][:2] == before["first_survivor"] == expected["first_survivor"]

    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) and prior.isdisjoint(opened)
    gaps = {name: str(Fraction(min(-min(widths(BOX, box)) for box in excluded[label]), GRID))
            for name, label in RESERVED.items()}
    assert gaps == expectations["closed_disjoint_coordinate_gaps"]
    next_opened = opened - moved
    next_excluded = {**excluded, LABEL: moved}
    assert {box for box in prior if min(widths(BOX, box)) > 0} == {ALREADY_CLOSED}
    assert all(min(widths(BOX, box)) <= 0 for box in next_opened)
    leaf_hash = base["endpoint_digest"](prior | opened)
    assert leaf_hash == stages[PREDECESSOR]["unchanged_leaf_endpoints_sha256"] == expectations["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened) and (prior | moved | next_opened) == (prior | opened)

    transfer = base["stats"](moved)
    assert transfer == expected["transferred"]
    assert base["endpoint_digest"](moved) == expected["selected_endpoints_sha256"]
    final = summarize(report, next_excluded, next_opened, retained)
    assert all(value == expected[key] for key, value in final.items())
    assert final["full_cost_excluded"]["boxes"] == EXPECTED_EXCLUDED
    assert final["closed_residual"]["boxes"] == EXPECTED_REMAINING
    for field, sign in (("closed_residual", -1), ("full_cost_excluded", 1)):
        for unit in ("boxes", "integer_volume"):
            assert final[field][unit] == live[field][unit] + sign * transfer[unit]

    arithmetic = runpy.run_path(str(HERE / "physical-parent5958-certificate.py"))
    exact = json.loads(arithmetic["encode"](arithmetic["certificate"]()))
    result = {
        **report, **final,
        "by_exclusion_pass": {**passes, LABEL: transfer},
        "ordered_residual_stages": {**stages, LABEL: {
            **final, "transferred": transfer, "predecessor_partition_sha256": before["partition_sha256"],
            "selected_ordered_tagged_rows_sha256": selected,
            "unchanged_leaf_endpoints_sha256": leaf_hash,
        }},
        "additional_certificates": {**certificates, CERTIFICATE: exact},
        SECTION: {
            "parent": PARENT, "hull": list(BOX), "parent_line_sha256": PARENT_LINE_SHA,
            "predecessor_label": PREDECESSOR, "projection_rows": projection,
            "already_excluded_R116": {"address": "011011", "kind": "projector-support",
                                      "box": list(ALREADY_CLOSED)},
            "closed_disjoint_coordinate_gaps": gaps, "retained_prefix_rows": prefix,
            "selected_endpoints_sha256": expected["selected_endpoints_sha256"],
            "stream_bytes": sizes,
        },
    }
    opened.difference_update(moved)
    excluded[LABEL] = moved
    return result
