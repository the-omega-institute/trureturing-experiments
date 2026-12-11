"""R155 closed tag902 certificate and native one-leaf partition transfer."""

from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GRID, SCALE = 838860800000, 10**12
AXES = (0, 2, 4)
PROBE = "R115_open_original_probe_1"
LABEL = "R155_physical_tag902"
TAG34466 = "R151_lower_covariance_tag34466"
INPUT = {
    "partition_sha256": "c2f029985734c4360206643b07d658ca97644bb91957fdbed02fbfa871d24b6c",
    "excluded_endpoints_sha256": "aa73b8e1b07c0e7c2a8c8dd67cc7e4c535c7f3c8f1ab10ce84d9bf0b715bd1bc",
    "remaining_endpoints_sha256": "1e61c339b0affc5c5efeebb4fe4470da1d0aaa78a11f25df3b02b5de3ceab9cc",
    "remaining_tagged_rows_sha256": "32e72e4996c6ba4077e2a4e077b759c88afc796a9f4c895f42bb245e09186294",
}
AFTER_903_PARENT143 = "f5b909331d3ebb02ecd8cec225377c6bab53ffbde034bd766aaf1ae467b3acb2"
BOX = (38092800000, 38118400000, 130662400000, 130713600000, 156774400000, 156800000000)
ROW = [902, "", list(BOX), 241, PROBE]
ROW_SHA = "5226f137959b66db521ab1f90649284bd0c5b58c21436571c5476f70d7e83b8e"
PARENT_SHA = "2d6b5d45e4c8104e18441e583e9eb60620ffe335f5e5c0467c392f6d4970af5a"
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
GEOMETRY_SHA = "d03b948ab8dcd3ad0dc1df89d3651c246f46c81c945d6f879f07009cae5678fe"
BANDS_SHA = "df7e425e7644e04668a9c451066a4e7dc099807f50c45dc011bd9c8c41eeb0de"


def line(value, *, sort_keys=False):
    return (json.dumps(value, default=str, allow_nan=False, separators=(",", ":"),
                       sort_keys=sort_keys) + "\n").encode()


def rayleigh(model, box, size):
    assert size > 0
    c = model["coordinates"](box)
    h_min, k_max = c["hlo"], 2*c["th"]-c["rl"]
    ceiling = 4-c["sl"]**2
    cap = k_max-h_min-c["sl"]**2
    assert c["B"] - model["SHIFT"] == cap and 0 < cap < min(c["tl"], c["rl"], Q(1, 2))
    assert c["eps_hi"] < 2 and c["delta_hi"] >= 0
    ratio = Q(3, 8)
    beta, denom = 1-ratio**2, 1+ratio**2
    target = Q(4007, 1000)
    deficits = [cap*i/size for i in range(size+1)]
    mismatch = [Q(i, size) for i in range(size+1)]
    assert deficits[0] == mismatch[0] == 0 and deficits[-1] == cap and mismatch[-1] == 1
    assert all(a < b for endpoints in (deficits, mismatch) for a, b in zip(endpoints, endpoints[1:]))
    bands, area = [], Q(0)
    for i, j in product(range(size), repeat=2):
        low, high = deficits[i:i+2]
        f_low, f_high = mismatch[j:j+2]
        area += (high-low)*(f_high-f_low)
        geom = model["geometry"](c, high, f_low, f_high)
        for guard in ("i1", "i2", "b1", "b2", "mui", "mub", "om", "T", "g", "floor", "V"):
            assert geom[guard] > 0
        V, floor = geom["V"], geom["floor"]
        D_star = min(high, max(low, ratio**2*V/beta**2))
        radicand = V*D_star
        rad_upper = model["upper_sqrt"](radicand)
        assert rad_upper >= 0 and rad_upper**2 >= radicand
        affine = 7+h_min-beta*(3+k_max)+2*ratio*floor+beta*D_star
        lower = (affine-2*ratio*rad_upper)/denom
        delta = affine-target*denom
        band = dict(index=[i, j], deficit=[low, high], mismatch=[f_low, f_high],
                    min_D=D_star, trace_floor=floor, V=V, rad_upper=rad_upper, lower=lower,
                    affine_gap=delta, squared_slack=delta**2-4*ratio**2*radicand)
        bands.append(band)
    assert area == cap
    worst = min(bands, key=lambda band: band["lower"])
    minimum_square = min(bands, key=lambda band: band["squared_slack"])
    result = dict(hull=box, grid=GRID, intervals=[Q(n, GRID) for n in box], scale=SCALE,
                target=target, h_min=h_min, k_max=k_max, lambda1_upper=ceiling, deficit_cap=cap,
                deficit_endpoints=deficits, mismatch_endpoints=mismatch, closed_bands=len(bands),
                direction="(8v+3 sign(C)u)/sqrt(73), with sign(0)=1", worst_band=worst,
                lower_ticks=model["bracket"](worst["lower"]),
                target_surplus_ticks=model["bracket"](worst["lower"]-target),
                ceiling_surplus_ticks=model["bracket"](worst["lower"]-ceiling),
                checked_against_target=sum(band["affine_gap"] > 0 and band["squared_slack"] > 0
                                           and band["lower"] > target for band in bands),
                minimum_squared_slack=minimum_square["squared_slack"],
                minimum_squared_slack_band=minimum_square["index"],
                band_stream_sha256=sha256(b"".join(line(band, sort_keys=True) for band in bands)).hexdigest())


    return result


def certificate(kernel_path=HERE / "upper-covariance-parent129-certificate.py"):
    """Replay the independent physical exclusion and the exact R101 floor."""
    if not __debug__:
        raise SystemExit("Enable Python assertions for tag902")
    assert sha256(kernel_path.read_bytes()).hexdigest() == KERNEL_SHA
    geometry = kernel_path.with_name("upper-frobenius-parent127-proof.md")
    assert sha256(geometry.read_bytes()).hexdigest() == GEOMETRY_SHA
    model = runpy.run_path(str(kernel_path))
    assert (model["GRID"], model["SCALE"]) == (GRID, SCALE)
    exact = rayleigh(model, list(BOX), 8)
    assert exact["deficit_cap"] == Q(14877659, 131072000)
    assert exact["lambda1_upper"] == Q(16768567, 4194304) < exact["target"]
    assert exact["closed_bands"] == exact["checked_against_target"] == 64
    assert exact["worst_band"]["index"] == [0, 7]
    assert exact["lower_ticks"] == [4007439790911, 4007439790912]
    assert exact["target_surplus_ticks"] == [439790911, 439790912]
    assert exact["ceiling_surplus_ticks"] == [9501873202, 9501873203]
    assert exact["band_stream_sha256"] == BANDS_SHA
    floor = runpy.run_path(str(HERE / "r101-floor.py"))["readback"]()
    return json.loads(line({"rayleigh": exact, "r101_floor": floor}))


def intersects(a, b, *, interior):
    compare = int.__lt__ if interior else int.__le__
    return all(compare(max(a[i], b[i]), min(a[i + 1], b[i + 1])) for i in AXES)


def ancestry(bundle, base, decode_address):
    parent_file = bundle / "r115/remaining.json"
    parent_index = ROW[3]
    data = base["load"](parent_file)
    assert data["grid"] == GRID
    parent = data["cells"][parent_index]
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as stream:
        assert json.loads(next(stream)) == {
            "grid": GRID, "eta": "3/1000", "depth": 6,
            "source_sha256": base["describe"](parent_file)["sha256"],
        }
        parent_line = next(raw for i, raw in enumerate(stream) if i == parent_index)
    assert sha256(parent_line).hexdigest() == PARENT_SHA
    number, markers = json.loads(parent_line)
    assert number == parent_index and len(markers) == 32
    decoded = {tuple(decode_address(parent, address)): (address, kind, proof)
               for address, kind, proof in markers}
    assert len(decoded) == len(markers)
    assert all(all(parent[i] <= box[i] < box[i + 1] <= parent[i + 1] for i in AXES)
               for box in decoded)
    assert all(not intersects(a, b, interior=True) for a, b in combinations(decoded, 2))
    assert sum(map(base["volume"], decoded)) == base["volume"](parent)
    assert decoded[BOX] == ("000000", "open", [])
    return dict(parent_endpoints=parent, parent_address="000000",
                parent_marker_count=len(markers), parent_line_sha256=PARENT_SHA)


def contact_counts(boxes):
    counts = {str(dim): 0 for dim in range(4)}
    for other in boxes:
        if intersects(BOX, other, interior=False):
            dimension = sum(max(BOX[i], other[i]) < min(BOX[i+1], other[i+1]) for i in AXES)
            assert dimension < 3, "positive-volume overlap with tag902"
            counts[str(dimension)] += 1
    return counts


def extend(bundle, post512, report, excluded, opened, base, summarize, *,
           decode_address, kernel_path=HERE / "upper-covariance-parent129-certificate.py"):
    """Move tag902 after an authenticated tag34466 stage.

    The immediate predecessor is the last authenticated native stage. This
    permits subsequent composition with disjoint transfers on the same cover.
    """
    if not __debug__:
        raise SystemExit("Enable Python assertions for tag902")
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    stages = report["ordered_residual_stages"]
    origin = stages[TAG34466]
    assert all(origin[key] == value for key, value in INPUT.items())
    matches_predecessor = [(label, data) for label, data in stages.items()
                if data.get("partition_sha256") == report["partition_sha256"]]
    assert len(matches_predecessor) == 1
    predecessor, before = matches_predecessor[0]
    # Follow native predecessor hashes back to the original anchored stage.
    by_digest = {entry["partition_sha256"]: (label, entry) for label, entry in stages.items()
                 if "predecessor_partition_sha256" in entry and "partition_sha256" in entry}
    seen_digests = set()
    node_label, node = predecessor, before
    while node_label != TAG34466:
        digest = node["partition_sha256"]
        assert digest not in seen_digests
        seen_digests.add(digest)
        node_label, node = by_digest[node["predecessor_partition_sha256"]]
    assert LABEL not in excluded and LABEL not in stages and LABEL not in report["by_exclusion_pass"], (
        "tag902 transfer already recorded"
    )
    assert "tag902" not in report["additional_certificates"] and "physical_tag902" not in report
    assert BOX in opened, "tag902 must be a live residual leaf"
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) and prior.isdisjoint(opened), (
        "excluded and residual partition classes overlap"
    )
    prior_contacts = contact_counts(prior)
    before_summary = summarize(report, excluded, opened, report["remaining_tagged_rows_sha256"])
    assert all(report[key] == before[key] == value for key, value in before_summary.items())

    exact = certificate(kernel_path)
    origin_data = ancestry(bundle, base, decode_address)
    target = base["encode"](ROW)
    assert len(target) == 120 and sha256(target).hexdigest() == ROW_SHA
    key902 = tuple(ROW[:2])
    def matches(row):
        return tuple(row[:2]) == key902 or tuple(row[2]) == BOX

    original_hits = [(i, raw, row) for i, (raw, row) in enumerate(
        base["residual_rows"](bundle / "projection/remaining.jsonl.gz"), 1) if matches(row)]
    assert original_hits == [(875, target, ROW)]
    incoming, retained = sha256(), sha256()
    seen_boxes = set()
    last_key = None
    ordinal = byte_offset = None
    incoming_bytes = 0
    prefix = []
    for raw, row in base["residual_rows"](post512):
        box, key = tuple(row[2]), tuple(row[:2])
        if box not in opened:
            assert not matches(row)
            continue
        assert raw == base["encode"](row) and row[-1] == PROBE
        assert box not in seen_boxes and (last_key is None or last_key < key)
        seen_boxes.add(box)
        last_key = key
        incoming.update(raw)
        if matches(row):
            assert row == ROW and raw == target and ordinal is None
            ordinal, byte_offset = len(seen_boxes), incoming_bytes
        else:
            retained.update(raw)
            if len(prefix) < 3:
                prefix.append(row)
        incoming_bytes += len(raw)
    assert seen_boxes == opened and ordinal is not None
    assert incoming.hexdigest() == before_summary["remaining_tagged_rows_sha256"]
    if predecessor == TAG34466:
        assert (ordinal, byte_offset, incoming_bytes) == (289, 34560, 4154319)

    moved = {BOX}
    next_opened = opened - moved
    leaf_hash = base["endpoint_digest"](prior | opened)
    assert leaf_hash == before["unchanged_leaf_endpoints_sha256"] == origin["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened) and (prior | moved | next_opened) == prior | opened
    retained_contacts = contact_counts(next_opened)
    transfer = base["stats"](moved)
    assert transfer["coordinate_volume"] == "1/17592186044416"
    final = summarize(report, {**excluded, LABEL: moved}, next_opened, retained.hexdigest())
    for field, sign in (("closed_residual", -1), ("full_cost_excluded", 1)):
        for unit in ("boxes", "integer_volume"):
            assert final[field][unit] == before_summary[field][unit] + sign * transfer[unit]
    if predecessor == TAG34466:
        assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177812, 33879)
        assert final["remaining_tagged_rows_sha256"] == "fa703ba1230dba8fb695b4315199b045e72dd24fc6f914935520ba139454af7e"
        assert final["remaining_endpoints_sha256"] == "9b42d7e9dc47bc600959246e21a6cb56feeb9be7a28ab5e743cfc9c3a6123270"

    if before["partition_sha256"] == AFTER_903_PARENT143:
        assert predecessor == "R153_fixed_rayleigh_parent143"
        assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177819, 33872)
        assert prefix[0][:2] == [562, ""]

    result = {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {**stages, LABEL: {
            **final, "transferred": transfer, "predecessor_partition_sha256": before["partition_sha256"],
            "selected_ordered_tagged_rows_sha256": ROW_SHA, "unchanged_leaf_endpoints_sha256": leaf_hash,
        }},
        "additional_certificates": {**report["additional_certificates"], "tag902": exact},
        "physical_tag902": {
            **origin_data, "predecessor_label": predecessor, "tagged_row": ROW,
            "row_sha256": ROW_SHA, "raw_tagged_line_including_lf": target.decode(),
            "selected_endpoints_sha256": base["endpoint_digest"](moved),
            "original_projection_ordinal_one_based": 875,
            "incoming_ordinal_one_based": ordinal, "incoming_byte_offset_zero_based": byte_offset,
            "stream_bytes": {"incoming": incoming_bytes, "selected": len(target),
                             "retained": incoming_bytes - len(target)},
            "retained_prefix_rows": prefix,
            "intersections": {"prior_compared": len(prior), "retained_compared": len(next_opened),
                              "prior_closed": prior_contacts, "retained_closed": retained_contacts},
        },
    }
    opened.remove(BOX)
    excluded[LABEL] = moved
    return result


if __name__ == "__main__":
    print(json.dumps(certificate(), sort_keys=True, indent=2, allow_nan=False))
