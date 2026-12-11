"""Exact fixed-direction whole-leaf transfer for the six R115 parent 143 rows."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
AXES = (0, 2, 4)
GRID, SCALE = 838860800000, 10**12
PROBE = "R115_open_original_probe_1"
LABEL = "R153_fixed_rayleigh_parent143"
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
PARENT = 143
HULL = [38092800000, 38169600000, 111001600000, 111052800000, 131404800000, 131481600000]
ROWS = (
    [559, '', [38092800000, 38118400000, 111001600000, 111052800000, 131404800000, 131430400000], 143, 'R115_open_original_probe_1'],
    [560, '', [38092800000, 38118400000, 111001600000, 111052800000, 131430400000, 131456000000], 143, 'R115_open_original_probe_1'],
    [561, '', [38092800000, 38118400000, 111001600000, 111052800000, 131456000000, 131481600000], 143, 'R115_open_original_probe_1'],
    [908, '', [38118400000, 38144000000, 111001600000, 111052800000, 131430400000, 131456000000], 143, 'R115_open_original_probe_1'],
    [909, '', [38118400000, 38144000000, 111001600000, 111052800000, 131456000000, 131481600000], 143, 'R115_open_original_probe_1'],
    [1180, '', [38144000000, 38169600000, 111001600000, 111052800000, 131456000000, 131481600000], 143, 'R115_open_original_probe_1'],
)
INPUTS = {
    "R148_upper_covariance_closed357": "133c446655435b164c6bfe22c7dee4df27d20607ed011e9deda3b5c506839de6",
    "R148_upper_covariance_tag52768": "123b3a26c43e0d262d629e9e56f8fdc83144c2e523b09f1f247ec2bf92e94d96",
    "R151_lower_covariance_tag34466": "c2f029985734c4360206643b07d658ca97644bb91957fdbed02fbfa871d24b6c",
}
TAG903_INPUT = {
    "R154_physical_tag903": "030e3939b2394897b39d7ffce879039485b33a55ca7a93617591d2cdb3d87ab5",
}
RESERVED = {902, 903, 34466, 52768}


def encode(value):
    return (json.dumps(value, default=str, sort_keys=True, separators=(",", ":"),
                       allow_nan=False) + "\n").encode()


def certificate(kernel_path=HERE / "upper-covariance-parent129-certificate.py"):

    assert sha256(kernel_path.read_bytes()).hexdigest() == KERNEL_SHA
    model = runpy.run_path(str(kernel_path))
    assert (model["GRID"], model["SCALE"]) == (GRID, SCALE)
    # Use physical D < k-h-c0 derived from lower compression. The
    # coordinate helper's shifted A and B never enter this calculation.
    c = model["coordinates"](HULL)
    assert 0 < c["eps_hi"] < 2
    k_hi = 2*c["th"]-c["rl"]
    hlo, hhi = c["hlo"], c["hhi"]
    c0 = Q(43, 2000)
    assert 4-c0 == Q(7957, 2000) and Q(5128, 1721) < 3
    deficit_upper = k_hi-hlo-c0
    assert 0 < deficit_upper < min(c["tl"], c["rl"], Q(1, 2))
    eta = Q(1, 200)
    target = 4+eta
    gap_floor = target-(3+k_hi)
    gap_ceiling = 7+c["Fhi"]-2*(3+hlo+c0)
    assert gap_floor > Q(89, 100) and gap_ceiling < 1
    lambda_separation = eta+c["sl"]**2
    assert lambda_separation > Q(7, 1000)

    size = 12
    ratio = Q(1, 3)
    beta = 1-ratio**2
    unit_sq = 1+ratio**2
    ledger = sha256()
    worst = None
    least_squared_slack = None
    for i, j in product(range(size), repeat=2):
        Dlo, Dhi = deficit_upper*i/size, deficit_upper*(i+1)/size
        flo, fhi = Q(j, size), Q(j+1, size)
        geo = model["geometry"](c, Dhi, flo, fhi)
        V, floor = geo["V"], geo["floor"]
        assert V > 0 and floor > 0
        Dstar = min(Dhi, max(Dlo, ratio**2*V/beta**2))
        radical_sq = V*Dstar
        root = model["upper_sqrt"](radical_sq)
        assert root**2 >= radical_sq
        linear = 7+hlo-beta*(3+k_hi)+2*ratio*floor+beta*Dstar
        energy_lower = (linear-2*ratio*root)/unit_sq
        comparison = linear-target*unit_sq
        # Independent rational comparison with the exact unrounded radical.
        assert comparison > 0
        squared_slack = comparison**2-4*ratio**2*radical_sq
        assert squared_slack > 0 and energy_lower > target
        band = dict(index=[i, j], deficit=[Dlo, Dhi], cost=[flo, fhi], V=V,
                    trace_floor=floor, minimizing_deficit=Dstar,
                    directed_radical_upper=root, energy_lower=energy_lower,
                    squared_slack=squared_slack)
        ledger.update(encode(band))
        if worst is None or energy_lower < worst["energy_lower"]:
            worst = band
        if least_squared_slack is None or squared_slack < least_squared_slack:
            least_squared_slack = squared_slack

    surplus_ticks = model["bracket"](worst["energy_lower"]-target)
    assert surplus_ticks == [211384475, 211384476]
    return dict(
        grid=GRID, integer_hull=HULL,
        coordinate_hull=[[Q(HULL[i], GRID), Q(HULL[i+1], GRID)] for i in AXES],
        k_upper=k_hi, h=[hlo, hhi], epsilon_upper=c["eps_hi"], F_upper=c["Fhi"],
        fifth_floor_uniform=3+hlo+c0, deficit_upper=deficit_upper,
        deficit_intervals=[[deficit_upper*i/size, deficit_upper*(i+1)/size]
                           for i in range(size)],
        mismatch_intervals=[[Q(j, size), Q(j+1, size)] for j in range(size)],
        rayleigh_ratio=ratio, target=target, rank_four_excess=eta,
        internal_gap_lower=gap_floor, internal_gap_upper=gap_ceiling,
        separation_above_ambient_ceiling=lambda_separation,
        minimum_squared_slack=least_squared_slack, minimum_band=worst,
        minimum_surplus_over_target_ticks=surplus_ticks, tick_scale=SCALE,
        closed_bands=size**2, band_ledger_sha256=ledger.hexdigest(),
    )


def intersects(a, b, *, interior):
    widths = [min(a[i+1], b[i+1]) - max(a[i], b[i]) for i in AXES]
    return min(widths) > 0 if interior else min(widths) >= 0


def ancestry(bundle, base, decode_address):
    parent_path = bundle / "r115/remaining.json"
    parent_file = base["load"](parent_path)
    assert parent_file["grid"] == GRID
    parent = parent_file["cells"][PARENT]
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as stream:
        assert json.loads(next(stream)) == {
            "grid": GRID, "eta": "3/1000", "depth": 6,
            "source_sha256": base["describe"](parent_path)["sha256"],
        }
        raw_parent = next(raw for index, raw in enumerate(stream) if index == PARENT)
    parent_index, markers = json.loads(raw_parent)
    assert parent_index == PARENT
    assert len({entry[0] for entry in markers}) == len(markers)
    decoded = {tuple(decode_address(parent, address)): (address, kind, proof)
               for address, kind, proof in markers}
    assert len(decoded) == len(markers)
    assert all(all(parent[i] <= box[i] < box[i+1] <= parent[i+1] for i in AXES)
               for box in decoded)
    assert all(not intersects(a, b, interior=True) for a, b in combinations(decoded, 2))
    assert sum(map(base["volume"], decoded)) == base["volume"](parent)
    evidence = []
    for row in ROWS:
        address, kind, proof = decoded[tuple(row[2])]
        assert len(address) == 6 and kind == "open" and proof == []
        evidence.append(dict(key=row[:2], address=address))
    return dict(parent_endpoints=parent, marker_count=len(markers),
                parent_line_sha256=sha256(raw_parent).hexdigest(), leaves=evidence)


def extend(bundle, post512, report, excluded, opened, base, summarize, *,
           kernel_path=HERE / "upper-covariance-parent129-certificate.py", decode_address,
           after_tag903=False):
    """Append the same six whole leaves to one authenticated predecessor."""
    if not __debug__:
        raise SystemExit("Enable assertions for the parent 143 certificate.")
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    by_stage = report["ordered_residual_stages"]
    accepted = TAG903_INPUT if after_tag903 else INPUTS
    predecessor, = [label for label, digest in accepted.items() if digest == report["partition_sha256"]]
    assert LABEL not in by_stage and LABEL not in excluded and LABEL not in report["by_exclusion_pass"]
    input_summary = summarize(report, excluded, opened, report["remaining_tagged_rows_sha256"])
    assert all(value == report[key] == by_stage[predecessor][key]
               for key, value in input_summary.items())

    arithmetic = certificate(kernel_path)
    assert arithmetic["band_ledger_sha256"] == "aefbb7df1c11c67f8326d2d024f3e1c8deb4275c7840d90af52e4edb75a3ab0e"
    origin = ancestry(bundle, base, decode_address)
    tags = {tuple(row[:2]): row for row in ROWS}
    moved = {tuple(row[2]) for row in ROWS}
    assert len(tags) == len(moved) == 6 and moved <= opened
    assert HULL == [(min if i % 2 == 0 else max)(box[i] for box in moved) for i in range(6)]
    assert all(not intersects(a, b, interior=True) for a, b in combinations(moved, 2))

    ancestry_by_key = {tuple(entry["key"]): entry for entry in origin["leaves"]}
    reserved_rows = {}
    original_hits = set()
    for ordinal, (raw, row) in enumerate(base["residual_rows"](bundle / "projection/remaining.jsonl.gz"), 1):
        key, box = tuple(row[:2]), tuple(row[2])
        if key in tags or box in moved:
            assert key not in original_hits and row == tags[key] and raw == base["encode"](row)
            original_hits.add(key)
            ancestry_by_key[key].update(projection_ordinal=ordinal, raw=raw.decode(),
                                        sha256=sha256(raw).hexdigest(), row=row)
        if row[0] in RESERVED and row[1] == "":
            assert row[0] not in reserved_rows and not intersects(HULL, box, interior=False)
            reserved_rows[row[0]] = row
    assert original_hits == set(tags) and set(reserved_rows) == RESERVED

    incoming, retained, selected = sha256(), sha256(), sha256()
    seen, seen_keys = set(), set()
    selected_keys = []
    prefix = []
    incoming_bytes = retained_bytes = 0
    last_key = None
    for raw, row in base["residual_rows"](post512):
        box = tuple(row[2])
        if box not in opened:
            continue
        key = tuple(row[:2])
        assert raw == base["encode"](row) and row[4] == PROBE
        assert box not in seen and key not in seen_keys and (last_key is None or last_key < key)
        seen.add(box)
        seen_keys.add(key)
        last_key = key
        incoming.update(raw)
        incoming_bytes += len(raw)
        if row[3] == PARENT or key in tags or box in moved:
            assert row == tags[key] and raw == ancestry_by_key[key]["raw"].encode()
            selected.update(raw)
            selected_keys.append(key)
            ancestry_by_key[key]["incoming_ordinal"] = len(seen)
        else:
            retained.update(raw)
            retained_bytes += len(raw)
            if len(prefix) < 3:
                prefix.append(row)
    assert seen == opened and selected_keys == list(tags)
    assert incoming.hexdigest() == input_summary["remaining_tagged_rows_sha256"]
    assert prefix[0][:2] == [562, ""]

    prior = set().union(*excluded.values())
    next_opened = opened - moved
    assert len(prior) == sum(map(len, excluded.values())) and prior.isdisjoint(opened)
    assert all(not intersects(a, b, interior=True) for a in moved for b in prior | next_opened)
    leaf_endpoints = base["endpoint_digest"](prior | opened)
    assert leaf_endpoints == by_stage[predecessor]["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened) and (prior | moved | next_opened) == prior | opened

    transfer = base["stats"](moved)
    assert transfer["coordinate_volume"] == "3/8796093022208"
    final = summarize(report, {**excluded, LABEL: moved}, next_opened, retained.hexdigest())
    assert final["closed_residual"]["boxes"] == input_summary["closed_residual"]["boxes"] - 6
    assert final["full_cost_excluded"]["boxes"] == input_summary["full_cost_excluded"]["boxes"] + 6
    assert input_summary["closed_residual"]["integer_volume"] - final["closed_residual"]["integer_volume"] == transfer["integer_volume"]
    assert final["full_cost_excluded"]["integer_volume"] - input_summary["full_cost_excluded"]["integer_volume"] == transfer["integer_volume"]

    result = {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {**by_stage, LABEL: {
            **final, "transferred": transfer, "predecessor_partition_sha256": accepted[predecessor],
            "selected_ordered_tagged_rows_sha256": selected.hexdigest(),
            "unchanged_leaf_endpoints_sha256": leaf_endpoints,
        }},
        "additional_certificates": {**report["additional_certificates"],
                                    "parent143_fixed_rayleigh": json.loads(encode(arithmetic))},
        "upper_rayleigh_parent143": {
            **origin, "predecessor_label": predecessor, "integer_hull": HULL,
            "selected_endpoints_sha256": base["endpoint_digest"](moved),
            "reserved_rows_with_no_closed_hull_intersection": reserved_rows,
            "retained_prefix_rows": prefix,
            "stream_bytes": {"incoming": incoming_bytes, "retained": retained_bytes,
                             "selected": incoming_bytes - retained_bytes},
        },
    }
    opened.difference_update(moved)
    excluded[LABEL] = moved
    return result
