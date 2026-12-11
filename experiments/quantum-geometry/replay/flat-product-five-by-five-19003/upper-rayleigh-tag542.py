"""Replay the upper Rayleigh certificate and transfer the closed tag 542 leaf."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LABEL = "R137_upper_rayleigh_tag542"
PREDECESSOR = "R136_upper_covariance_parent129"
PARENT = (37785600000, 37888000000, 116736000000, 116940800000, 138342400000, 138444800000)
LEAF = (37836800000, 37862400000, 116736000000, 116787200000, 138419200000, 138444800000)
ADDRESS = "110100"
ROW_DIGEST = "fe15c8eea0b190c33164b0f216c353e8df2d76803992fa396a2efb3a6acecdae"
INPUT = {
    "partition_sha256": "a9ac87f671ab42cd15583abca8bad3676a7958bbbfd22b6f3cdfebdbc7769139",
    "excluded_endpoints_sha256": "7c5a5b6749716583f3f090c9c343cc6c6cb9432ca69e71f6775b9f86f211b125",
    "remaining_endpoints_sha256": "b55c3d72d8320b0a188ecce92c3b2956bfe734811d59c8746ffa2c6b5605b4ed",
    "remaining_tagged_rows_sha256": "6cc464bc1ec99c4c7189758ed6c2826bad120b4ec0600fe2a06c884580f35442",
}
RETAINED = "5dad6a857d74166dcdf1cf1b681e14672fc6049442495484e8e7213c665c413c"
RETAINED_ENDPOINTS = "e71b8e4a72e5bdef2ccff3c2ec5b7dbae28825c368a03b1ee49788dd439bff43"
KERNEL = runpy.run_path(str(HERE / "upper-covariance-parent129-certificate.py"))


def arithmetic():
    assert __debug__
    n, theta, tol = 64, Q(7, 20), Q(1, 2000)
    c = KERNEL["coordinates"](LEAF)
    A, B = c["A"], c["B"]
    a, b = (theta*A+B/theta)/2, (1/theta-theta)/2
    assert a == Q(2948090066219, 9395240960000) and b == Q(351, 280)
    emit, bracket = KERNEL["emit"], KERNEL["bracket"]
    worst = worst_squared = None
    bands, square_bands = sha256(), sha256()
    area = Q(0)
    for j in range(n):
        dlo, dhi = B*Q(j,n), B*Q(j+1,n)
        for k in range(n):
            flo, fhi = Q(k,n), Q(k+1,n)
            area += (dhi-dlo)*(fhi-flo)
            geo = KERNEL["geometry"](c, dhi, flo, fhi)
            V, floor = geo["V"], geo["floor"]

            critical = V/(4*b*b)
            dstar = min(dhi, max(dlo, critical))
            upper = a+V/(4*b) if dstar == critical else a-b*dstar+KERNEL["upper_sqrt"](V*dstar)
            margin = floor-upper
            assert upper >= 0 and margin > tol

            slack = floor-a-tol
            assert slack+b*dlo > 0
            dmin = min(dhi, max(dlo, (V-2*b*slack)/(2*b*b)))
            squared_margin = (slack+b*dmin)**2-V*dmin
            assert squared_margin > 0

            band = dict(indices=[j,k], D=[dlo,dhi], f=[flo,fhi], V=V, floor=floor)
            direct = dict(band, clipped_extremum=dstar, trace_cap=upper, margin=margin)
            squared = dict(band, clipped_extremum=dmin, trace_cap=None, margin=squared_margin)
            bands.update(emit(direct))
            square_bands.update(emit(squared))
            if worst is None or margin < worst["margin"]:
                worst = direct
            if worst_squared is None or squared_margin < worst_squared["margin"]:
                worst_squared = squared
    assert area == B
    assert worst["indices"] == worst_squared["indices"] == [0,63]
    assert bracket(worst["margin"]) == [610692927,610692928]
    assert bracket(worst_squared["margin"]) == [25299,25300]
    assert bands.hexdigest() == "38fc9b62fa91e1d3f1ca908b80af023f126a379d593f415cbd2c6acda99f4005"
    assert square_bands.hexdigest() == "7d9da2fef6ef7e6f41f9469d30e7fde36d144b3c06db1434ef67d31822905595"
    return json.loads(emit(dict(
        shift=KERNEL["SHIFT"], physical_upper_compression="4-s^2", theta=theta,
        rayleigh_intercept=a, rayleigh_slope=b, coordinate_enclosures=c, closed_bands=n*n,
        bands_per_axis=n, certified_trace_margin_strict_gt=tol, tick_denominator=KERNEL["SCALE"],
        minimum=worst, minimum_margin_ticks=bracket(worst["margin"]),
        exact_band_stream_sha256=bands.hexdigest(), squared_minimum=worst_squared,
        squared_minimum_margin_ticks=bracket(worst_squared["margin"]),
        squared_band_stream_sha256=square_bands.hexdigest(),
    )))


def overlaps(a, b):
    return all(max(a[i],b[i]) < min(a[i+1],b[i+1]) for i in (0,2,4))


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", KERNEL["GRID"], "open")
    assert report["partition_leaves"] == 211691 and LABEL not in excluded
    assert all(report[key] == report["ordered_residual_stages"][PREDECESSOR][key] == value
               for key, value in INPUT.items())
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177437
    assert prior.isdisjoint(opened) and len(opened) == 34254 and LEAF in opened
    assert base["endpoint_digest"](opened) == INPUT["remaining_endpoints_sha256"]
    assert base["endpoint_digest"](prior) == INPUT["excluded_endpoints_sha256"]

    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == KERNEL["GRID"] and tuple(parents["cells"][112]) == PARENT
    assert all(not overlaps(PARENT, box) for i, box in enumerate(parents["cells"]) if i != 112)
    balanced = runpy.run_path(str(HERE / "balanced.py"))
    markers, origin = balanced["parent_markers"](bundle, 112, list(PARENT), base)
    assert origin["r116_parent_line_sha256"] == "73d2736b0827a6202ee4456cdd081398618bad12f9a73c7776f2f20324ff4c3b"
    decoded = {address: balanced["decode_address"](PARENT, address) for address, _, _ in markers}
    boxes = set(decoded.values())
    assert len(boxes) == len(decoded) == len(markers) == 27 and decoded[ADDRESS] == LEAF
    assert sum(map(base["volume"], boxes)) == base["volume"](PARENT)
    assert all(not overlaps(a, b) for a, b in combinations(boxes, 2))
    live_addresses = {address for address, label, proof in markers if label == "open" and proof == []}
    assert live_addresses == {"000100", "100000", "100010", "100100", "100101", "100110", ADDRESS}
    assert sum(label == "open" for _, label, _ in markers) == len(live_addresses)
    assert opened & boxes == {LEAF}
    assert all(not overlaps(LEAF, box) for box in prior)

    target = [542, "", list(LEAF), 112, base["PROBE"]]
    incoming, retained = sha256(), sha256()
    seen = set()
    first, previous, ordinal = None, None, None
    incoming_bytes = retained_bytes = 0
    for line, row in base["residual_rows"](post512):
        tag, box = tuple(row[:2]), tuple(row[2])
        if box not in opened:
            continue
        assert line == base["encode"](row) and (previous is None or previous < tag)
        assert box not in seen
        seen.add(box)
        previous = tag
        incoming.update(line)
        incoming_bytes += len(line)
        if box == LEAF or tag == (542,""):
            assert row == target and sha256(line).hexdigest() == ROW_DIGEST and ordinal is None
            ordinal = len(seen)
        else:
            assert not overlaps(LEAF, box)
            if first is None:
                first = tag
            retained.update(line)
            retained_bytes += len(line)
    assert seen == opened and ordinal == 5 and first == (147,"")
    assert (incoming_bytes, retained_bytes) == (4200280, 4200160)
    assert incoming.hexdigest() == INPUT["remaining_tagged_rows_sha256"]
    assert retained.hexdigest() == RETAINED

    exact = arithmetic()
    selected = {LEAF}
    transfer = base["stats"](selected)
    assert transfer == {"boxes": 1, "integer_volume": 33554432000000000000000,
                        "coordinate_volume": "1/17592186044416", "root_fraction": "1/2199023255552"}
    assert base["endpoint_digest"](selected) == "521d7700d01dd4a856b0241adfb81b1a19c0ceb76384da9c22ea964a4d15f881"
    assert base["endpoint_digest"](opened-selected) == RETAINED_ENDPOINTS

    opened.remove(LEAF)
    excluded[LABEL] = selected
    final = summarize(report, excluded, opened, RETAINED)
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177438,34253)
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": ROW_DIGEST},
        },
        "additional_certificates": {**report["additional_certificates"], "tag542": exact},
        "upper_rayleigh_tag542": {
            **origin, "R116_marker_count": len(markers), "R116_open_addresses": sorted(live_addresses),
            "address": ADDRESS, "tagged_row": target, "row_sha256": ROW_DIGEST,
            "selected_endpoints_sha256": base["endpoint_digest"](selected),
            "parent129_ordinal_one_based": ordinal, "first_retained_tag": first,
            "stream_bytes": {"incoming": incoming_bytes, "selected": incoming_bytes-retained_bytes,
                             "retained": retained_bytes},
            "disjointness": {"prior_exclusion_pairs": len(prior), "retained_pairs": len(opened),
                             "positive_volume_intersections": 0},
        },
    }
