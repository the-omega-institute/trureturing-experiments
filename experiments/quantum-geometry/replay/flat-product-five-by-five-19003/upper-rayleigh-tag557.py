"""Replay the upper Rayleigh certificate and transfer the closed tag 557 leaf."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LABEL = "R139_upper_rayleigh_tag557"
PREDECESSOR = "R137_upper_rayleigh_tag542"
PARENT = (37888000000, 37990400000, 119603200000, 119808000000, 142028800000, 142131200000)
LEAF = (37888000000, 37913600000, 119603200000, 119654400000, 142105600000, 142131200000)
ADDRESS = "100100"
ROW_DIGEST = "6b765d9b24b8f3e61f59a810ecb408b0e6804999edd20b7ef0bd5a823dcaded2"
INPUT = {'partition_sha256': '0b26f62f733884508516afdc605234ca790f648eb48e9db39ba20fc95db31dd4',
 'excluded_endpoints_sha256': 'c368beb29087bff92f8a986f9f8776f83b76ea4f7c5dc0144eb41499b29f6c1f',
 'remaining_endpoints_sha256': 'e71b8e4a72e5bdef2ccff3c2ec5b7dbae28825c368a03b1ee49788dd439bff43',
 'remaining_tagged_rows_sha256': '5dad6a857d74166dcdf1cf1b681e14672fc6049442495484e8e7213c665c413c'}
RETAINED = "3de4f83703d715f4962b22f8fbb47ee13f0ed8e14fa5177389dfcc87d9d6577f"
RETAINED_ENDPOINTS = "8aad98c833ea73b47a614c7712ca888afdd2901aac2494468b0eff227865d360"
KERNEL = runpy.run_path(str(HERE / "upper-covariance-parent129-certificate.py"))
GRID, SCALE, N = KERNEL["GRID"], KERNEL["SCALE"], 64
SHIFT, THETA, TOL = KERNEL["SHIFT"], Q(7, 20), Q(1, 1000)
emit, bracket, upper_sqrt, geometry = (KERNEL[name] for name in
    ("emit", "bracket", "upper_sqrt", "geometry"))


def verify(mode):
    assert __debug__
    assert mode in ('rayleigh', 'quadratic')
    limits = KERNEL["coordinates"](LEAF)
    A, B = limits['A'], limits['B']
    intercept = (THETA*A + B/THETA)/2
    slope = (1/THETA - THETA)/2
    assert intercept == Q(186033695459, 587202560000) and slope == Q(351, 280)
    d_edges = [B*Q(i, N) for i in range(N+1)]
    f_edges = [Q(i, N) for i in range(N+1)]
    assert d_edges[0] == f_edges[0] == 0 and d_edges[-1] == B and f_edges[-1] == 1
    assert all(a < b for edges in (d_edges, f_edges) for a, b in zip(edges, edges[1:]))
    covered_area = Q(0)
    band_digest = sha256()
    minimum = None
    guard_minima = {}
    for j in range(N):
        Dlo, Dhi = d_edges[j:j+2]
        for k in range(N):
            flo, fhi = f_edges[k:k+2]
            covered_area += (Dhi-Dlo)*(fhi-flo)
            geo = geometry(limits, Dhi, flo, fhi)
            floor, V = geo['floor'], geo['V']
            for name in ('i1','i2','b1','b2','mui','mub','T','g','floor'):
                guard_minima[name] = min(geo[name], guard_minima.get(name, geo[name]))
            if mode == 'rayleigh':
                critical = V/(4*slope*slope)
                Dstar = min(Dhi, max(Dlo, critical))
                cap = (intercept + V/(4*slope) if Dstar == critical else
                       intercept - slope*Dstar + upper_sqrt(V*Dstar))
                margin = floor - cap
                assert margin > TOL, (j, k, bracket(margin))
            else:
                slack = floor - intercept - TOL
                assert slack + slope*Dlo > 0
                stationary = (V - 2*slope*slack)/(2*slope*slope)
                Dstar = min(Dhi, max(Dlo, stationary))
                cap = None
                margin = (slack + slope*Dstar)**2 - V*Dstar
                assert margin > 0, (j, k, bracket(margin))
            record = dict(band=[j,k], D=[Dlo,Dhi], f=[flo,fhi], floor=floor, V=V,
                          extremizer=Dstar, trace_cap=cap, margin=margin)
            band_digest.update(emit(record))
            if minimum is None or margin < minimum['margin']:
                minimum = record
    assert covered_area == B and minimum is not None
    assert minimum["band"] == [0, 63]
    if mode == "rayleigh":
        assert bracket(minimum["margin"]) == [1262432861, 1262432862]
        assert band_digest.hexdigest() == "bb7acc611cf8976ad55dd8e929b6beed502bd1674e216ba9728f55f4ff54912d"
    else:
        assert bracket(minimum["margin"]) == [95467, 95468]
        assert band_digest.hexdigest() == "8f9050888d0c8fba3f130d0063081c5ea471fb8f5db9f19d91f9bce4dca1cd25"
    return dict(mode=mode, endpoint_grid=GRID, endpoints=LEAF, shift=SHIFT, theta=THETA,
                threshold_trace_margin_strict_gt=TOL, bands_per_axis=N, closed_bands=N*N,
                coordinate_enclosures=limits, rayleigh_intercept=intercept, rayleigh_slope=slope,
                guard_minimum_ticks={k:bracket(v) for k,v in guard_minima.items()},
                minimum=minimum, minimum_ticks=bracket(minimum['margin']), tick_denominator=SCALE,
                exact_band_stream_sha256=band_digest.hexdigest())


def arithmetic():
    return {mode: json.loads(emit(verify(mode))) for mode in ("rayleigh", "quadratic")}


def overlaps(a, b):
    return all(max(a[i],b[i]) < min(a[i+1],b[i+1]) for i in (0,2,4))


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", KERNEL["GRID"], "open")
    assert report["partition_leaves"] == 211691 and LABEL not in excluded
    assert all(report[key] == report["ordered_residual_stages"][PREDECESSOR][key] == value
               for key, value in INPUT.items())
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177438
    assert prior.isdisjoint(opened) and len(opened) == 34253 and LEAF in opened
    assert base["endpoint_digest"](opened) == INPUT["remaining_endpoints_sha256"]
    assert base["endpoint_digest"](prior) == INPUT["excluded_endpoints_sha256"]

    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == KERNEL["GRID"] and tuple(parents["cells"][135]) == PARENT
    assert all(not overlaps(PARENT, box) for i, box in enumerate(parents["cells"]) if i != 135)
    balanced = runpy.run_path(str(HERE / "balanced.py"))
    markers, origin = balanced["parent_markers"](bundle, 135, list(PARENT), base)
    assert origin["r116_parent_line_sha256"] == "c4ae74090177d0463efb41637df8daf0c91fd7a904c41bfc7363ffd004b29ed2"
    decoded = {address: balanced["decode_address"](PARENT, address) for address, _, _ in markers}
    boxes = set(decoded.values())
    assert len(boxes) == len(decoded) == len(markers) == 10 and decoded[ADDRESS] == LEAF
    assert sum(map(base["volume"], boxes)) == base["volume"](PARENT)
    assert all(not overlaps(a, b) for a, b in combinations(boxes, 2))
    live_addresses = {address for address, label, proof in markers if label == "open" and proof == []}
    assert live_addresses == {ADDRESS}
    assert sum(label == "open" for _, label, _ in markers) == len(live_addresses)
    assert opened & boxes == {LEAF}
    assert boxes - {LEAF} <= prior
    assert all(not overlaps(LEAF, box) for box in prior)

    def contact_counts(leaves):
        contacts = {dimension: 0 for dimension in range(3)}
        for box in leaves:
            widths = [min(LEAF[i+1], box[i+1])-max(LEAF[i], box[i]) for i in (0,2,4)]
            if min(widths) >= 0:
                dimension = sum(width > 0 for width in widths)
                assert dimension < 3
                contacts[dimension] += 1
        return contacts

    prior_contacts = contact_counts(prior)
    retained_contacts = contact_counts(opened - {LEAF})
    assert retained_contacts == {0: 0, 1: 1, 2: 1}

    target = [557, "", list(LEAF), 135, base["PROBE"]]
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
        if box == LEAF or tag == (557,""):
            assert row == target and sha256(line).hexdigest() == ROW_DIGEST and ordinal is None
            ordinal = len(seen)
        else:
            assert not overlaps(LEAF, box)
            if first is None:
                first = tag
            retained.update(line)
            retained_bytes += len(line)
    assert seen == opened and ordinal == 10 and first == (147,"")
    assert (incoming_bytes, retained_bytes) == (4200160, 4200040)
    assert incoming.hexdigest() == INPUT["remaining_tagged_rows_sha256"]
    assert retained.hexdigest() == RETAINED

    exact = arithmetic()
    selected = {LEAF}
    transfer = base["stats"](selected)
    assert transfer == {"boxes": 1, "integer_volume": 33554432000000000000000,
                        "coordinate_volume": "1/17592186044416", "root_fraction": "1/2199023255552"}
    assert base["endpoint_digest"](selected) == "3dc44335689404f243a0f31a504b88e354edaaace0d5731b32637dcad6a6b36b"
    assert base["endpoint_digest"](opened-selected) == RETAINED_ENDPOINTS

    opened.remove(LEAF)
    excluded[LABEL] = selected
    final = summarize(report, excluded, opened, RETAINED)
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177439,34252)
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": ROW_DIGEST},
        },
        "additional_certificates": {**report["additional_certificates"], "tag557": exact},
        "upper_rayleigh_tag557": {
            **origin, "R116_marker_count": len(markers), "R116_open_addresses": sorted(live_addresses),
            "address": ADDRESS, "tagged_row": target, "row_sha256": ROW_DIGEST,
            "selected_endpoints_sha256": base["endpoint_digest"](selected),
            "tag542_ordinal_one_based": ordinal, "first_retained_tag": first,
            "stream_bytes": {"incoming": incoming_bytes, "selected": incoming_bytes-retained_bytes,
                             "retained": retained_bytes},
            "disjointness": {"prior_exclusion_pairs": len(prior), "retained_pairs": len(opened),
                             "positive_volume_intersections": 0,
                             "prior_closed_contacts_by_dimension": prior_contacts,
                             "retained_closed_contacts_by_dimension": retained_contacts},
        },
    }
