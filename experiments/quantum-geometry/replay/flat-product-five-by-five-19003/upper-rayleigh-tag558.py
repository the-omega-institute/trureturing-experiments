"""Exact directed fixed-vector bounds for the entire closed original tag 558."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import runpy
from itertools import combinations

BOX = (37888000000, 37913600000, 122470400000, 122521600000, 145792000000, 145817600000)
HERE = Path(__file__).resolve().parent
KERNEL = HERE / "upper-covariance-parent129-certificate.py"
KERNEL_PIN = '00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31'
TOL = Q(1, 1000)

def check(theta, bands, tol=TOL):
    assert __debug__ and 0 < theta < 1 and bands > 0 and tol >= 0
    assert sha256(KERNEL.read_bytes()).hexdigest() == KERNEL_PIN
    ker = runpy.run_path(str(KERNEL))
    c = ker['coordinates'](BOX)
    root, ticks, enclosure, emit = (ker[k] for k in ('upper_sqrt', 'bracket', 'geometry', 'emit'))
    A, B = c['A'], c['B']
    a, b = (theta*A+B/theta)/2, (1/theta-theta)/2
    d_edges = [B*Q(j,bands) for j in range(bands+1)]
    f_edges = [Q(j,bands) for j in range(bands+1)]
    assert d_edges[0] == f_edges[0] == 0 and d_edges[-1] == B and f_edges[-1] == 1
    assert all(l<h for edges in (d_edges,f_edges) for l,h in zip(edges,edges[1:]))
    area = Q(0)
    digest = sha256()
    minima = {}
    guards = {}
    counts = dict(rayleigh=0, quadratic_sign=0, quadratic=0)
    critical_classes = dict(left=0, interior=0, right=0)
    for j, (Dlo,Dhi) in enumerate(zip(d_edges,d_edges[1:])):
        for k, (flo,fhi) in enumerate(zip(f_edges,f_edges[1:])):
            area += (Dhi-Dlo)*(fhi-flo)
            geo = enclosure(c,Dhi,flo,fhi)
            floor, V = geo['floor'], geo['V']
            for name in ('i1','i2','b1','b2','mui','mub','T','g','floor','V','om'):
                guards[name] = min(geo[name],guards.get(name,geo[name]))
            critical = V/(4*b*b)
            Dr = min(Dhi,max(Dlo,critical))
            critical_classes['left' if critical<Dlo else 'right' if critical>Dhi else 'interior'] += 1
            cap = a+V/(4*b) if Dr==critical else a-b*Dr+root(V*Dr)
            rayleigh = floor-cap
            u = floor-a-tol
            quadratic_sign = u+b*Dlo
            Dq = min(Dhi,max(Dlo,(V-2*b*u)/(2*b*b)))
            quadratic = (u+b*Dq)**2-V*Dq
            record = dict(band=[j,k],D=[Dlo,Dhi],f=[flo,fhi],floor=floor,V=V,
                          D_rayleigh=Dr,cap=cap,rayleigh=rayleigh,D_quadratic=Dq,
                          quadratic_sign=quadratic_sign,quadratic=quadratic)
            digest.update(emit(record))
            for name in counts:
                value = record[name]
                if name not in minima or value<minima[name][name]:
                    minima[name] = record
                counts[name] += value<=(tol if name=='rayleigh' else 0)
    assert area==B and all(v>0 for v in guards.values())
    return dict(passed=not any(counts.values()), failed_bands=counts, slope=b, intercept=a,
                theta=theta,tol=tol,shift=ker['SHIFT'],grid=ker['GRID'],box=BOX,
                bands_per_axis=bands,number_of_closed_bands=bands**2,covered_area=area,
                scale=ker['SCALE'],coordinate_enclosures=c,guard_minima_ticks={k:ticks(v) for k,v in guards.items()},
                minima=minima,minimum_ticks={k:ticks(v[k]) for k,v in minima.items()},
                exact_band_stream_sha256=digest.hexdigest(), critical_classes=critical_classes)

LABEL = 'R141_upper_rayleigh_tag558'
PREDECESSOR = 'R143_upper_covariance_ten_cells'
INPUT = {
    'partition_sha256': '28ab5e1990a87de54e9f01898a6b689ec1947662202df780196db48ed7114bd0',
    'excluded_endpoints_sha256': 'e529015685b88eba72002fdfe10627d28303a790d5d436ed469e5262f959addc',
    'remaining_endpoints_sha256': '7ea9335ca5eb39d15b482ec78b665015144ffe0e4f14083d4e01a2a354564bb2',
    'remaining_tagged_rows_sha256': '4b363093d3148d9ba67bf599bfee60d4b701b89eaf8f428869df63350b0959f5',
}
ROW_SHA = '572ea6f1611913610d071514aedb985fa957fed96834ffccb71d0c3f841b8088'
ENDPOINT_SHA = 'b7e9636c5f72cf3c85d2e86796a985d4f0737e961cf6dfbf95387b001a19e293'
RETAINED_SHA = 'd77e10b59ab15ef08e0c6f5ff96726dda0df7cdb8d508f59a3a998eca4da3418'
RETAINED_ENDPOINT_SHA = '72721dbc84066237981f2f855da71463a712369b262160e8b6355f5c59626618'

PARENT_INDEX = 137
PARENT = (37888000000, 37990400000, 122470400000, 122675200000, 145715200000, 145817600000)
ADDRESS = "100100"
AXES = (0, 2, 4)


def arithmetic():
    result = check(Q(7, 20), 64)
    assert result["passed"] and result["number_of_closed_bands"] == 4096
    assert result["shift"] == Q(1, 125)
    assert result["covered_area"] == Q(12075063, 104857600)
    assert all(record["band"] == [0, 63] for record in result["minima"].values())
    assert result["minimum_ticks"] == {
        "rayleigh": [1672730356, 1672730357],
        "quadratic_sign": [717833595, 717833596],
        "quadratic": [515285, 515286],
    }
    assert result["exact_band_stream_sha256"] == (
        "6614dc0a2be5a423d7fb3f0652ed314e62aeb029d2f605c5dabd8b3067def87f")
    return json.loads(json.dumps(result, default=str, allow_nan=False))


def widths(a, b):
    return [min(a[i + 1], b[i + 1]) - max(a[i], b[i]) for i in AXES]


def contact_counts(boxes):
    counts = dict.fromkeys(range(3), 0)
    for box in boxes:
        intersection = widths(BOX, box)
        if min(intersection) >= 0:
            dimension = sum(width > 0 for width in intersection)
            assert dimension < 3
            counts[dimension] += 1
    return counts


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert __debug__
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", 838860800000, "open")
    assert report["partition_leaves"] == 211691 and LABEL not in excluded
    assert all(report[key] == report["ordered_residual_stages"][PREDECESSOR][key] == value
               for key, value in INPUT.items())
    assert summarize(report, excluded, opened, INPUT["remaining_tagged_rows_sha256"]) == {
        key: report[key] for key in (*INPUT, "full_cost_excluded", "closed_residual")}
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177449
    assert prior.isdisjoint(opened) and len(opened) == 34242 and BOX in opened

    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == report["grid"] and tuple(parents["cells"][PARENT_INDEX]) == PARENT
    assert all(min(widths(PARENT, box)) <= 0
               for i, box in enumerate(parents["cells"]) if i != PARENT_INDEX)
    balanced = runpy.run_path(str(HERE / "balanced.py"))
    markers, origin = balanced["parent_markers"](bundle, PARENT_INDEX, list(PARENT), base)
    assert origin["r116_parent_line_sha256"] == (
        "7e673491057416f36a6ea529c21ccac874a8407df058b9de3a966450d6d0b964")
    decoded = {address: balanced["decode_address"](PARENT, address) for address, _, _ in markers}
    boxes = set(decoded.values())
    assert len(boxes) == len(decoded) == len(markers) == 10 and decoded[ADDRESS] == BOX
    assert [(address, proof) for address, kind, proof in markers if kind == "open"] == [(ADDRESS, [])]
    assert sum(map(base["volume"], boxes)) == base["volume"](PARENT)
    assert all(min(widths(a, b)) <= 0 for a, b in combinations(boxes, 2))
    assert boxes & opened == {BOX} and boxes - {BOX} <= excluded["R116"]

    target = [558, "", list(BOX), PARENT_INDEX, base["PROBE"]]
    incoming, retained = sha256(), sha256()
    incoming_bytes = retained_bytes = 0
    seen, incoming_prefix, retained_prefix = set(), [], []
    previous = None
    ordinal = None
    for line, row in base["residual_rows"](post512):
        tag, box = tuple(row[:2]), tuple(row[2])
        if box not in opened:
            continue
        assert line == base["encode"](row) and (previous is None or previous < tag)
        assert box not in seen
        seen.add(box)
        previous = tag
        if len(incoming_prefix) < 3:
            incoming_prefix.append(row)
        incoming.update(line)
        incoming_bytes += len(line)
        if box == BOX or tag == (558, ""):
            assert row == target and sha256(line).hexdigest() == ROW_SHA and ordinal is None
            ordinal = len(seen)
            continue
        if len(retained_prefix) < 3:
            retained_prefix.append(row)
        retained.update(line)
        retained_bytes += len(line)
    assert seen == opened and ordinal == 1
    assert incoming_prefix == report["upper_covariance_ten_cells"]["retained_prefix_rows"]
    assert incoming_prefix[0] == target
    assert [row[:2] for row in retained_prefix] == [[559, ""], [560, ""], [561, ""]]
    assert (incoming_bytes, retained_bytes) == (4198842, 4198722)
    assert incoming.hexdigest() == INPUT["remaining_tagged_rows_sha256"]
    assert retained.hexdigest() == RETAINED_SHA
    assert base["endpoint_digest"](opened - {BOX}) == RETAINED_ENDPOINT_SHA

    prior_contacts = contact_counts(prior)
    retained_contacts = contact_counts(opened - {BOX})
    assert retained_contacts == {0: 0, 1: 0, 2: 0}
    exact = arithmetic()
    selected = {BOX}
    transfer = base["stats"](selected)
    assert transfer == {"boxes": 1, "integer_volume": 33554432000000000000000,
                        "coordinate_volume": "1/17592186044416", "root_fraction": "1/2199023255552"}
    assert base["endpoint_digest"](selected) == ENDPOINT_SHA
    opened.remove(BOX)
    excluded[LABEL] = selected
    final = summarize(report, excluded, opened, RETAINED_SHA)
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177450, 34241)
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {**report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": ROW_SHA}},
        "additional_certificates": {**report["additional_certificates"], "tag558": exact},
        "upper_rayleigh_tag558": {
            **origin, "R116_marker_count": len(markers), "R116_open_addresses": [ADDRESS],
            "address": ADDRESS, "tagged_row": target, "row_sha256": ROW_SHA,
            "selected_endpoints_sha256": ENDPOINT_SHA,
            "post_ten_ordinal_one_based": ordinal, "first_retained_tag": retained_prefix[0][:2],
            "incoming_prefix_rows": incoming_prefix, "retained_prefix_rows": retained_prefix,
            "stream_bytes": {"incoming": incoming_bytes, "selected": incoming_bytes-retained_bytes,
                             "retained": retained_bytes},
            "disjointness": {"prior_exclusion_pairs": len(prior), "retained_pairs": len(opened),
                             "positive_volume_intersections": 0,
                             "prior_closed_contacts_by_dimension": prior_contacts,
                             "retained_closed_contacts_by_dimension": retained_contacts},
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    print(json.dumps(arithmetic(), indent=2, sort_keys=True, allow_nan=False))
