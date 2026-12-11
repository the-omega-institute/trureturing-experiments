"""Replay and transfer the closed R151 tag 34466 on the exact tag 52768 partition."""

from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GRID = 838860800000
AXES = (0, 2, 4)
LABEL = "R151_lower_covariance_tag34466"
PREDECESSOR = "R148_upper_covariance_tag52768"
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
ROW = [34466, '', [40960000000, 40985600000, 126156800000, 126208000000, 154393600000, 154419200000], 4350, 'R115_open_original_probe_1']
ROW_SHA = "cc06b2ed7688cc9706f0c3a56a5d13ec451ae053f507e8486780c657cbac113e"
PARENT = [40960000000, 41062400000, 126156800000, 126361600000, 154316800000, 154419200000]
PARENT_SHA = "733fea70508e1f20711d76a9144bd605bbf34ae98b486c885d89c22fd6c655ec"
INPUT = {
    "partition_sha256": "123b3a26c43e0d262d629e9e56f8fdc83144c2e523b09f1f247ec2bf92e94d96",
    "excluded_endpoints_sha256": "ba8be68b7a847f547e682ea6fdb245b0369f647fbe5d961bb6570f7d6d3183df",
    "remaining_endpoints_sha256": "124e13c82d1542d63add112366fdab2c947e7804033f90fce6b9826dc4e60b60",
    "remaining_tagged_rows_sha256": "55e892bcd9a7b2e7afbd599cf6a6c59c19df589dc3a951597baee30fc96d0f01"
}
OUTPUT = {
    "partition_sha256": "c2f029985734c4360206643b07d658ca97644bb91957fdbed02fbfa871d24b6c",
    "excluded_endpoints_sha256": "aa73b8e1b07c0e7c2a8c8dd67cc7e4c535c7f3c8f1ab10ce84d9bf0b715bd1bc",
    "remaining_endpoints_sha256": "1e61c339b0affc5c5efeebb4fe4470da1d0aaa78a11f25df3b02b5de3ceab9cc",
    "remaining_tagged_rows_sha256": "32e72e4996c6ba4077e2a4e077b759c88afc796a9f4c895f42bb245e09186294"
}
ARITHMETIC_SHA = "d2c6c17132f9dbfa0ec284e22660bb65a33b895e25a861b28f7f82c5453ebe07"


def arithmetic():
    """Replay the four closed R151 bands using the repository geometry kernel."""
    kernel_path = HERE / "upper-covariance-parent129-certificate.py"
    assert sha256(kernel_path.read_bytes()).hexdigest() == KERNEL_SHA
    kernel = runpy.run_path(str(kernel_path))
    assert (kernel["GRID"], kernel["SCALE"], kernel["SHIFT"]) == (GRID, 10**12, Q(1, 125))
    kernel["coordinates"].__globals__["SHIFT"] = Q(1, 80)
    box = ROW[2]
    c = kernel["coordinates"](box)
    sl, sh, tl, th, rl, rh = (c[label] for label in ("sl", "sh", "tl", "th", "rl", "rh"))
    c0 = Q(43, 2000)
    k_lo = 2*tl-rh
    k_hi = 2*th-rl
    # From Gamma > mu I, D < Qpt = k-h-c0. The common trace upper bound
    # q+w2 <= 7+F gives w2-mu <= 1-k-c0+D+eps. Enclose both factors.
    B = k_hi-c["hlo"]-c0
    A = 1-k_lo-c0+c["eps_hi"]
    assert 0 < B < min(tl, rl, Q(1, 2))
    assert A > B
    assert Q(5128, 1721) < 3
    assert Q(7957, 2000) == 4-c0

    margin_target = Q(37, 1000)
    cover = []
    for i, j in product(range(2), repeat=2):
        Dlo, Dhi = B*i/2, B*(i+1)/2
        flo, fhi = Q(j, 2), Q(j+1, 2)
        assert Dhi <= B < min(tl, rl, Q(1, 2))
        geo = kernel["geometry"](c, Dhi, flo, fhi)
        floor, V = geo["floor"], geo["V"]
        midpoint = (Dlo+Dhi)/2
        determinant = (A+midpoint)*(B-midpoint)
        root_upper = kernel["upper_sqrt"](determinant)
        assert determinant > 0 and root_upper**2 >= determinant
        slope = (A-B+2*midpoint)/(2*root_upper)
        intercept = (root_upper+determinant/root_upper)/2+slope*midpoint
        assert V > 0 and slope > 0
        critical = min(Dhi, max(Dlo, V/(4*slope**2)))
        linear = intercept-slope*critical
        cap = linear+kernel["upper_sqrt"](V*critical)
        margin = floor-cap
        remainder = floor-linear-margin_target
        assert margin > margin_target and remainder > 0 and remainder**2 > V*critical
        cover.append(dict(
            indices=[i,j], deficit=[Dlo,Dhi], cost_fraction=[flo,fhi],
            floor=floor, V=V, tangent_intercept=intercept, tangent_slope=slope,
            critical_deficit=critical, upper_cap=cap, margin_ticks=kernel["bracket"](margin),
            squared_surplus=remainder**2-V*critical,
        ))
    assert sum((b["deficit"][1]-b["deficit"][0])*
               (b["cost_fraction"][1]-b["cost_fraction"][0]) for b in cover) == B
    worst = min(cover, key=lambda b: b["margin_ticks"])
    assert worst["margin_ticks"] == [37205298652, 37205298653]

    # Scalar control at the box midpoint. This checks the diagonal relaxation.
    s, t, r = (Q(box[j]+box[j+1], 2*GRID) for j in (0,2,4))
    h = Q(3, 1000)+3*s**2
    mu, Lambda = 3+h+c0, 4-s**2
    q, w2, C = 3+2*t-r, 7+h-(3+2*t-r), Q(1, 2)
    assert mu < min(q,w2) <= max(q,w2) < Lambda
    assert q+w2 == 7+h and q*w2 > C**2
    assert cover[0]["floor"] < C
    lower_determinant = (q-mu)*(w2-mu)-C**2
    assert lower_determinant < 0

    return json.loads(json.dumps(dict(
        A=A, B=B, epsilon_upper=c["eps_hi"], cover=cover,
        minimum_margin_ticks=worst["margin_ticks"], minimum_indices=worst["indices"],
        tick_scale=10**12, coordinate_intervals=[[sl, sh], [tl, th], [rl, rh]],
        diagonal_control=dict(s=s, t=t, r=r, D=0, x0=0, q=q, w2=w2, C=C,
                              lower_determinant=lower_determinant),
    ), default=str, allow_nan=False))


def ancestry(bundle, base):
    parents_path = bundle / "r115/remaining.json"
    parents = base["load"](parents_path)
    assert parents["grid"] == GRID and parents["cells"][ROW[3]] == PARENT
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as stream:
        assert json.loads(next(stream)) == {
            "grid": GRID, "eta": "3/1000", "depth": 6,
            "source_sha256": base["describe"](parents_path)["sha256"],
        }
        raw = next(line for i, line in enumerate(stream) if i == ROW[3])
    assert sha256(raw).hexdigest() == PARENT_SHA
    index, markers = json.loads(raw)
    assert index == ROW[3] and len(markers) == 64
    decode = runpy.run_path(str(HERE / "balanced.py"))["decode_address"]
    decoded = [(tuple(decode(PARENT, address)), address, kind, proof)
               for address, kind, proof in markers]
    assert len({box for box, *_ in decoded}) == len(markers)
    assert all(all(PARENT[i] <= box[i] < box[i+1] <= PARENT[i+1] for i in AXES)
               for box, *_ in decoded)
    assert all(not all(max(a[0][i], b[0][i]) < min(a[0][i+1], b[0][i+1]) for i in AXES)
               for a, b in combinations(decoded, 2))
    assert sum(base["volume"](box) for box, *_ in decoded) == base["volume"](PARENT)
    assert [entry[1:] for entry in decoded if entry[0] == tuple(ROW[2])] == [("100100", "open", [])]
    return dict(parent=PARENT, parent_address="100100", marker_count=len(markers),
                parent_raw_sha256=PARENT_SHA)


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert __debug__
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    previous = report["ordered_residual_stages"][PREDECESSOR]
    fields = (*INPUT, "closed_residual", "full_cost_excluded")
    assert all(report[key] == previous[key] for key in fields)
    assert all(report[key] == value for key, value in INPUT.items())
    assert LABEL not in excluded and LABEL not in report["ordered_residual_stages"]
    assert LABEL not in report["by_exclusion_pass"] and "tag34466" not in report["additional_certificates"]
    assert "lower_covariance_tag34466" not in report
    certificate = arithmetic()
    assert sha256(json.dumps(certificate, sort_keys=True, separators=(",", ":"),
                             allow_nan=False).encode()).hexdigest() == ARITHMETIC_SHA
    origin = ancestry(bundle, base)
    box = tuple(ROW[2])
    raw_target = base["encode"](ROW)
    target_key = tuple(ROW[:2])
    assert sha256(raw_target).hexdigest() == ROW_SHA
    projection_hits = [
        (i, raw, row) for i, (raw, row) in enumerate(
            base["residual_rows"](bundle / "projection/remaining.jsonl.gz"), 1)
        if tuple(row[:2]) == target_key or tuple(row[2]) == box
    ]
    assert projection_hits == [(33932, raw_target, ROW)]
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177810
    assert prior.isdisjoint(opened) and len(opened) == 33881 and box in opened
    assert summarize(report, excluded, opened, INPUT["remaining_tagged_rows_sha256"]) == {
        key: report[key] for key in fields}

    incoming, retained = sha256(), sha256()
    seen = set()
    incoming_bytes = 0
    ordinal = last_key = None
    prefix = []
    for raw, row in base["residual_rows"](post512):
        bounds = tuple(row[2])
        if bounds not in opened:
            continue
        key = tuple(row[:2])
        assert last_key is None or last_key < key
        assert bounds not in seen and raw == base["encode"](row) and row[4] == base["PROBE"]
        last_key = key
        seen.add(bounds)
        incoming.update(raw)
        incoming_bytes += len(raw)
        if key == target_key or bounds == box:
            assert row == ROW and raw == raw_target and ordinal is None
            ordinal = len(seen)
        else:
            retained.update(raw)
            if len(prefix) < 3:
                prefix.append(row)
    assert seen == opened and ordinal == 20066 and incoming_bytes == 4154442
    assert incoming.hexdigest() == INPUT["remaining_tagged_rows_sha256"]

    moved = {box}
    next_opened = opened - moved
    next_excluded = {**excluded, LABEL: moved}
    all_leaves = prior | opened
    leaf_hash = base["endpoint_digest"](all_leaves)
    assert leaf_hash == previous["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened) and (prior | moved | next_opened) == all_leaves
    transfer = base["stats"](moved)
    assert transfer["coordinate_volume"] == "1/17592186044416"
    final = summarize(report, next_excluded, next_opened, retained.hexdigest())
    assert all(final[key] == value for key, value in OUTPUT.items())
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177811, 33880)
    assert final["closed_residual"]["hull"] == report["closed_residual"]["hull"]
    assert final["full_cost_excluded"]["integer_volume"] - report["full_cost_excluded"]["integer_volume"] == transfer["integer_volume"]
    assert report["closed_residual"]["integer_volume"] - final["closed_residual"]["integer_volume"] == transfer["integer_volume"]
    contacts = runpy.run_path(str(HERE / "upper-covariance-tag52768.py"))["closed_contacts"]
    prior_contacts, retained_contacts = contacts(box, prior), contacts(box, next_opened)
    assert prior_contacts == {"0": 0, "1": 2, "2": 3, "3": 0}
    assert retained_contacts == {"0": 1, "1": 3, "2": 3, "3": 0}

    result = {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {**report["ordered_residual_stages"], LABEL: {
            **final, "transferred": transfer, "predecessor_partition_sha256": INPUT["partition_sha256"],
            "selected_ordered_tagged_rows_sha256": ROW_SHA, "unchanged_leaf_endpoints_sha256": leaf_hash,
        }},
        "additional_certificates": {**report["additional_certificates"], "tag34466": certificate},
        "lower_covariance_tag34466": {
            **origin, "tagged_row": ROW, "raw_tagged_line_including_lf": raw_target.decode(),
            "row_sha256": ROW_SHA, "selected_endpoints_sha256": base["endpoint_digest"](moved),
            "original_projection_ordinal_one_based": 33932, "post_tag52768_ordinal_one_based": ordinal,
            "retained_prefix_rows": prefix,
            "stream_bytes": {"incoming": incoming_bytes, "selected": len(raw_target),
                             "retained": incoming_bytes - len(raw_target)},
            "intersections": {"prior_compared": len(prior), "retained_compared": len(next_opened),
                              "prior_closed": prior_contacts, "retained_closed": retained_contacts},
        },
    }
    opened.remove(box)
    excluded[LABEL] = moved
    return result
