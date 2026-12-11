"""Exact, receipt-resumable upper covariance exclusion for closed tag (49179, "")."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import file_digest, sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import runpy

GRID, SCALE, N = 838860800000, 10**12, 16
SHIFT = Q(1, 80)
LABEL = "R146_upper_covariance_tag49179"
PREDECESSOR = "R141_upper_rayleigh_tag558"
AXES = (0, 2, 4)
BOX = (42188800000, 42214400000, 128204800000, 128256000000, 158489600000, 158515200000)
PARENT = (42188800000, 42291200000, 128204800000, 128409600000, 158412800000, 158515200000)
PARENT_INDEX, ADDRESS = 6729, "100100"
FAMILY = "R115_open_original_probe_1"
TARGET = [49179, "", list(BOX), PARENT_INDEX, FAMILY]
ROW_SHA = "94c5b15f99f5f82e2f553ca1af5c96757f785f61e1c5d0ea3cf97be757b6ce93"
ENDPOINT_SHA = "23d57b8ba39197bfbbb97e4605248b13b3939e37ba731821adb275e76b92aa0b"
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
ANCESTRY_SHA = "19dcfb5c5db5f1c778f0688eee948a6ea74ed8f0dada15cca534f4c5d1724c0e"
INPUT = {
    "partition_sha256": "cd3a6ff9894b68ebf1454897ee98089c89cab00138e2118b22ffe7d0de88ba29",
    "excluded_endpoints_sha256": "e09b5cedfff0b82480517c831f1947f45f319025fcdecff39a2d827c687c9aef",
    "remaining_endpoints_sha256": "72721dbc84066237981f2f855da71463a712369b262160e8b6355f5c59626618",
    "remaining_tagged_rows_sha256": "d77e10b59ab15ef08e0c6f5ff96726dda0df7cdb8d508f59a3a998eca4da3418",
}


def encode(value):
    return (json.dumps(value, default=str, separators=(",", ":"), sort_keys=True,
                       allow_nan=False) + "\n").encode()


def digest(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def arithmetic(kernel_path):
    assert __debug__
    assert digest(kernel_path) == KERNEL_SHA
    kernel = runpy.run_path(str(kernel_path))
    assert (kernel["GRID"], kernel["SCALE"], kernel["SHIFT"]) == (GRID, SCALE, Q(1, 125))
    coordinates = kernel["coordinates"](BOX)
    C = coordinates
    assert 0 < C["sl"] < C["sh"]
    assert 0 < C["tl"] < C["th"] < C["rl"] < C["rh"] < min(C["dl"], Q(1, 2))
    assert min(C["r_guard"], C["t_guard"]) > 2
    assert 0 < C["hlo"] <= C["hhi"] < C["Flo"] <= C["Fhi"] < 2*C["alpha"]
    assert 0 < C["bt_lo"] <= C["bt_hi"] and C["delta_hi"] >= 0
    assert 0 < C["pb_lo"] <= C["pb_hi"] < C["pi_lo"] <= C["pi_hi"] < 1
    assert C["c_lo"] > 0 and C["e_hi"] >= 0
    assert min(C["rho_i"], C["rho_b"], C["gamma_i"], C["gamma_b"]) > 0

    # Recompute shifted outward diagonals from the coordinate endpoints.
    A = 1 - (2*C["tl"] - C["rh"]) - C["sl"]**2 + SHIFT
    B = 2*C["th"] - C["rl"] - C["hlo"] - C["sl"]**2 + SHIFT
    assert (A, B) == tuple(C[key] + SHIFT - kernel["SHIFT"] for key in ("A", "B"))
    assert A > B > 0 and B < min(C["tl"], C["rl"], Q(1, 2))
    C = {**C, "A": A, "B": B}

    root, bracket = kernel["upper_sqrt"], kernel["bracket"]
    theta, slack = Q(7, 20), Q(3, 10000)
    slope = (1/theta - theta)/2
    intercept = (theta*A + B/theta)/2
    M, w = A*B, A-B
    assert w > 0 and M-w*B == B**2 > 0 and slope > 0
    D = [B*Q(i, N) for i in range(N+1)]
    f = [Q(i, N) for i in range(N+1)]
    assert D[0] == f[0] == 0 and D[-1] == B and f[-1] == 1
    assert all(lo < hi for axis in (D, f) for lo, hi in zip(axis, axis[1:]))
    hashes = {name: sha256() for name in ("affine", "combined", "quadratic", "rayleigh", "simple")}
    minima, guards = {}, {}
    controls = []
    area = Q(0)
    for j, (lo, hi) in enumerate(zip(D, D[1:])):
        for k, (f0, f1) in enumerate(zip(f, f[1:])):
            area += (hi-lo)*(f1-f0)
            geo = kernel["geometry"](C, hi, f0, f1)
            floor, V = geo["floor"], geo["V"]
            lower = kernel["lower_sqrt"]
            band_guards = {key: geo[key] for key in
                           ("R", "om", "i1", "i2", "b1", "b2", "mui", "mub",
                            "T", "g", "floor", "G", "V")}
            band_guards.update(
                one_minus_m=1-geo["m"],
                rho_root_denominator=lower(C["rho_i"]*C["rho_b"]),
                gamma_root_denominator=lower(C["gamma_i"]*C["gamma_b"]),
                mu_root_denominator=lower(geo["mui"]*geo["mub"]),
                affine_radicand_floor=M-w*hi,
                affine_derivative_denominator=w*(w+V),
            )
            assert all(value > 0 for value in band_guards.values()) and geo["g"] <= 1
            assert 0 < geo["m"] < 1 and geo["z2"] >= 0
            for name, value in band_guards.items():
                if name not in guards or value < guards[name][0]:
                    guards[name] = (value, [j, k])

            Dg = min(hi, max(lo, M*V/(w*(w+V))))
            stationary = V/(4*slope*slope)
            Dr = min(hi, max(lo, stationary))
            affine = root(M-w*Dg) + root(V*Dg)
            rayleigh = (intercept + V/(4*slope) if Dr == stationary
                        else intercept - slope*Dr + root(V*Dr))
            simple = root((A+lo)*(B-lo)) + root(V*hi)
            left = floor-intercept-slack
            Dq = min(hi, max(lo, (V-2*slope*left)/(2*slope*slope)))
            quadratic = (left+slope*Dq)**2 - V*Dq
            record = dict(band=[j, k], D=[lo, hi], f=[f0, f1], floor=floor, V=V,
                          simple_cap=simple, affine_cap=affine, rayleigh_cap=rayleigh,
                          affine_argmax=Dg, rayleigh_argmax=Dr, quadratic_argmin=Dq,
                          quadratic_left_at_lo=left+slope*lo, quadratic_margin=quadratic,
                          quadratic_slack=slack)
            margins = dict(affine=floor-affine, combined=floor-min(affine, rayleigh),
                           quadratic=quadratic, rayleigh=floor-rayleigh, simple=floor-simple)
            assert record["quadratic_left_at_lo"] > 0 and quadratic > 0
            assert margins["affine"] > 0 and margins["rayleigh"] > slack
            if margins["simple"] <= 0:
                controls.append(dict(band=[j, k], ticks=bracket(margins["simple"])))
            for name, value in margins.items():
                hashes[name].update(encode([record, value]))
                if name not in minima or value < minima[name]["margin"]:
                    minima[name] = dict(**record, margin=value, ticks=bracket(value))
            v = record["quadratic_left_at_lo"]
            if "quadratic_left_at_lo" not in guards or v < guards["quadratic_left_at_lo"][0]:
                guards["quadratic_left_at_lo"] = (v, [j, k])
    assert area == B
    return dict(shift=SHIFT, A=A, B=B, area=area, coordinate_enclosures=C,
                bands_per_axis=N, closed_bands=N*N, tick_denominator=SCALE,
                minimum=minima, band_stream_sha256={key: h.hexdigest() for key, h in hashes.items()},
                nonpositive_bands={key: len(controls) if key == "simple" else 0 for key in hashes},
                simple_failed_bands=controls, fixed_vector=dict(theta=theta, intercept=intercept,
                                                              slope=slope, slack=slack),
                directed_guard_minima={key: dict(exact=v, ticks=bracket(v), band=band)
                                       for key, (v, band) in guards.items()})


def contact(a, b):
    widths = [min(a[i+1], b[i+1])-max(a[i], b[i]) for i in AXES]
    return sum(w > 0 for w in widths) if min(widths) >= 0 else None


def ancestry(bundle, base, decode_address):
    parents_path = bundle / "r115/remaining.json"
    certificate = bundle / "r116/certificate.jsonl.gz"
    parents = base["load"](parents_path)
    assert parents["grid"] == GRID and tuple(parents["cells"][PARENT_INDEX]) == PARENT
    assert all(contact(PARENT, box) != 3 for i, box in enumerate(parents["cells"]) if i != PARENT_INDEX)
    with gzip.open(certificate, "rb") as stream:
        assert json.loads(next(stream)) == dict(grid=GRID, eta="3/1000", depth=6,
                                               source_sha256=digest(parents_path))
        line = next(line for i, line in enumerate(stream) if i == PARENT_INDEX)
    assert sha256(line).hexdigest() == ANCESTRY_SHA
    index, markers = json.loads(line)
    assert index == PARENT_INDEX and len(markers) == 9
    decoded = [(tuple(decode_address(PARENT, address)), address, kind, proof)
               for address, kind, proof in markers]
    assert len({box for box, *_ in decoded}) == len(markers)
    assert all(all(PARENT[i] <= box[i] < box[i+1] <= PARENT[i+1] for i in AXES)
               for box, *_ in decoded)
    assert all(contact(a[0], b[0]) != 3 for a, b in combinations(decoded, 2))
    assert sum(base["volume"](box) for box, *_ in decoded) == base["volume"](PARENT)
    assert [(box, address, kind, proof) for box, address, kind, proof in decoded if box == BOX] == [
        (BOX, ADDRESS, "open", [])
    ]
    return dict(parent_index=index, parent_endpoints=PARENT, address=ADDRESS,
                parent_line_sha256=ANCESTRY_SHA, markers=decoded)


def extend(bundle, post512, report, excluded, opened, base, summarize, *,
           kernel_path, decode_address):
    """Apply one transfer to authenticated native post-tag558 state."""
    assert __debug__
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    assert all(report[key] == report["ordered_residual_stages"][PREDECESSOR][key] == value
               for key, value in INPUT.items())
    assert summarize(report, excluded, opened, INPUT["remaining_tagged_rows_sha256"]) == {
        key: report[key] for key in (*INPUT, "full_cost_excluded", "closed_residual")}
    assert LABEL not in excluded and BOX in opened
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177450
    assert prior.isdisjoint(opened) and len(opened) == 34241
    origin = ancestry(bundle, base, decode_address)
    assert all(box in excluded["R116"] for box, _, kind, _ in origin["markers"] if kind != "open")

    incoming, retained = sha256(), sha256()
    before_bytes = after_bytes = 0
    seen, prefix = set(), []
    previous = ordinal = None
    for raw, row in base["residual_rows"](post512):
        box, tag = tuple(row[2]), tuple(row[:2])
        if box not in opened:
            continue
        assert box not in seen and raw == base["encode"](row)
        assert previous is None or previous < tag
        assert row[4] == FAMILY
        previous = tag
        seen.add(box)
        incoming.update(raw)
        before_bytes += len(raw)
        if box == BOX or tag == tuple(TARGET[:2]):
            assert row == TARGET and sha256(raw).hexdigest() == ROW_SHA and ordinal is None
            ordinal = len(seen)
            continue
        if len(prefix) < 3:
            prefix.append(row)
        retained.update(raw)
        after_bytes += len(raw)
    assert seen == opened and ordinal == 30305
    assert incoming.hexdigest() == INPUT["remaining_tagged_rows_sha256"]
    assert before_bytes == 4198722 and after_bytes == before_bytes - len(base["encode"](TARGET))
    assert prefix == report["upper_rayleigh_tag558"]["retained_prefix_rows"]

    prior_contacts = Counter(contact(BOX, box) for box in prior)
    retained_contacts = Counter(contact(BOX, box) for box in opened if box != BOX)
    assert prior_contacts[3] == retained_contacts[3] == 0
    exact = json.loads(encode(arithmetic(kernel_path)))
    transfer = base["stats"]({BOX})
    assert transfer == dict(boxes=1, integer_volume=33554432000000000000000,
                            coordinate_volume="1/17592186044416", root_fraction="1/2199023255552")
    assert base["endpoint_digest"]({BOX}) == ENDPOINT_SHA
    opened.remove(BOX)
    excluded[LABEL] = {BOX}
    final = summarize(report, excluded, opened, retained.hexdigest())
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177451, 34240)
    return {**report, **final,
            "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
            "ordered_residual_stages": {**report["ordered_residual_stages"], LABEL: {
                **final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": ROW_SHA}},
            "additional_certificates": {**report["additional_certificates"], "tag49179": exact},
            "upper_covariance_tag49179": {**origin, "tagged_row": TARGET,
                "raw_tagged_line_including_lf": base["encode"](TARGET).decode(), "row_sha256": ROW_SHA,
                "selected_endpoints_sha256": ENDPOINT_SHA, "post_tag558_ordinal_one_based": ordinal,
                "retained_prefix_rows": prefix, "stream_bytes": dict(incoming=before_bytes,
                        selected=before_bytes-after_bytes, retained=after_bytes),
                "intersections": dict(prior_compared=len(prior), retained_compared=len(opened),
                        prior_closed={d: prior_contacts[d] for d in range(4)},
                        retained_closed={d: retained_contacts[d] for d in range(4)})}}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kernel", type=Path, help="pinned parent129 rational enclosure kernel")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    print(encode(arithmetic(args.kernel)).decode(), end="")
