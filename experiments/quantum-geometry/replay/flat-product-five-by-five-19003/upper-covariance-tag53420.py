"""Exact upper covariance exclusion for closed tag (53420, "")."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import file_digest, sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import runpy

GRID, SCALE, N = 838860800000, 10**12, 64
SHIFT = Q(1, 80)
LABEL = "R147_upper_covariance_tag53420"
PREDECESSOR = "R146_upper_covariance_tag49179"
AXES = (0, 2, 4)
BOX = (43417600000, 43443200000, 120832000000, 120883200000, 149888000000, 149913600000)
PARENT = (43417600000, 43520000000, 120832000000, 121036800000, 149811200000, 149913600000)
PARENT_INDEX, ADDRESS = 7408, "100100"
FAMILY = "R115_open_original_probe_1"
TARGET = [53420, "", list(BOX), PARENT_INDEX, FAMILY]
ROW_SHA = "752bdcae3f31b0eec73ded4f76f8c59e4241f9bc907387668f9d9ab976007eee"
ENDPOINT_SHA = "6685e5586ad3ebd3507621047afffce90dd27b4a6a0b9cbd1c8bb5d81ea91b60"
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
ANCESTRY_SHA = "4e9b8a14c5e46f1feea54f95d46ee9fa88d0dbbb99bfcf4a299540064cb87778"
BAND_SHA = "67094150850a7844e8b432809f51eadfd437dd72caf0c75ab64dd705cdee353b"
INPUT = {
    "partition_sha256": "ec5738f644d6e0b5de1f47fa127848c35c37799c4aafc88d55fe81e3f84086d8",
    "excluded_endpoints_sha256": "5a26b32b75c21595b215dc25fc77eea4e4b1b3e3612f4b4b4ba5848ec2cef060",
    "remaining_endpoints_sha256": "7c086350abe311f41639f4fc3bf7d88004c64c2a9de8b4adf8e74f611958439a",
    "remaining_tagged_rows_sha256": "2ed3dcd66fd243c42083a462ccc8b34541fb16ab8f685770694573d5976ff556",
}
OUTPUT_RESIDUAL = {
    "remaining_endpoints_sha256": "54ba9497727671b4039420c1e05905de520d81634063a5352464520efd2d8c7c",
    "remaining_tagged_rows_sha256": "925256e1fb44d31d17242b14192ecd18f5d3bc9e8ea6ba817ae4c9477ca17054",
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
    assert (kernel['GRID'], kernel['SCALE'], kernel['SHIFT']) == (GRID, SCALE, Q(1, 125))
    c = kernel['coordinates'](BOX)
    A = 1 - (2*c['tl'] - c['rh']) - c['sl']**2 + SHIFT
    B = 2*c['th'] - c['rl'] - c['hlo'] - c['sl']**2 + SHIFT
    assert A == c['A'] + SHIFT - kernel['SHIFT']
    assert B == c['B'] + SHIFT - kernel['SHIFT']
    c.update(A=A, B=B)
    lo,hi = kernel['lower_sqrt'],kernel['upper_sqrt']
    bracket = kernel['bracket']
    M,w = A*B,A-B
    # Explicitly audit the conditions needed at every coordinate point.
    coord_guards = dict(s_low=c['sl'],s_width=c['sh']-c['sl'],
                       t_low=c['tl'],t_width=c['th']-c['tl'],r_above_t=c['rl']-c['th'],
                       r_width=c['rh']-c['rl'],r_below_d=c['dl']-c['rh'],r_below_half=Q(1,2)-c['rh'],
                       F_r_derivative_sum_minus_2=c['r_guard']-2,F_t_derivative_sum_minus_2=c['t_guard']-2,
                       h_low=c['hlo'],F_low_minus_h_high=c['Flo']-c['hhi'],
                       F_hi_minus_F_lo=c['Fhi']-c['Flo'],two_alpha_minus_F_hi=2*c['alpha']-c['Fhi'],
                       A_minus_B=w,B=B,t_low_minus_B=c['tl']-B,r_low_minus_B=c['rl']-B,half_minus_B=Q(1,2)-B,
                       rho_i=c['rho_i'],rho_B=c['rho_b'],gamma_i=c['gamma_i'],gamma_B=c['gamma_b'],
                       c_lo=c['c_lo'],e_hi=c['e_hi'],b_t_lo=c['bt_lo'],delta_hi=c['delta_hi'],
                       eps_hi=c['eps_hi'])
    assert all(v>0 for v in coord_guards.values())
    band_digest = sha256()
    guard_minimum = {}
    worst = {}
    area = Q(0)
    failures = dict(direct=0,young=0)
    for j in range(N):
        Dlo,Dhi = B*Q(j,N),B*Q(j+1,N)
        Dmid = (Dlo+Dhi)/2
        determinant_mid = (A+Dmid)*(B-Dmid)
        assert 0<=Dlo<Dhi<=B and determinant_mid>0
        for k in range(N):
            flo,fhi = Q(k,N),Q(k+1,N)
            area += (Dhi-Dlo)*(fhi-flo)
            geo = kernel['geometry'](c,Dhi,flo,fhi)
            guards = dict(one_minus_m=1-geo['m'],om=geo['om'],p_min=geo['p_min'],
                          penalty_i_first=geo['i1'],penalty_i_second=geo['i2'],
                          penalty_B_first=geo['b1'],penalty_B_second=geo['b2'],
                          mu_i=geo['mui'],mu_B=geo['mub'],T=geo['T'],g=geo['g'],
                          one_minus_g=1-geo['g'],floor=geo['floor'],V=geo['V'])
            assert all(v>0 for v in guards.values())
            for name,value in guards.items():
                if name not in guard_minimum or value<guard_minimum[name]['value']:
                    guard_minimum[name]=dict(value=value,band=[j,k],ticks=bracket(value))
            V,L = geo['V'],geo['floor']
            # On [0,B] determinant is decreasing, VD increasing.
            direct_left_sq = (A+Dlo)*(B-Dlo)
            direct_right_sq = V*Dhi
            direct = hi(direct_left_sq)+hi(direct_right_sq)
            # Young inequality retains the negative quadratic and uses the same D.
            # A positive weight can be chosen freely, and no stationary-root solve is needed.
            eta = hi(V*Dmid/determinant_mid)
            assert eta>0
            gamma = 1+eta
            beta = (1+1/eta)*V-gamma*w
            Dstar = min(Dhi,max(Dlo,beta/(2*gamma)))
            cap_sq = gamma*(M-Dstar**2)+beta*Dstar
            assert cap_sq>0
            young = hi(cap_sq)
            # A separate exact squared test confirms a margin > 1/2000.
            assert L>Q(1,2000)
            squared_surplus = (L-Q(1,2000))**2-cap_sq
            record = dict(band=[j,k],D=[Dlo,Dhi],f=[flo,fhi],geometry=geo,guards=guards,
                          direct_left_sq=direct_left_sq,direct_right_sq=direct_right_sq,direct=direct,
                          direct_margin=L-direct,eta=eta,gamma=gamma,beta=beta,Dstar=Dstar,
                          young_cap_sq=cap_sq,young=young,young_margin=L-young,
                          squared_surplus_at_margin_1_over_2000=squared_surplus)
            failures['direct'] += record['direct_margin']<=0
            failures['young'] += record['young_margin']<=0
            assert record['direct_margin']>Q(7,100000)
            assert record['young_margin']>Q(1,2000) and squared_surplus>0
            band_digest.update(encode(record))
            for name in ('direct_margin','young_margin','squared_surplus_at_margin_1_over_2000'):
                if name not in worst or record[name]<worst[name][name]:
                    worst[name]=record
    assert area == B and failures == {'direct': 0, 'young': 0}
    assert band_digest.hexdigest() == BAND_SHA
    ticks = {name:bracket(record[name]) for name,record in worst.items()}
    return dict(shift=SHIFT,scale=SCALE,bands_per_axis=N,closed_bands=N*N,coordinate_enclosures=c,
                coordinate_guard_values=coord_guards,band_guard_minima=guard_minimum,
                covered_rectangle=dict(D=[0,B],f=[0,1],area=area,both_axes_closed=True),
                nonpositive_band_counts=failures,minimum_ticks=ticks,minimum_records=worst,
                uniform_direct_margin_gt=Q(7,100000),uniform_young_margin_gt=Q(1,2000),
                band_stream_sha256=band_digest.hexdigest(),
                band_stream_encoding='Increasing j then k; compact sorted-key LF-terminated JSON, all Fraction values as exact strings.')



def contact(a, b):
    widths = [min(a[i+1], b[i+1])-max(a[i], b[i]) for i in AXES]
    return sum(w > 0 for w in widths) if min(widths) >= 0 else None


def ancestry(bundle, base, decode_address):
    parents_path = bundle / "r115/remaining.json"
    certificate = bundle / "r116/certificate.jsonl.gz"
    parents = base["load"](parents_path)
    assert parents["grid"] == GRID and tuple(parents["cells"][PARENT_INDEX]) == PARENT
    assert all(contact(BOX, box) is None for i, box in enumerate(parents["cells"])
               if i != PARENT_INDEX)
    with gzip.open(certificate, "rb") as stream:
        assert json.loads(next(stream)) == dict(grid=GRID, eta="3/1000", depth=6,
                                               source_sha256=digest(parents_path))
        line = next(line for i, line in enumerate(stream) if i == PARENT_INDEX)
    assert sha256(line).hexdigest() == ANCESTRY_SHA
    index, markers = json.loads(line)
    assert index == PARENT_INDEX and len(markers) == 13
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
    """Apply one transfer to the exact native R146 post-tag49179 state."""
    assert __debug__
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    fields = (*INPUT, "full_cost_excluded", "closed_residual")
    predecessor = report["ordered_residual_stages"][PREDECESSOR]
    assert all(report[key] == predecessor[key] for key in fields)
    assert all(report[key] == value for key, value in INPUT.items())
    assert LABEL not in excluded and BOX in opened
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177451
    assert prior.isdisjoint(opened) and len(opened) == 34240
    assert summarize(report, excluded, opened, INPUT["remaining_tagged_rows_sha256"]) == {
        key: report[key] for key in fields}
    origin = ancestry(bundle, base, decode_address)
    assert all(box in excluded["R116"] for box, _, kind, _ in origin["markers"] if kind != "open")
    assert all(box in prior or box in opened for box, _, _, _ in origin["markers"])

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
    assert seen == opened and ordinal == 34029
    assert incoming.hexdigest() == INPUT["remaining_tagged_rows_sha256"]
    assert before_bytes == 4198599 and after_bytes == 4198476
    assert before_bytes - after_bytes == len(base["encode"](TARGET))
    assert prefix == report["upper_covariance_tag49179"]["retained_prefix_rows"]

    prior_contacts = Counter(contact(BOX, box) for box in prior)
    retained_contacts = Counter(contact(BOX, box) for box in opened if box != BOX)
    assert prior_contacts[3] == retained_contacts[3] == 0
    exact = json.loads(encode(arithmetic(kernel_path)))
    transfer = base["stats"]({BOX})
    assert transfer == dict(boxes=1, integer_volume=33554432000000000000000,
                            coordinate_volume="1/17592186044416", root_fraction="1/2199023255552")
    assert base["endpoint_digest"]({BOX}) == ENDPOINT_SHA

    next_opened = opened - {BOX}
    next_excluded = {**excluded, LABEL: {BOX}}
    final = summarize(report, next_excluded, next_opened, retained.hexdigest())
    assert all(final[key] == value for key, value in OUTPUT_RESIDUAL.items())
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177452, 34239)
    for field in ("integer_volume", "coordinate_volume", "root_fraction"):
        assert Q(final["full_cost_excluded"][field]) - Q(report["full_cost_excluded"][field]) == Q(transfer[field])
        assert Q(report["closed_residual"][field]) - Q(final["closed_residual"][field]) == Q(transfer[field])
    result = {**report, **final,
              "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
              "ordered_residual_stages": {**report["ordered_residual_stages"], LABEL: {
                  **final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": ROW_SHA}},
              "additional_certificates": {**report["additional_certificates"], "tag53420": exact},
              "upper_covariance_tag53420": {**origin, "tagged_row": TARGET,
                  "raw_tagged_line_including_lf": base["encode"](TARGET).decode(), "row_sha256": ROW_SHA,
                  "selected_endpoints_sha256": ENDPOINT_SHA, "post_tag49179_ordinal_one_based": ordinal,
                  "retained_prefix_rows": prefix, "stream_bytes": dict(incoming=before_bytes,
                      selected=before_bytes-after_bytes, retained=after_bytes),
                  "intersections": dict(prior_compared=len(prior), retained_compared=len(next_opened),
                      prior_closed={d: prior_contacts[d] for d in range(4)},
                      retained_closed={d: retained_contacts[d] for d in range(4)})}}
    opened.remove(BOX)
    excluded[LABEL] = {BOX}
    return result


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kernel", type=Path, help="pinned parent129 rational enclosure kernel")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    print(encode(arithmetic(args.kernel)).decode(), end="")
