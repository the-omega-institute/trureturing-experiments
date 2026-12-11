"""Certify and transfer the surviving R115 parent 124 leaves."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BOUNDARY = runpy.run_path(str(HERE / "boundary-neighbor.py"))
PARENT121_REPLAY = BOUNDARY["PARENT_CHECK"]
BALANCED = PARENT121_REPLAY["BALANCED"]
GRID, ROOT_GRID, ETA = (BOUNDARY[key] for key in ("GRID", "ROOT_GRID", "ETA"))
sqrt_floor, sqrt_ceil, ticks, coordinate_data, evaluate_band = (
    BOUNDARY[key] for key in (
        "sqrt_floor", "sqrt_ceil", "ticks", "coordinate_data", "evaluate_band"))

LABEL = "R134_upper_frobenius_compression_parent124"
PARENT = 124
FAMILY = PARENT121_REPLAY["FAMILY"]
INPUT_PARTITION = "00153ffe987d95d7685dcf74b8cd3216dd19a21c93b7db7adfa91e40918a7249"
INPUT_TAGGED = "d0439c7c183659eea0a489baca0de9c33d2c32b42428d25cca3573b72897056d"
INPUT_EXCLUDED = "f773ffad42ae2b098354ec33ca79b16463489ea81f3504caa4d4a11e232d86b8"
INPUT_RESIDUAL = "c34ad2d67cb1c25c02a76954a46bc466d936de442c3896a66261eac30517a1d7"
OUTPUT_TAGGED = "a8e3914428dd7db80caa49f2440c88041f55cb22826be45642605a29b30d89d2"
R116_PARENT_LINE = "fb95381dbc104fe1234e62e7a321ebbcfb0b6753bf47b51a48b13ea33e349d66"
SELECTED_HASH = "378a4c55654f5e187cfbf55cf126c146271ffd638bb5e07e68ffd48886425de7"
EXACT_BAND_LEDGER = "c50ac7face04dea228ede23d3859c854e7eb8ec05d4b8c6f24d78d93cc6a6f6f"
AXES = (0, 2, 4)
TARGETS = {
    533: "000010", 534: "000110", 535: "100010", 536: "100110", 537: "100111",
    547: "010100", 548: "110000", 549: "110100", 554: "110010", 555: "110110",
}


PARENT121 = [37785600000,37888000000,121241600000,121446400000,144076800000,144179200000]
PARENT124 = [37785600000,37888000000,122470400000,122675200000,145715200000,145817600000]
TAG533 = [37811200000,37836800000,122470400000,122521600000,145715200000,145740800000]

def encode(row):
    return (json.dumps(row, default=str, separators=(',',':'), sort_keys=True, allow_nan=False) + '\n').encode()

def verify_grid(ends, shift, margin_floor):
    box = coordinate_data(ends, shift)
    assert box['F_hi'] <= 2*sqrt_floor(box['dl']*box['rl'])
    minimum, crude_minimum = None, None
    ledger = sha256()
    for d_band, f_band in product(range(10), repeat=2):
        d_low, d_high = box['B_hi']*Q(d_band,10), box['B_hi']*Q(d_band+1,10)
        f_low, f_high = Q(f_band,10), Q(f_band+1,10)
        band = (d_low,d_high,f_low,f_high)
        inherited = evaluate_band(box,band)
        assert inherited is not None
        R = inherited['remaining_cost_upper']
        rayleigh = inherited['spectral_cost_ceil']
        # D(1-D/2) is increasing on [0,1] and x0 >= 0 may be discarded.
        j_trace = sqrt_ceil(d_high*(1-d_high/2)*R*rayleigh)
        crude_margin = inherited['lower_tail_trace']-inherited['crude_trace_cap']-inherited['upper_covariance']
        margin = inherited['lower_tail_trace']-j_trace-inherited['upper_covariance']
        assert j_trace <= inherited['upper_retained_J_trace'] and margin > margin_floor
        row = dict(d_band=d_band, f_band=f_band, geometry=inherited,
                   weighted_J_trace_upper=j_trace, margin=margin, crude_margin=crude_margin)
        ledger.update(encode(row))
        if minimum is None or margin < minimum['margin']:
            minimum = row
        if crude_minimum is None or crude_margin < crude_minimum['crude_margin']:
            crude_minimum = row
    return dict(box=ends, guard_data=box, shift=shift, bands=100, strict_margin_gt=margin_floor,
                minimum=minimum, minimum_margin_ticks=ticks(minimum['margin']),
                parent121_crude_minimum_band=[crude_minimum['d_band'],crude_minimum['f_band']],
                parent121_crude_minimum_margin_ticks=ticks(crude_minimum['crude_margin']),
                ledger_sha256=ledger.hexdigest())

def half_angle(u):
    v, w = (1-u*u)/(1+u*u), 2*u/(1+u*u)
    assert v*v + w*w == 1
    return v,w,v*v-w*w,2*v*w

def witnesses():
    ui, ub = Q(107896,10**6),Q(303509,10**6)
    vi, wi, pi, sqrt_r = half_angle(ui)
    vb, wb, pb, sqrt_d = half_angle(ub)
    s, t, r = Q(2955,65536),pb**2,sqrt_r**2
    assert pi**2+r == t+sqrt_d**2 == 1
    assert all(Q(lo,GRID)<x<Q(hi,GRID) for x,lo,hi in zip((s,t,r),TAG533[::2],TAG533[1::2]))
    a,b = Q(720349,10**6),Q(924106,10**6)
    c = wi*vb+wb*vi
    assert c**2 == (1-pi*pb+sqrt_r*sqrt_d)/2 and 0<a<c and 0<b<sqrt_d
    ratio = a/c
    F = sqrt_r*sqrt_d-pi*pb-r+t
    h = ETA+3*s*s
    mismatch = F*(1-ratio**2)
    k,d,Lambda = 2*t-r,1-t,4-s*s
    x0 = k-2+2*a*a+b*b-h
    weighted_defects = (r+d)*(1-ratio**2)+d-b*b
    assert min(x0,mismatch,weighted_defects)>0 and F-h == mismatch+x0+weighted_defects
    circle_discriminant = (pi+pb)**2-4*(pi*pb+a*a)*(1-a*a)
    assert circle_discriminant < 0 and pi*pb+a*a > 0 and t+b*b < 1 and max(pi,pb)<1

    def compression(p2, sqrt_deficit):
        D = sqrt_deficit**2
        assert p2*p2+D==1
        q,w2,C = 3+k-D,2+2*a*a+b*b+D,pb*b-p2*sqrt_deficit
        A,B = Lambda-q,Lambda-w2
        assert A>0 and B>0 and q*w2-C*C>0
        assert q+w2-7-h == x0
        return dict(p2=p2, D=D, q=q, w2=w2, C=C, unshifted=(A,B,A*B-C*C),
                    shift_1_200=(A+Q(1,200),B+Q(1,200),(A+Q(1,200))*(B+Q(1,200))-C*C))

    product = compression(Q(1),Q(0))
    assert product['shift_1_200'][2] < 0
    # Preserve the same E block and K. Put L_22=-1, so H_22=-sqrt(D).
    u = Q(1,32)
    p2,sqrt_deficit = (1-u*u)/(1+u*u),2*u/(1+u*u)
    spectral = compression(p2,sqrt_deficit)
    assert spectral['unshifted'][2] > 0 and spectral['D']>0
    spectral['operator_cap_column_e2_norm_sq'] = 1+spectral['D']
    return dict(s=s,t=t,r=r,ui=ui,ub=ub,a=a,b=b,shared_budget=dict(F=F,h=h,x0=x0,
                m_b=mismatch,weighted_defects=weighted_defects),circle_discriminant=circle_discriminant,
                shared_tail_slack=1-t-b*b,product_geometry_without_compression=product,
                spectral_compression_without_product_geometry=spectral,
                determinant_ticks_1e12=dict(product_with_shift=ticks(product['shift_1_200'][2]),
                spectral_unshifted=ticks(spectral['unshifted'][2])))

def certify():
    base = verify_grid(PARENT121,Q(1,1000),Q(1,200))
    assert base['parent121_crude_minimum_margin_ticks'] == [6685641849,6685641850]
    same_shift = verify_grid(PARENT124,Q(1,1000),Q(1,200))
    assert same_shift['parent121_crude_minimum_margin_ticks'] == [6345794649,6345794650]
    target = verify_grid(PARENT124,Q(1,200),Q(1,2500))
    assert target['minimum_margin_ticks'] == [440901012,440901013]
    assert target['parent121_crude_minimum_margin_ticks'][1] < 0
    assert target['ledger_sha256'] == EXACT_BAND_LEDGER
    assert (target['minimum']['d_band'], target['minimum']['f_band']) == (0, 9)
    return dict(parent121_control=base,parent124_same_shift=same_shift,
                parent124=target,witnesses=witnesses())


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", GRID, "open")
    assert report["partition_leaves"] == 211691
    assert report["partition_sha256"] == INPUT_PARTITION
    assert report["remaining_tagged_rows_sha256"] == INPUT_TAGGED
    assert report["excluded_endpoints_sha256"] == INPUT_EXCLUDED
    assert report["remaining_endpoints_sha256"] == INPUT_RESIDUAL
    assert (report["full_cost_excluded"]["boxes"], len(opened)) == (177420, 34271)
    assert LABEL not in excluded

    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == GRID and parents["cells"][PARENT] == PARENT124
    parent121 = parents["cells"][121]
    boundary = report["boundary_neighbor_row8390"]["tagged_row"]
    widths = BOUNDARY["intersection_widths"]
    cross_widths = {121: widths(PARENT124, parent121), 8390: widths(PARENT124, boundary[2])}
    assert all(min(intersection) < 0 for intersection in cross_widths.values())
    markers, origin = BALANCED["parent_markers"](bundle, PARENT, PARENT124, base)
    assert origin["r116_parent_line_sha256"] == R116_PARENT_LINE
    decode = BALANCED["decode_address"]
    mark_boxes = {decode(PARENT124, address) for address, _, _ in markers}
    assert len(mark_boxes) == len(markers) == 32
    assert sum(map(base["volume"], mark_boxes)) == base["volume"](PARENT124)
    assert all(min(widths(a, b)) <= 0 for a, b in combinations(mark_boxes, 2))
    open_boxes = {decode(PARENT124, address): address for address, mark, proof in markers
                  if mark == "open" and proof == []}
    assert all(len(address) == 6 for address in open_boxes.values())
    assert len(open_boxes) == sum(mark == "open" for _, mark, _ in markers) == 16

    targets = {tag: [tag, "", list(decode(PARENT124, address)), PARENT, FAMILY]
               for tag, address in TARGETS.items()}
    selected_boxes = {tuple(row[2]) for row in targets.values()}
    assert len(selected_boxes) == len(targets) == 10
    assert selected_boxes == set(open_boxes) & opened
    earlier = set().union(*excluded.values())
    assert len(earlier) == sum(map(len, excluded.values())) == 177420
    assert earlier.isdisjoint(opened)
    assert base["endpoint_digest"](earlier) == INPUT_EXCLUDED
    assert base["endpoint_digest"](opened) == INPUT_RESIDUAL
    already_excluded = set(open_boxes) - selected_boxes
    assert len(already_excluded) == 6 and already_excluded <= earlier

    remaining = opened - selected_boxes
    hashes = {name: sha256() for name in ("incoming", "selected", "retained")}
    seen = set()
    ancestry = []
    previous = None
    for line, tagged in base["residual_rows"](post512):
        serial, address, endpoints, parent_index, _ = tagged
        box = tuple(endpoints)
        if box not in opened:
            continue
        key = serial, address
        assert line == base["encode"](tagged) and (previous is None or previous < key)
        assert box not in seen
        seen.add(box)
        previous = key
        hashes["incoming"].update(line)
        if parent_index == PARENT or serial in TARGETS or box in selected_boxes:
            assert tagged == targets[serial] and open_boxes[box] == TARGETS[serial]
            ancestry.append({"tagged_row": tagged, "address": TARGETS[serial],
                             "row_sha256": sha256(line).hexdigest(),
                             "combined_ordinal_one_based": len(seen)})
            hashes["selected"].update(line)
        else:
            hashes["retained"].update(line)
    assert seen == opened
    assert [entry["tagged_row"][0] for entry in ancestry] == list(TARGETS)
    digests = {key: digest.hexdigest() for key, digest in hashes.items()}
    assert digests == {"incoming": INPUT_TAGGED, "selected": SELECTED_HASH,
                       "retained": OUTPUT_TAGGED}

    certificate = json.loads(json.dumps(certify(), default=str, allow_nan=False))
    pairs = PARENT121_REPLAY["contact_dimensions"]
    disjointness = {
        "prior_exclusion_pairs": len(selected_boxes) * len(earlier),
        "prior_closed_contacts_by_dimension": pairs(
            (a, b) for a in selected_boxes for b in earlier),
        "retained_pairs": len(selected_boxes) * len(remaining),
        "retained_closed_contacts_by_dimension": pairs(
            (a, b) for a in selected_boxes for b in remaining),
        "selected_pairs": len(selected_boxes) * (len(selected_boxes) - 1) // 2,
        "selected_closed_contacts_by_dimension": pairs(combinations(selected_boxes, 2)),
        "positive_volume_intersections": 0,
        "duplicate_selection_count": 0,
        "cross_intersection_widths": cross_widths,
    }
    transfer = base["stats"](selected_boxes)
    assert transfer["coordinate_volume"] == "5/8796093022208"
    assert transfer["root_fraction"] == "5/1099511627776"
    assert earlier | opened == earlier | selected_boxes | remaining
    opened.difference_update(selected_boxes)
    excluded[LABEL] = selected_boxes
    final = summarize(report, excluded, opened, OUTPUT_TAGGED)
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (
        177430, 34261)
    assert final["closed_residual"]["coordinate_volume"] == "34261/17592186044416"
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transfer, "selected_ordered_tagged_rows_sha256": SELECTED_HASH},
        },
        "additional_certificates": {**report["additional_certificates"], "parent124": certificate},
        "upper_frobenius_parent124": {
            **origin, "open_R116_addresses": sorted(open_boxes.values()), "R116_marker_count": len(markers),
            "ordered_ancestry": ancestry, "stream_digests": digests, "disjointness": disjointness,
            "preexisting_exclusions": [
                {"address": open_boxes[box], "endpoints": box,
                 "pass": next(label for label, boxes in excluded.items() if box in boxes)}
                for box in sorted(already_excluded)
            ],
        },
    }
