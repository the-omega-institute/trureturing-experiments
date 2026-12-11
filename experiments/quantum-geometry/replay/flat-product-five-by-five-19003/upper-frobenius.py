"""Verify and transfer the three parent-121 leaves after the principal-angle replay."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import runpy

BALANCED = runpy.run_path(str(Path(__file__).with_name("balanced.py")))
root, upper, C0, GRID, SCALE, AXES, FAMILY = (
    BALANCED[name] for name in ("root", "upper", "C0", "GRID", "SCALE", "AXES", "FAMILY")
)
SHIFT = Q(1, 1000)
N = 10
PARENT = 121
LABEL = "R132_upper_frobenius_compression_parent121"
PARENT_BOX = (37785600000, 37888000000, 121241600000, 121446400000, 144076800000, 144179200000)
R116_PARENT_LINE = "42929cc6669c9f6531a95bbb3e84cab6465b9a8b714884c42366416845251b9a"
TARGETS = {531: "100010", 532: "100110", 546: "110100"}
SELECTED_HASH = "e7797230b30298f837245008f4effd350643482e11b23c22b4031aa557dd3ac9"
CANDIDATE_PARTITION = "7807a46cee058473e9337dbd98c2c244af6f66098e5a028af905b1a19855ce70"
CANDIDATE_ROWS = "5596c99985b8a75d6a0fd93c9fd4a472110cd6db294eafcbf1a06f863561795b"


def intervals(box):
    sl, sh, tl, th, rl, rh = (Q(v, GRID) for v in box)
    dl, dh = 1-th, 1-tl
    hl, hh = Q(3, 1000) + 3*sl**2, Q(3, 1000) + 3*sh**2
    kl, kh = 2*tl-rh, 2*th-rl
    assert 0 < sl < sh and 0 < tl < th < rl < rh < min(dl, Q(1, 2))
    dr_guard = root(dl/rh)+root(tl/(1-rl))
    dt_guard = root(rl/dh)+root((1-rh)/th)
    assert min(dr_guard, dt_guard) > 2
    fl = root(dl*rl) - upper(th*(1-rl)) - rl + th
    fh = upper(dh*rh) - root(tl*(1-rh)) - rh + tl
    assert 0 < hl <= hh < fl <= fh
    eps = fh-hl
    upper_a = 1-kl-sl**2+SHIFT
    upper_b = kh-hl-sl**2+SHIFT
    assert upper_a > upper_b > 0 and upper_b < min(rl, tl, Q(1, 2))
    assert fh <= 2*root(dl*rl)
    compression_order_gap = C0-sh**2-eps
    assert compression_order_gap > 0
    return locals()

def band(box, d_band, f_band):
    tl, th, rl, rh, dl, dh, hl, eps, upper_a, upper_b = (
        box[key] for key in ('tl','th','rl','rh','dl','dh','hl','eps','upper_a','upper_b'))
    dlo = upper_b * Q(d_band, N)
    u = upper_b * Q(d_band+1, N)
    flo, fhi = Q(f_band, N), Q(f_band+1, N)
    r_budget = (1-flo)*eps
    m = fhi*eps/(eps+hl)
    assert m < 1
    pi_lo, pi_hi, pb_lo, pb_hi = root(1-rh), upper(1-rl), root(tl), upper(th)
    j_lo = root(1-u)
    b1, b2 = j_lo*pb_lo-upper(u*dh), 1-pb_hi-upper(u*dh)
    i1 = j_lo*pi_lo-upper(u*rh)
    i2 = 1-upper((1-u)*(1-rl))-upper(u*rh)
    assert min(b1, b2, i1, i2) > 0
    mu_b, mu_i = b1*b2, i1*i2
    rho_b, rho_i = (dl+1-pb_hi)/2, (rl+1-pi_hi)/2
    gamma_b, gamma_i = pb_lo*(1-pb_hi)/2, pi_lo*(1-pi_hi)/2
    assert min(rho_b, rho_i, gamma_b, gamma_i) > 0
    star = root(dl*rl)
    z2 = fhi*eps/(2*star)
    z, sqrt_m, w = upper(z2), upper(m), root(1-m)
    defects = r_budget * max(1/(4*root(rho_i*rho_b)), 1/(4*root(gamma_i*gamma_b)))
    cross = min(r_budget/(2*root(mu_b*mu_i)), upper(m*r_budget/mu_b))
    sym = (defects+cross+sqrt_m*z)/w
    tail_sq = 1-m-z2-r_budget*max(1/(2*rho_b),1/(2*gamma_b),1/mu_b)
    assert tail_sq > 0
    c = root((1-pi_hi*pb_hi+star)/2)
    e = upper((1-pi_lo*pb_lo-star)/2)
    minor = c*w-e*z-((upper(dh)-root(rl))*sqrt_m+upper(dh)*sym)/2
    g = min(root(dl*tail_sq), minor)-upper((e*z)**2+dh*sym**2)
    assert 0 < g <= 1
    gamma = max((1-j_lo*pb_lo)/mu_b, (1-j_lo*pi_lo)/mu_i)
    trace_energy = r_budget * (1+(1+gamma)/g**2)
    b_lo, b_hi = root(tl*(1-tl)), upper(th*(1-th))
    delta = upper(rh*(1-rh))-b_lo
    assert delta >= 0
    tail_trace = b_lo*root(tail_sq)-delta*sqrt_m-b_hi*sym
    j_trace = upper(u*trace_energy)
    covariance_cap = upper((upper_a+dlo)*(upper_b-dlo))
    margin = tail_trace-j_trace-covariance_cap
    assert margin > Q(1, 200), (d_band, f_band, margin)
    return dict(d_band=d_band, f_band=f_band, D_hi=u, residual_hi=r_budget,
                g_lo=g, y_squared_per_R_minus_ell_hi=gamma, tail_sq_lo=tail_sq,
                tail_trace_lo=tail_trace, j_trace_hi=j_trace,
                covariance_cap_hi=covariance_cap, margin=margin)

def certify(encode):
    bounds = intervals(PARENT_BOX)
    bands = [band(bounds, d, f) for d, f in product(range(N), repeat=2)]
    digest = sha256()
    for row in bands:
        digest.update(encode({key: str(value) for key, value in row.items()}))
    ledger = digest.hexdigest()
    assert ledger == "23120068a8099ab4de76d551658bf58206416cd73e6a1015c08517922daddb6f"
    minimum = min(bands, key=lambda row: row["margin"])
    scaled = minimum["margin"] * SCALE
    bracket = [scaled.__floor__(), scaled.__ceil__()]
    assert bracket == [6685641849, 6685641850]
    assert (minimum["d_band"], minimum["f_band"]) == (0, 9)
    return {
        "endpoint_enclosures": {key: str(value) if isinstance(value, Q) else value
                                for key, value in bounds.items()},
        "relaxation": str(SHIFT),
        "bands": len(bands),
        "band_records_sha256": ledger,
        "margin_gt": "1/200",
        "minimum_band": {key: str(value) if isinstance(value, Q) else value
                         for key, value in minimum.items()},
        "minimum_margin_bracket_1e12": bracket,
    }


def contact_dimensions(pairs):
    contacts = Counter()
    for first, second in pairs:
        widths = [min(first[axis + 1], second[axis + 1]) - max(first[axis], second[axis])
                  for axis in AXES]
        if min(widths) >= 0:
            contacts[sum(width > 0 for width in widths)] += 1
    assert 3 not in contacts
    return dict(sorted(contacts.items()))


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", GRID, "open")
    assert report["partition_sha256"] == CANDIDATE_PARTITION
    assert report["remaining_tagged_rows_sha256"] == CANDIDATE_ROWS
    assert (report["full_cost_excluded"]["boxes"], len(opened)) == (177416, 34275)

    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == GRID
    parent = parents["cells"][PARENT]
    assert tuple(parent) == PARENT_BOX
    markers, origin = BALANCED["parent_markers"](bundle, PARENT, parent, base)
    assert origin["r116_parent_line_sha256"] == R116_PARENT_LINE
    open_addresses = {address for address, mark, proof in markers if mark == "open" and not proof}
    assert len(open_addresses) == 6 and set(TARGETS.values()) <= open_addresses
    decode = BALANCED["decode_address"]
    targets = {serial: [serial, "", list(decode(parent, address)), PARENT, FAMILY]
               for serial, address in TARGETS.items()}
    selected_boxes = {tuple(row[2]) for row in targets.values()}
    assert {decode(parent, address) for address in open_addresses} & opened == selected_boxes
    previous_closed = set().union(*excluded.values())
    assert selected_boxes <= opened and selected_boxes.isdisjoint(previous_closed)
    assert len(previous_closed) == 177416
    assert LABEL not in excluded

    incoming, selected, retained = sha256(), sha256(), sha256()
    seen, ancestry, prior_tag = set(), [], None
    for line, row in base["residual_rows"](post512):
        serial, late, ends, parent_index, _ = row
        box, tag = tuple(ends), (serial, late)
        if box not in opened:
            continue
        assert prior_tag is None or prior_tag < tag
        prior_tag = tag
        assert box not in seen and line == base["encode"](row)
        seen.add(box)
        incoming.update(line)
        if box in selected_boxes:
            assert row == targets[serial]
            selected.update(line)
            ancestry.append({"tagged_row": row, "address": TARGETS[serial],
                             "row_sha256": sha256(line).hexdigest()})
        else:
            assert parent_index != PARENT and serial not in TARGETS
            retained.update(line)

    assert seen == opened and incoming.hexdigest() == CANDIDATE_ROWS
    assert [entry["tagged_row"][0] for entry in ancestry] == sorted(TARGETS)
    assert selected.hexdigest() == SELECTED_HASH
    assert retained.hexdigest() == "461d71d872eb13fbadc58e640cb6b91369832db113c256f405db0b9aea742aaf"

    remaining = opened - selected_boxes
    disjointness = {
        "reused_prior_leaf_keys": 0,
        "prior_exclusion_pairs": len(selected_boxes) * len(previous_closed),
        "prior_closed_contacts_by_dimension": contact_dimensions(product(selected_boxes, previous_closed)),
        "remaining_pairs": len(selected_boxes) * len(remaining),
        "remaining_closed_contacts_by_dimension": contact_dimensions(product(selected_boxes, remaining)),
        "selected_pairs": 3,
        "selected_closed_contacts_by_dimension": contact_dimensions(combinations(selected_boxes, 2)),
        "positive_volume_intersections": 0,
    }
    certificate = certify(base["encode"])
    opened.difference_update(selected_boxes)
    excluded[LABEL] = selected_boxes
    final = summarize(report, excluded, opened, retained.hexdigest())
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177419, 34272)
    transferred = base["stats"](selected_boxes)
    assert transferred["coordinate_volume"] == "3/17592186044416"
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transferred},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": transferred,
                    "selected_ordered_tagged_rows_sha256": SELECTED_HASH},
        },
        "additional_certificates": {**report["additional_certificates"], "parent121": certificate},
        "upper_frobenius_parent121": {
            **origin, "r116_open_count": len(open_addresses),
            "ordered_ancestry": ancestry, "disjointness": disjointness,
        },
    }
