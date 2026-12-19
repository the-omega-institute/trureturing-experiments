"""Verify the closed boundary leaf and transfer it after parent 121."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import runpy

PARENT_CHECK = runpy.run_path(str(Path(__file__).with_name("upper-frobenius.py")))
check_contacts = PARENT_CHECK["contact_dimensions"]
balanced = PARENT_CHECK["BALANCED"]
LABEL = "R133_boundary_neighbor_row8390"

GRID = 838860800000
ROOT_GRID = 10**12
ETA = Q(3,1000)

def sqrt_floor(x):
    assert x >= 0
    out = Q(isqrt((x.numerator * ROOT_GRID**2)//x.denominator), ROOT_GRID)
    assert out**2 <= x < (out+Q(1,ROOT_GRID))**2
    return out

def sqrt_ceil(x):
    floor = sqrt_floor(x)
    return floor if floor**2 == x else floor+Q(1,ROOT_GRID)

def ticks(x):
    return [(ROOT_GRID*x).__floor__(), (ROOT_GRID*x).__ceil__()]

def coordinate_data(ends, shift):
    sl, sh, tl, th, rl, rh = [Q(endpoint,GRID) for endpoint in ends]
    dl, dh = 1-th, 1-tl
    assert 0 < sl < sh and 0 < tl < th < rl < rh < min(dl,Q(1,2))
    hlo, hhi = ETA+3*sl**2, ETA+3*sh**2
    klo, khi = 2*tl-rh, 2*th-rl
    # Lower bounds on twice F_r+2 and twice 1-F_t, respectively.
    r_guard = sqrt_floor(dl/rh)+sqrt_floor(tl/(1-rl))
    t_guard = sqrt_floor(rl/dh)+sqrt_floor((1-rh)/th)
    assert min(r_guard,t_guard) > 2
    F_lo = sqrt_floor(dl*rl)-sqrt_ceil(th*(1-rl))-rl+th
    F_hi = sqrt_ceil(dh*rh)-sqrt_floor(tl*(1-rh))-rh+tl
    eps = F_hi-hlo
    assert 0 < hlo <= hhi < F_lo <= F_hi
    A_hi, B_hi = 1-klo-sl**2+shift, khi-hlo-sl**2+shift
    assert A_hi > B_hi > 0 and B_hi < min(tl,rl,Q(1,2))
    return locals()

def evaluate_band(box, band):
    Dlo, Dhi, flo, fhi = band
    tl, th, rl, rh, dl, dh, eps, hlo, A_hi, B_hi = [
        box[k] for k in ('tl','th','rl','rh','dl','dh','eps','hlo','A_hi','B_hi')]
    assert 0 <= Dlo < Dhi <= B_hi and 0 <= flo < fhi <= 1
    remaining = (1-flo)*eps
    m = fhi*eps/(hlo+eps)
    pi_lo, pi_hi = sqrt_floor(1-rh), sqrt_ceil(1-rl)
    pb_lo, pb_hi = sqrt_floor(tl), sqrt_ceil(th)
    j_lo = sqrt_floor(1-Dhi)
    B_1, B_2 = j_lo*pb_lo-sqrt_ceil(Dhi*dh), 1-pb_hi-sqrt_ceil(Dhi*dh)
    i_1 = j_lo*pi_lo-sqrt_ceil(Dhi*rh)
    i_2 = 1-sqrt_ceil((1-Dhi)*(1-rl))-sqrt_ceil(Dhi*rh)
    if min(B_1,B_2,i_1,i_2) <= 0:
        return None
    mu_B, mu_i = B_1*B_2, i_1*i_2
    rho_B, rho_i = (dl+1-pb_hi)/2, (rl+1-pi_hi)/2
    gamma_B, gamma_i = pb_lo*(1-pb_hi)/2, pi_lo*(1-pi_hi)/2
    assert min(rho_B,rho_i,gamma_B,gamma_i) > 0
    alpha = sqrt_floor(dl*rl)
    z2 = fhi*eps/(2*alpha)
    z, sqrt_m, omega = sqrt_ceil(z2), sqrt_ceil(m), sqrt_floor(1-m)
    assert omega > 0
    diag_cost = remaining*max(1/(4*sqrt_floor(rho_i*rho_B)),1/(4*sqrt_floor(gamma_i*gamma_B)))
    cross_cost = min(remaining/(2*sqrt_floor(mu_i*mu_B)),sqrt_ceil(m*remaining/mu_B))
    sym = (diag_cost+cross_cost+sqrt_m*z)/omega
    tail_sq = 1-z2-m-remaining*max(1/mu_B,1/(2*rho_B),1/(2*gamma_B))
    if tail_sq <= 0:
        return None
    c = sqrt_floor((1-pi_hi*pb_hi+alpha)/2)
    e = sqrt_ceil((1-pi_lo*pb_lo-alpha)/2)
    minor = c*omega-e*z-((sqrt_ceil(dh)-sqrt_floor(rl))*sqrt_m+sqrt_ceil(dh)*sym)/2
    g = min(minor,sqrt_floor(dl*tail_sq))-sqrt_ceil((e*z)**2+dh*sym**2)
    if g <= 0:
        return None
    assert g <= 1
    G = max((1-j_lo*pi_lo)/mu_i,(1-j_lo*pb_lo)/mu_B)
    b_lo, b_hi = sqrt_floor(tl*(1-tl)), sqrt_ceil(th*(1-th))
    delta = sqrt_ceil(rh*(1-rh))-b_lo
    assert delta >= 0
    tail_trace = b_lo*sqrt_floor(tail_sq)-delta*sqrt_m-b_hi*sym
    inv = 1/g**2
    a, b = 1+inv, G*(inv-1)
    B_squared = G*inv**2
    spectral_cost = (a+b+sqrt_ceil((a-b)**2+4*B_squared))/2
    assert spectral_cost >= max(a,b) and (spectral_cost-a)*(spectral_cost-b) >= B_squared
    j_trace = sqrt_ceil(Dhi*remaining*spectral_cost)
    crude_cost = 1+(1+G)*inv
    crude_j_trace = sqrt_ceil(Dhi*remaining*crude_cost)
    assert spectral_cost < crude_cost and j_trace <= crude_j_trace
    covariance_cap = sqrt_ceil((A_hi+Dlo)*(B_hi-Dlo))
    return dict(band=band, lower_tail_trace=tail_trace, upper_retained_J_trace=j_trace,
                upper_covariance=covariance_cap, margin=tail_trace-j_trace-covariance_cap,
                g_floor=g, mu_i_floor=mu_i, mu_B_floor=mu_B, mixing_multiplier=G,
                spectral_cost_ceil=spectral_cost, crude_cost_upper=crude_cost,
                crude_trace_cap=crude_j_trace, remaining_cost_upper=remaining)

def verify(ends, shift):
    box = coordinate_data(ends,shift)
    lower_margin = Q(1,10**6)
    hermetic_hash = sha256()
    minimum, minimum_crude = None, None
    bins = {}
    def walk(D0,D1,f0,f1,depth):
        nonlocal minimum,minimum_crude
        assert depth <= 22
        row = evaluate_band(box,(D0,D1,f0,f1))
        if row is not None and row['margin'] > lower_margin:
            bins[depth] = bins.get(depth,0)+1
            hermetic_hash.update((json.dumps(row,default=str,separators=(',',':'),sort_keys=True)+'\n').encode())
            if minimum is None or row['margin'] < minimum['margin']:
                minimum = row
            margin_crude = row['lower_tail_trace']-row['crude_trace_cap']-row['upper_covariance']
            if minimum_crude is None or margin_crude < minimum_crude:
                minimum_crude = margin_crude
            return (D1-D0)*(f1-f0)
        if depth % 2 == 0:
            mid = (D0+D1)/2
            return walk(D0,mid,f0,f1,depth+1)+walk(mid,D1,f0,f1,depth+1)
        mid = (f0+f1)/2
        return walk(D0,D1,f0,mid,depth+1)+walk(D0,D1,mid,f1,depth+1)
    covered = walk(Q(0),box['B_hi'],Q(0),Q(1),0)
    assert covered == box['B_hi'] and minimum['margin'] > lower_margin
    return dict(shift=shift, root_grid=ROOT_GRID, coordinate_guards=box,
                strict_arithmetic_margin_gt=lower_margin, number_of_bands=sum(bins.values()),
                bands_by_depth=bins, minimum_band=minimum, margin_ticks=ticks(minimum['margin']),
                crude_method_minimum_ticks_on_same_bands=ticks(minimum_crude),
                exact_band_ledger_sha256=hermetic_hash.hexdigest())

def verify_leaf(ends):
    shift = Q(1,125)
    t_axis = 2
    midpoint, remainder = divmod(ends[t_axis]+ends[t_axis+1],2)
    assert remainder == 0
    left, right = ends[:], ends[:]
    left[t_axis+1] = right[t_axis] = midpoint
    slabs = [verify(box,shift) for box in (left,right)]
    minimum = min(slabs,key=lambda slab: slab['minimum_band']['margin'])
    return dict(ends=ends, shift=shift, t_midpoint_integer=midpoint,
                number_of_bands=sum(slab['number_of_bands'] for slab in slabs),
                minimum_margin_ticks=minimum['margin_ticks'],
                strict_arithmetic_margin_gt=minimum['strict_arithmetic_margin_gt'],
                slabs=slabs)


def intersection_widths(first, second):
    return [min(first[i + 1], second[i + 1]) - max(first[i], second[i]) for i in (0, 2, 4)]


def extend(bundle, post512, report, excluded, opened, base, summarize):
    assert (report["threshold"], report["grid"], report["global_inclusive_threshold"]) == (
        "19003/1000", GRID, "open")
    assert report["partition_sha256"] == "a869898b2f243fbded0da4722034648f2480ff8d98363f7853401668a037e86d"
    after_parent = "461d71d872eb13fbadc58e640cb6b91369832db113c256f405db0b9aea742aaf"
    assert report["remaining_tagged_rows_sha256"] == after_parent
    assert (report["full_cost_excluded"]["boxes"], len(opened)) == (177419, 34272)
    assert LABEL not in excluded
    parents = base["load"](bundle / "r115/remaining.json")
    assert parents["grid"] == GRID
    parent = parents["cells"][1013]
    assert parent == [39321600000, 39424000000, 113459200000, 113664000000,
                      135782400000, 135884800000]
    markers, origin = balanced["parent_markers"](bundle, 1013, parent, base)
    assert origin["r116_parent_line_sha256"] == "e23be99a9f65275c0170de0f60bd1b0da0e8bdca50910f56eddc2f908a3941e1"
    address = "100100"
    assert [address, "open", []] in markers
    leaf = balanced["decode_address"](parent, address)
    assert leaf == (39321600000, 39347200000, 113459200000, 113510400000,
                    135859200000, 135884800000)
    row = [8390, "", list(leaf), 1013, PARENT_CHECK["FAMILY"]]
    row_hash = "1d25b72ab627418c89c38f3af6f9ca645ccfc7d5bbdbfa47746702ec4035be17"

    family = report["principal_angle_family"]
    face_peers = [
        entry for entry in family["ordered_ancestry"]
        if min(widths := intersection_widths(leaf, entry["tagged_row"][2])) == 0
        and sum(width > 0 for width in widths) == 2
    ]
    peer, = face_peers
    assert peer["tagged_row"][0] == 8391 and peer["address"] == "000000"
    assert peer["row_sha256"] == "b33a1cbecb0c61cb54eb6e53d8a6d69feff36c44bb4423d805d7d00a08acd0c2"
    assert intersection_widths(leaf, peer["tagged_row"][2]) == [25600000, 51200000, 0]

    parent_boxes = excluded[PARENT_CHECK["LABEL"]]
    assert len(parent_boxes) == 3 and leaf not in parent_boxes
    assert all(max(leaf[0], box[0]) > min(leaf[1], box[1]) for box in parent_boxes)
    earlier = set().union(*excluded.values())
    assert len(earlier) == sum(map(len, excluded.values())) == 177419
    assert earlier.isdisjoint(opened) and leaf in opened

    # Recover both single-removal streams and the combined stream with one ordered scan.
    hashes = {name: sha256() for name in ("candidate", "parent_only", "boundary_only", "both", "selected")}
    seen, keys, ancestry = set(), set(), []
    candidate_boxes = opened | parent_boxes
    candidate_ordinal = None
    for line, tagged in base["residual_rows"](post512):
        box, key = tuple(tagged[2]), tuple(tagged[:2])
        if box not in candidate_boxes:
            continue
        assert line == base["encode"](tagged) and box not in seen and key not in keys
        assert not ancestry or ancestry[-1] < key
        seen.add(box)
        keys.add(key)
        ancestry.append(key)
        hashes["candidate"].update(line)
        if box not in parent_boxes:
            hashes["parent_only"].update(line)
        if box != leaf:
            hashes["boundary_only"].update(line)
        if box == leaf:
            assert tagged == row and sha256(line).hexdigest() == row_hash
            candidate_ordinal = len(seen)
        if box in parent_boxes or box == leaf:
            hashes["selected"].update(line)
        else:
            hashes["both"].update(line)
    assert seen == candidate_boxes and candidate_ordinal == 5892
    digests = {name: digest.hexdigest() for name, digest in hashes.items()}
    assert digests["candidate"] == PARENT_CHECK["CANDIDATE_ROWS"]
    assert digests["parent_only"] == after_parent
    assert digests["boundary_only"] == "93669bfce24d5d31c700d98f599f9a49b01e60682c58f2e547524367b2e958f3"

    certificate = verify_leaf(list(leaf))
    assert certificate["number_of_bands"] == 103
    assert certificate["minimum_margin_ticks"] == [5222309, 5222310]
    assert [slab["exact_band_ledger_sha256"] for slab in certificate["slabs"]] == [
        "8e14c3977a2e1831f5f60c9357463a3194a5c7f64b3e256d82c258a0b13f2121",
        "26a473cc079a013b21b1568a57b953c5e59fd5e2f7f8aa3f7198ed42cc8d40ab",
    ]
    certificate = json.loads(json.dumps(certificate, default=str, allow_nan=False))
    opened.remove(leaf)
    excluded[LABEL] = {leaf}
    volumes = base["stats"]({leaf})
    assert volumes["coordinate_volume"] == "1/17592186044416"
    disjointness = {
        "prior_exclusion_pairs": len(earlier),
        "prior_closed_contacts_by_dimension": check_contacts((leaf, box) for box in earlier),
        "remaining_pairs": len(opened),
        "remaining_closed_contacts_by_dimension": check_contacts((leaf, box) for box in opened),
        "parent121_pairs": len(parent_boxes),
        "parent121_closed_contacts_by_dimension": check_contacts((leaf, box) for box in parent_boxes),
        "positive_volume_intersections": 0,
        "duplicate_selection_count": 0,
    }
    final = summarize(report, excluded, opened, digests["both"])
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177420, 34271)
    assert final["closed_residual"]["coordinate_volume"] == "34271/17592186044416"
    return {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: volumes},
        "ordered_residual_stages": {
            **report["ordered_residual_stages"],
            LABEL: {**final, "transferred": volumes, "selected_ordered_tagged_rows_sha256": row_hash},
        },
        "additional_certificates": {**report["additional_certificates"], "row8390": certificate},
        "boundary_neighbor_row8390": {
            **origin, "tagged_row": row, "address": address, "row_sha256": row_hash,
            "principal_angle_ordinal_one_based": candidate_ordinal, "face_peer": peer,
            "disjointness": disjointness, "stream_digests": digests,
        },
    }
