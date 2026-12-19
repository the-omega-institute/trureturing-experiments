"""Replay the exact parent-1014 and row-901 transfers on the registered cover."""

from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy

BALANCED = runpy.run_path(str(Path(__file__).with_name("balanced.py")))
root, upper, enclosure, C0, GRID, SCALE, AXES, FAMILY = (
    BALANCED[name] for name in ("root", "upper", "enclosure", "C0", "GRID", "SCALE", "AXES", "FAMILY")
)
PARENT = 1014
SLAB = (39321600000, 39424000000, 113459200000, 113664000000, 135884800000, 135987200000)
ROW = [901, "", [38092800000, 38118400000, 130662400000, 130713600000,
                 156748800000, 156774400000], 240, FAMILY]
ANGLE = "R131_principal_angle_covariance_parent1014"
SIGNED = "R130_row901_lower_compression"
# Regions from the certified ordered residual receipts, in replay order.
RECTANGLES = {
    "R126": (37683200000, 41676800000, 116940800000, 119398400000, 140083200000, 144179200000),
    "R127": (37683200000, 41676800000, 111820800000, 115507200000, 136985600000, 139033600000),
    "R128": (39065600000, 43161600000, 118374400000, 125184000000, 144588800000, 147046400000),
}


def new_cost_margin(data, deficit_index, mismatch_index, skew_index):
    tl, th, rl, rh, dl, dh, hl, kl, qhi, eps, f_lo = data
    dlo, u = qhi * deficit_index / 10, qhi * (deficit_index + 1) / 10
    flo, fhi = Q(mismatch_index, 10), Q(mismatch_index + 1, 10)
    residual = (1 - flo) * eps
    ell_hi = residual * (skew_index + 1) / 10
    rest = residual * (10 - skew_index) / 10

    pj, il, ih, bl, bh = root(1 - u), root(1 - rh), upper(1 - rl), root(tl), upper(th)
    wb, wi = 1 - pj * bl, 1 - pj * il
    b1, b2 = pj * bl - upper(u * dh), 1 - bh - upper(u * dh)
    i1, i2 = pj * il - upper(u * rh), 1 - upper((1 - u) * (1 - rl)) - upper(u * rh)
    assert min(b1, b2, i1, i2) > 0
    mu_b, mu_i = b1 * b2, i1 * i2
    rho_i, rho_b = (rl + 1 - ih) / 2, (dl + 1 - bh) / 2
    gamma_i, gamma_b = il * (1 - ih) / 2, bl * (1 - bh) / 2
    defect = max(1 / (4 * root(rho_i * rho_b)), 1 / (4 * root(gamma_i * gamma_b)))

    star_lo = root(dl * rl)
    m = fhi * min(eps / f_lo, eps / (eps + hl))
    assert 0 <= m < 1 and 0 < star_lo and 0 <= ell_hi < 2 and 0 <= u < 1
    z, sqrt_m, w = upper(fhi * eps / (2 * star_lo)), upper(m), root(1 - m)
    cross = min(rest / (2 * root(mu_b * mu_i)), upper(m * rest / mu_b))
    sym = (defect * rest + cross + sqrt_m * z) / w
    skew = (defect * rest + cross + (1 + sqrt_m) * z) / w
    tail_sq = 1 - max(1 / (2 * rho_b), 1 / (2 * gamma_b), 1 / mu_b) * rest
    tail_sq -= z*z + sym*sym + skew*skew
    assert tail_sq > 0

    c = root((1 - upper(th * (1 - rl)) + star_lo) / 2)
    e = upper((1 - root(tl * (1 - rh)) - star_lo) / 2)
    g = min(Q(1), root(dl * tail_sq),
            c*w - e*z - ((upper(dh) - root(rl))*sqrt_m + upper(dh)*sym) / 2)
    g -= upper((e*z)**2 + dh*sym**2)
    assert 0 < g <= 1
    y = upper(min(max(wb / mu_b, wi / mu_i) * rest,
                  wb * rest / mu_b + wi * min(m, rest / mu_i)))
    a = upper(ell_hi)
    angle_unclipped = (a*g + y*upper(g*g + (y*y-a*a)/2))/(g*g+y*y/2) if a*a < 2*g*g else None
    tau = min(Q(2), angle_unclipped**2) if angle_unclipped is not None else Q(2)
    # Retain the negative y_actual^2 term using a rational majorant for the angle constraint.
    # For q=y_actual^2, Young's inequality gives tau <= (A+B*q)/(g*g+B*q/2).
    slack = (1 - ell_hi/2)
    budget = ell_hi + slack*tau
    if y > 0 and a > 0:
        eta = y/a
        A, B = (1+eta)*a*a, 1+1/eta
        den = g*g+B*y*y/2
        # Sufficient monotonicity of (A+B*q)/(g*g+B*q/2)-q (0 <= q <= y^2).
        if B*(g*g-A/2) >= den*den:
            budget = min(budget, ell_hi + (A+B*y*y)/den - y*y)
    assert budget >= 0
    # Each diagonal minor absorbs H_jj^2 into its left side.
    trace = upper(u*(1-u/2)*budget)
    covariance = upper((qhi - dlo) * (1 - kl - C0 + u + rest))
    b_lo, b_hi = root(tl * (1 - tl)), upper(th * (1 - th))
    delta = upper(rh * (1 - rh)) - b_lo
    assert delta >= 0
    margin = b_lo * root(tail_sq) - delta * sqrt_m - b_hi * sym - trace - covariance
    old_tau = ((a+y)/g)**2
    assert tau <= min(Q(2),old_tau)
    return margin, tau, old_tau


def certify_angle(encode):
    data, scalar = enclosure(SLAB)
    ledger = sha256()
    minimum = None
    for index in product(range(10), repeat=3):
        margin, _, _ = new_cost_margin(data, *index)
        assert margin > 0, (index, margin)
        ledger.update(encode([index, str(margin)]))
        candidate = (margin, index)
        minimum = candidate if minimum is None else min(minimum, candidate)
    margin, index = minimum
    scaled = SCALE * margin
    digest = ledger.hexdigest()
    assert digest == "cfcf9537db2a13cf0951ea0740c02ff116fd48ba2d1fc93f5a87a5e52611df21"
    return {"scalar": scalar, "cost_bands": 1000, "ledger_sha256": digest,
            "minimum_index": list(index), "minimum_exact": str(margin),
            "minimum_bracket_1e12": [scaled.__floor__(), scaled.__ceil__()]}


def certify_row901():
    sl,sh,tl,th,rl,rh = (Q(x,GRID) for x in ROW[2])
    dl,dh = 1-th,1-tl
    hl,hh = Q(3,1000)+3*sl**2,Q(3,1000)+3*sh**2
    pil,pih,pbl,pbh = root(1-rh),upper(1-rl),root(tl),upper(th)
    assert 0 < tl < th < rl < rh < dl and rh < Q(1,2)
    deriv_r = root(dl/rh)+root(tl/(1-rl))
    deriv_t = root(rl/dh)+root((1-rh)/th)
    assert deriv_r > 2 and deriv_t > 2
    star = root(dl*rl)
    f_lo = star-upper(th*(1-rl))-rl+th
    f_hi = upper(dh*rh)-root(tl*(1-rh))-rh+tl
    eps = f_hi-hl
    u = 2*th-rl-hl-C0
    assert 0 < hh < f_lo < f_hi and 0 < eps < 2 and 0 < u < tl
    jp = root(1-u)
    ub,ui = upper(u*dh),upper(u*rh)
    factors = (jp*pbl-ub,1-pbh-ub,jp*pil-ui,1-upper((1-u)*(1-rl))-ui)
    assert min(factors)>0
    mu_b,mu_i = factors[0]*factors[1],factors[2]*factors[3]
    rhoi,rhob = (rl+1-pih)/2,(dl+1-pbh)/2
    gi,gb = pil*(1-pih)/2,pbl*(1-pbh)/2
    assert min(rhoi,rhob,gi,gb,star)>0 and 2*star>f_hi
    m = eps/f_lo
    z2 = eps/(2*star)
    assert 0 < m < 1
    w = root(1-m)
    T0 = 1-m-z2-eps*max(1/(2*rhob),1/(2*gb),1/mu_b)
    assert 0<T0<1 and w>0
    c = root((1-upper(th*(1-rl))+star)/2)
    e = upper((1-root(tl*(1-rh))-star)/2)
    a = c*w-e*upper(z2)
    assert 0<a<1
    sym_error = (eps*max(1/(4*root(rhoi*rhob)),1/(4*root(gi*gb)))+
                 min(eps/(2*root(mu_b*mu_i)),upper(m*eps/mu_b))+
                 upper(m)*upper(z2))/w
    trace_abs = (upper(dh)-root(rl))*upper(m)+upper(dh)*sym_error
    g = min(root(dl*T0),a-trace_abs/2)-upper(e*e*z2+dh*sym_error**2)
    assert 0<g<1
    y = upper(eps*max((1-jp*pbl)/mu_b,(1-jp*pil)/mu_i))
    tau = ((upper(eps)+y)/g)**2
    # Uniform row-901 compression test.
    b_lo,b_hi = root(tl*(1-tl)),upper(th*(1-th))
    delta_lo = root(rl*(1-rl))-b_hi
    delta_hi = upper(rh*(1-rh))-b_lo
    assert 0 < delta_lo <= delta_hi
    retained = b_lo*root(T0)-delta_hi*upper(m)-b_hi*sym_error
    X = eps+tau-y*y
    A = 1-2*tl+rh-C0+eps
    A_lower = 1-2*th+rl-C0
    assert A_lower>0
    Q0,A0,X0,T_floor = Q(94101,10**6),Q(854886,10**6),Q(99,1000),Q(3092,10000)
    assert 0<u<Q0<A0 and 0<A<A0 and 0<X<X0 and retained>T_floor>0
    B = A0-Q0
    coupled = Q0*A0*(1+X0/B)
    margin = T_floor*T_floor-coupled
    assert margin == Q(118954407144983,25359500000000000) > 0
    assert Q(3,10)**2 < coupled < Q(302,1000)**2
    determinant_gap = T_floor - Q(302,1000)
    assert determinant_gap == Q(72,10000)
    return {"retained_trace_floor": str(T_floor), "coupled_squared_upper": str(coupled),
            "strict_squared_gap": str(margin), "determinant_strict_upper": str(-determinant_gap**2)}


def intersection_widths(a, b):
    return tuple(min(a[i + 1], b[i + 1]) - max(a[i], b[i]) for i in AXES)


def family_cover(bundle, base, excluded, opened):
    parent = base["load"](bundle / "r115/remaining.json")["cells"][PARENT]
    assert tuple(parent) == SLAB
    markers, origin = BALANCED["parent_markers"](bundle, PARENT, parent, base)
    open_addresses, prior = {}, {}
    for address, mark, proof in markers:
        box = BALANCED["decode_address"](parent, address)
        assert len(address) == 6 and box not in open_addresses and box not in prior
        if mark == "open":
            assert not proof and box in opened
            open_addresses[box] = address
        else:
            assert mark == "projector-support" and len(proof) == 2 and box in excluded["R116"]
            prior[box] = address
    boxes = open_addresses.keys() | prior.keys()
    assert (len(open_addresses), len(prior)) == (63, 1)
    assert set(open_addresses.values()) | set(prior.values()) == {
        "".join(bits) for bits in product("01", repeat=6)
    }
    assert all(min(intersection_widths(a, b)) <= 0 for a, b in combinations(boxes, 2))
    assert sum(map(base["volume"], boxes)) == base["volume"](SLAB)
    origin.update(full_depth_six_addresses=len(boxes), fixed_r116=[
        {"address": address, "integer_endpoints": box} for box, address in prior.items()
    ], integer_volume=base["volume"](SLAB))
    return open_addresses, origin


def verify_disjointness(excluded, family, covariances):
    # Count shared closed boundaries by dimension.
    prior = set().union(*excluded.values())
    adjacent = {box for box in prior if min(intersection_widths(box, SLAB)) >= 0}
    assert len(adjacent) == 20
    contacts = Counter()
    for box in family:
        contacts.update(BALANCED["contacts"](adjacent, box))
    assert dict(contacts) == {0: 20, 1: 32, 2: 58}
    adjacent_901 = {box for box in prior if min(intersection_widths(box, ROW[2])) >= 0}
    row_contacts = BALANCED["contacts"](adjacent_901, ROW[2])
    regions = {"1014": SLAB, "901": ROW[2], **RECTANGLES, **covariances}
    gaps = {}
    for (a, x), (b, y) in combinations(regions.items(), 2):
        gap = -min(intersection_widths(x, y))
        assert gap > 0, (a, b, gap)
        gaps[f"{a}/{b}"] = gap
    return {"strict_closed_region_gaps": gaps, "interior_overlap_pairs": 0,
            "family_prior_contact_candidates": len(adjacent) * len(family),
            "family_prior_contacts_by_dimension": dict(sorted(contacts.items())),
            "row901_prior_contacts_by_dimension": row_contacts}


def extend(bundle, post512, report, excluded, opened, base, summarize):
    """Transfer whole leaves while preserving the input order of tagged rows."""
    assert report["threshold"] == "19003/1000" and report["grid"] == GRID
    assert report["global_inclusive_threshold"] == "open"
    assert report["partition_sha256"] == "a8f3fc8ecce1648c1cd1b7b6eac22241641ccf762294ff3b1c4da3ffdf8884c5"
    assert sum(len(boxes) for boxes in excluded.values()) + len(opened) == report["partition_leaves"]
    addresses, ancestry = family_cover(bundle, base, excluded, opened)
    covariances = {
        parent: info["r115_parent_endpoints"]
        for parent, info in report["full_parent_overlay"]["parents"].items()
    }
    disjointness = verify_disjointness(excluded, addresses, covariances)
    with gzip.open(bundle / "r116/geometry.json.gz", "rt") as stream:
        geometry = json.load(stream)["remaining"]

    labels = (*RECTANGLES, SIGNED, ANGLE)
    selected = {label: sha256() for label in labels}
    retained = [sha256() for _ in range(len(labels) + 1)]
    transferred = {label: set() for label in labels}
    seen, tagged = set(), set()
    native_angle = sha256()
    family_rows = []
    previous_tag = None
    for line, row in base["residual_rows"](post512):
        serial, late, ends, parent, probe = row
        tag, box = (serial, late), tuple(ends)
        assert previous_tag is None or previous_tag < tag
        previous_tag = tag
        if box not in opened:
            continue
        assert box not in seen and tag not in tagged and line == base["encode"](row)
        seen.add(box)
        tagged.add(tag)
        assert late == "" and probe == FAMILY and geometry[serial] == [ends, parent, probe]
        if box in addresses:
            assert parent == PARENT
            family_rows.append({"tagged_row": row, "address": addresses[box],
                                "row_sha256": sha256(line).hexdigest()})
        else:
            native_angle.update(line)
        hits = [label for label, region in RECTANGLES.items()
                if min(intersection_widths(box, region)) > 0]
        if hits:
            for axis in AXES:
                assert RECTANGLES[hits[0]][axis] <= box[axis] < box[axis + 1] <= RECTANGLES[hits[0]][axis + 1]
        if tag == tuple(ROW[:2]):
            assert row == ROW
            hits.append(SIGNED)
        if box in addresses:
            hits.append(ANGLE)
        assert len(hits) <= 1
        stop = labels.index(hits[0]) + 1 if hits else len(retained)
        for digest in retained[:stop]:
            digest.update(line)
        if hits:
            transferred[hits[0]].add(box)
            selected[hits[0]].update(line)

    assert seen == opened
    assert retained[0].hexdigest() == report["remaining_tagged_rows_sha256"]
    assert transferred[ANGLE] == addresses.keys() and transferred[SIGNED] == {tuple(ROW[2])}
    assert [len(transferred[label]) for label in labels] == [7583, 3343, 6300, 1, 63]
    selected_digests = {label: h.hexdigest() for label, h in selected.items()}
    assert [selected_digests[label] for label in RECTANGLES] == [
        "6febb6d13ade0553eae27eb9b10bec5696e180235432a7002d0b4fa7513bd9d6",
        "9bdd4fec52e4defea312719d5585c2fcf70815d009e060f3dfde4eefae12dd90",
        "96efbd4afcb0c0d2ef07d70a8dac85c1f6533238d87b7442471d6e485d6248e2",
    ]
    assert selected_digests[ANGLE] == "ffd311ff1830a0d743056de920a125db0c2b710f53018f44d8441d633e94c751"
    assert selected_digests[SIGNED] == "ac8573165795153afef2dcc5675a954adebf2d187828d5aeb23e689788aabf5a"
    assert retained[3].hexdigest() == "8fecae17c81f8d609c365d72ed73f7e29856a85da25e6d3fcfd694de4d5d5ca4"
    assert retained[4].hexdigest() == "e725dc8f311995c70f579d408181916d6c5bdc78d83774b6f24b86b3ac41aab9"
    native = summarize(report, {**excluded, ANGLE: transferred[ANGLE]},
                       opened - transferred[ANGLE], native_angle.hexdigest())
    assert native["partition_sha256"] == "07ca804eb4bd1f0c46ca6932c7c4860f1748f74fcbe9782b5c560240f77f5924"
    assert native["remaining_tagged_rows_sha256"] == "c4f2b0e2dbb41139c488b41720b7fe433067b4d28d46ebb31d6e8aae2c47ea2f"

    certificates = {"parent1014": certify_angle(base["encode"]), "row901": certify_row901()}
    stages = {}
    for label, digest in zip(labels, retained[1:], strict=True):
        boxes = transferred[label]
        assert boxes <= opened and label not in excluded
        opened.difference_update(boxes)
        excluded[label] = boxes
        summary = summarize(report, excluded, opened, digest.hexdigest())
        stages[label] = {**summary, "transferred": base["stats"](boxes),
                         "selected_ordered_tagged_rows_sha256": selected_digests[label]}
    return {**report, **summary, "ordered_residual_stages": stages,
            "by_exclusion_pass": {**report["by_exclusion_pass"],
                                  **{label: base["stats"](boxes) for label, boxes in transferred.items()}},
            "principal_angle_family": {**ancestry, "ordered_ancestry": family_rows},
            "standalone_family_after_R130": native,
            "additional_certificates": certificates, "new_transfer_disjointness": disjointness}
