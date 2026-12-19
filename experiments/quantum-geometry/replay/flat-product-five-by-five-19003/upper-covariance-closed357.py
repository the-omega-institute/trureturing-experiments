"""Replay the fixed R148 closed 357-cell exclusion after tag 53420."""

from fractions import Fraction as Q
from hashlib import file_digest, sha256
from itertools import pairwise
import json
from math import prod
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GRID, SCALE = 838860800000, 10**12
AXES = (0, 2, 4)
SHIFT = Q(1, 80)
LABEL = "R148_upper_covariance_closed357"
PREDECESSOR = "R147_upper_covariance_tag53420"
OUT_OF_SCOPE = {49179, 52768, 53420}
HULL = [42188800000, 43443200000, 120832000000, 128256000000, 149888000000, 158515200000]
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
PLAN_SHA = "e3e5405941eff327f7d082471f1ffe26d65bb6516490a18ace3d74922c3800f8"
BAND_SHA = "acf21b1b473f40dffb9e34d5991334381c1bd45e1ccf2fd7a82251bebaa29c8e"
PROJECTION_SHA = "a2f550a35b37fbedfdc7ca4ae316dd0cb322ba28fa99c8158f2eb3c883345fd8"
PARENT129_SHA = "6cc464bc1ec99c4c7189758ed6c2826bad120b4ec0600fe2a06c884580f35442"
NEIGHBORHOOD_SHA = "d675d7cfe74b1408ed0d004fef566ce867e213315fc733472c4b27f51ee990cd"
SELECTED_SHA = "ae00e86f1428afe9cfc77053b77895ef4e4f994b4c133a97637529f7ec48d28c"
SELECTED_ENDPOINT_SHA = "98377e2751abe25a8ad4b8935c697c39fa46657f443f54c08febf99be3d06a2a"
TAG52768_SHA = "c3ccbaf01e839fe6f3304f721fcc3c3def725fb5b5054a55b7c3960aa91944c3"
INPUT = {
    "partition_sha256": "664d55bd679fc2b3174ce3cc7adfffdab995a823bd310bdb065e62350dc74f28",
    "excluded_endpoints_sha256": "d6251bc161fe61ebab3ee12eb3e095cef464bd7fcef0e1627d631b5ec4b49df3",
    "remaining_endpoints_sha256": "54ba9497727671b4039420c1e05905de520d81634063a5352464520efd2d8c7c",
    "remaining_tagged_rows_sha256": "925256e1fb44d31d17242b14192ecd18f5d3bc9e8ea6ba817ae4c9477ca17054",
}


def encode(value):
    return (json.dumps(value, default=str, sort_keys=True, separators=(',', ':'), allow_nan=False)+'\n').encode()

def overlaps(a, b):
    return all(max(a[i], b[i]) <= min(a[i+1], b[i+1]) for i in AXES)

def contains(a, b):
    return all(a[i] <= b[i] <= b[i+1] <= a[i+1] for i in AXES)

def hull(rows):
    return [(min if i % 2 == 0 else max)(row[2][i] for row in rows) for i in range(6)]

def coords(kernel, box):
    c=kernel['coordinates'](box)
    A = 1-2*c['th']+c['rl']-c['sl']**2+kernel['coordinates'].__globals__['SHIFT']
    assert A > c['B'] and 1-2*c['th']+c['rl']-c['sh']**2+kernel['coordinates'].__globals__['SHIFT'] > 0
    c['A'] = A
    return c

def split_geometry(kernel, c, Dhi, flo, fhi, chi_lo, chi_hi):
    lo, hi = kernel['lower_sqrt'], kernel['upper_sqrt']
    R = (1-flo)*c['eps_hi']
    M = fhi*c['eps_hi']/(c['eps_hi']+c['hlo'])
    Z = fhi*c['eps_hi']/(2*c['alpha'])
    assert M>=2*Z
    m0 = (1-chi_lo)*M
    m1 = m0+chi_lo*Z
    m2 = m0+2*chi_lo*Z
    z2 = chi_hi*Z
    sm0,sm1,sz,om = hi(m0),hi(m1),hi(z2),lo(1-m1)
    assert om>0 and c['dl']>c['rh']
    p_min = lo(1-Dhi)
    ir,br = hi(Dhi*c['rh']),hi(Dhi*c['dh'])
    i1 = p_min*c['pi_lo']-ir
    i2 = 1-hi((1-Dhi)*(1-c['rl']))-ir
    b1 = p_min*c['pb_lo']-br
    b2 = 1-c['pb_hi']-br
    assert min(i1,i2,b1,b2)>0
    mui,mub = i1*i2,b1*b2
    defects = R*max(1/(4*lo(c['rho_i']*c['rho_b'])),1/(4*lo(c['gamma_i']*c['gamma_b'])))
    cross = min(R/(2*lo(mui*mub)),hi(m0*R/mub))
    sym = (defects+cross+sm1*sz)/om
    T = 1-m2-R*max(1/mub,1/(2*c['rho_b']),1/(2*c['gamma_b']))
    assert T>0
    center = c['c_lo']*om-c['e_hi']*sz-((hi(c['dh'])-lo(c['rl']))*sm0+hi(c['dh'])*sym)/2
    g = min(center,lo(c['dl']*T))-hi((c['e_hi']*sz)**2+c['dh']*sym**2)
    assert 0<g<=1
    floor = c['bt_lo']*lo(T)-c['delta_hi']*sm0-c['bt_hi']*sym
    G = max((1-p_min*c['pi_lo'])/mui,(1-p_min*c['pb_lo'])/mub)
    V = R*(1+(1+G)/g**2)
    assert floor>0 and V>0
    return dict(floor=floor,V=V,T=T,g=g,i1=i1,i2=i2,b1=b1,b2=b2,om=om)

ORDER = (1, 2, 0)
TARGET = Q(1, 10**8)

def verified_bands(leaves, B):
    # A full binary tree gives a closed cover by adjoining midpoint halves.
    assert leaves and leaves == sorted(set(leaves))
    assert all(len(address) <= 21 and set(address) <= {'0','1'} for address in leaves)
    assert all(not b.startswith(a) for a, b in pairwise(leaves))
    assert sum(Q(1, 2**len(address)) for address in leaves) == 1
    for address in leaves:
        box = [Q(0), B, Q(0), Q(1), Q(0), Q(1)]
        for depth, bit in enumerate(address):
            axis = 2*ORDER[depth%3]
            midpoint = (box[axis]+box[axis+1])/2
            box[axis if bit=='1' else axis+1] = midpoint
        yield address, box

def verify_cover(rows, outside):
    """Replay the original R148 coordinate boxes and closed binary bands."""
    plan_path = HERE / "upper-covariance-closed357-plan.json"
    raw_plan = plan_path.read_bytes()
    assert sha256(raw_plan).hexdigest() == PLAN_SHA
    plan = json.loads(raw_plan)
    kernel_path = HERE / "upper-covariance-parent129-certificate.py"
    with kernel_path.open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == KERNEL_SHA
    kernel = runpy.run_path(str(kernel_path))
    assert (kernel["GRID"], kernel["SCALE"], kernel["SHIFT"]) == (GRID, SCALE, Q(1, 125))
    kernel["coordinates"].__globals__["SHIFT"] = SHIFT
    by_tag = {r[0]:r for r in rows}
    assert len(by_tag) == 357
    seen = set()
    digest = sha256()
    summaries = []
    global_worst = None
    total_bands = 0
    for block, entry in enumerate(plan):
        assert set(entry) == {'box','tags','leaves'}
        box,tags,leaves = [entry[key] for key in ('box','tags','leaves')]
        assert tags == sorted(set(tags)) and seen.isdisjoint(tags)
        originals = [by_tag[tag] for tag in tags]
        assert hull(originals) == box and all(contains(box,row[2]) for row in originals)
        assert not any(all(max(box[i], row[2][i]) < min(box[i+1], row[2][i+1]) for i in AXES) for row in outside)
        seen.update(tags)
        c = coords(kernel,box)
        A, B = c['A'], c['B']
        # A box can overbound the R147 cellwise U, but the geometry is valid
        # independently through the enclosing box's B on the entire parameter cover.
        assert 0<B<min(c['tl'],c['rl'],Q(1,2))
        upper = kernel['upper_sqrt']
        worst = None
        volume = Q(0)
        for address, band in verified_bands(leaves,B):
            dl,dh,fl,fh,cl,ch = band
            volume += prod(band[i+1]-band[i] for i in AXES)
            geo = split_geometry(kernel,c,dh,fl,fh,cl,ch)
            V = geo['V']
            mid = (dl+dh)/2
            qmid = (A+mid)*(B-mid)
            p = upper(qmid)
            assert qmid>0 and p>0 and p*p>=qmid
            slope = (A-B+2*mid)/(2*p)
            assert slope>0
            intercept = (p+qmid/p)/2+slope*mid
            critical = min(dh,max(dl,V/(4*slope**2)))
            linear = intercept-slope*critical
            upper_cap = linear + upper(V*critical)
            margin = geo['floor'] - upper_cap
            residual = geo['floor'] - linear - TARGET
            assert margin>TARGET and residual>0 and residual**2>V*critical
            record = dict(block=block, address=address, band=band, A=A, B=B, geometry=geo,
                          tangent_root=p, slope=slope, intercept=intercept, critical=critical,
                          upper_cap=upper_cap, margin=margin, squared_surplus=residual**2-V*critical)
            digest.update(encode(record))
            if worst is None or margin < worst['margin']:
                worst = record
            if global_worst is None or margin < global_worst['margin']:
                global_worst = record
        assert volume==B and worst is not None
        summaries.append(dict(block=block, box=box, row_count=len(tags), band_count=len(leaves),
                              max_depth=max(map(len,leaves)), A=A,B=B, margin_ticks=kernel['bracket'](worst['margin']),
                              worst_address=worst['address']))
        total_bands += len(leaves)
    assert seen==set(by_tag) and seen.isdisjoint(OUT_OF_SCOPE)
    assert len(plan)==14 and total_bands==764 and global_worst is not None
    worst_ticks = kernel['bracket'](global_worst['margin'])
    assert worst_ticks == [439090,439091]
    assert digest.hexdigest() == BAND_SHA
    return json.loads(encode(dict(
        coupled_shift=SHIFT, local_target_score=Q(19003, 1000), tick_scale=SCALE,
        minimum_margin_ticks=worst_ticks, global_worst=global_worst,
        count_of_coordinate_blocks=len(plan), closed_parameter_boxes=total_bands,
        exact_band_stream_sha256=BAND_SHA, plan_sha256=PLAN_SHA, block_summaries=summaries,
        cells_proved=len(seen), first_unresolved_subbox=None,
    )))


def source_memberships(bundle, post512, report, excluded, opened, base):
    """Reconstruct the parent129, post-558, and post-53420 ordered streams."""
    later_labels = (
        "R137_upper_rayleigh_tag542", "R139_upper_rayleigh_tag557",
        "R143_upper_covariance_ten_cells", "R141_upper_rayleigh_tag558",
        "R146_upper_covariance_tag49179", PREDECESSOR,
    )
    post558 = opened | excluded[later_labels[-2]] | excluded[later_labels[-1]]
    parent129 = post558.union(*(excluded[label] for label in later_labels[:-2]))
    assert tuple(map(len, (parent129, post558, opened))) == (34254, 34241, 34239)
    parent129_hash, post558_hash, incoming_hash, retained_hash = (sha256() for _ in range(4))
    neighborhood_hash, selected_hash, selected_endpoints = (sha256() for _ in range(3))
    seen_boxes, neighborhood, selected = set(), {}, []
    first_retained = previous = None
    incoming_bytes = selected_bytes = 0
    for raw, row in base["residual_rows"](post512):
        tag, suffix, coords, _, family = row
        box = tuple(coords)
        if box not in parent129:
            continue
        assert suffix == "" and family == base["PROBE"] and raw == base["encode"](row)
        assert previous is None or previous < tag
        previous = tag
        assert box not in seen_boxes
        seen_boxes.add(box)
        parent129_hash.update(raw)
        if box in post558:
            post558_hash.update(raw)
            if overlaps(box, HULL):
                assert contains(HULL, box)
                assert tuple(box[i+1]-box[i] for i in AXES) == (25600000, 51200000, 25600000)
                neighborhood[tag] = raw, row
                neighborhood_hash.update(raw)
        if box not in opened:
            continue
        incoming_hash.update(raw)
        incoming_bytes += len(raw)
        if tag in neighborhood and tag not in OUT_OF_SCOPE:
            selected.append(row)
            selected_hash.update(raw)
            selected_endpoints.update(base["encode"](box))
            selected_bytes += len(raw)
        else:
            retained_hash.update(raw)
            if first_retained is None:
                first_retained = list(row[:2])

    assert seen_boxes == parent129
    assert parent129_hash.hexdigest() == PARENT129_SHA
    assert report["ordered_residual_stages"]["R136_upper_covariance_parent129"][
        "remaining_tagged_rows_sha256"] == PARENT129_SHA
    assert post558_hash.hexdigest() == "d77e10b59ab15ef08e0c6f5ff96726dda0df7cdb8d508f59a3a998eca4da3418"
    assert incoming_hash.hexdigest() == INPUT["remaining_tagged_rows_sha256"]
    assert incoming_bytes == 4198476 and first_retained == [559, ""]
    assert len(neighborhood) == 360 and neighborhood_hash.hexdigest() == NEIGHBORHOOD_SHA
    assert OUT_OF_SCOPE <= neighborhood.keys()
    assert len(selected) == 357 and len({r[0] for r in selected}) == 357
    assert selected_hash.hexdigest() == SELECTED_SHA
    assert selected_endpoints.hexdigest() == SELECTED_ENDPOINT_SHA
    outside = [neighborhood[tag][1] for tag in sorted(OUT_OF_SCOPE)]
    for tag in (49179, 53420):
        _, row = neighborhood[tag]
        assert row == report[f"upper_covariance_tag{tag}"]["tagged_row"]
        assert tuple(row[2]) in excluded[later_labels[-2 if tag == 49179 else -1]]
    raw52768, row52768 = neighborhood[52768]
    assert sha256(raw52768).hexdigest() == TAG52768_SHA and tuple(row52768[2]) in opened
    projection = bundle / "projection/remaining.jsonl.gz"
    with projection.open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == PROJECTION_SHA
    original = set()
    for raw, row in base["residual_rows"](projection):
        key = row[0]
        if key in neighborhood:
            assert (raw, row) == neighborhood[key] and key not in original
            original.add(key)
    assert original == neighborhood.keys()
    return selected, outside, retained_hash.hexdigest(), {
        "parent129_tagged_rows_sha256": PARENT129_SHA,
        "post558_tagged_rows_sha256": post558_hash.hexdigest(),
        "post53420_tagged_rows_sha256": incoming_hash.hexdigest(),
        "post558_neighborhood_tagged_rows_sha256": NEIGHBORHOOD_SHA,
        "original_projection_stream_sha256": PROJECTION_SHA,
        "original_projection_exact_matches": len(original),
        "post53420_neighborhood_count": 358,
        "outside_transfer_rows": outside,
        "first_retained_tag": first_retained,
        "selected_ordered_tagged_rows_sha256": SELECTED_SHA,
        "selected_ordered_endpoints_sha256": SELECTED_ENDPOINT_SHA,
        "stream_bytes": {"incoming": incoming_bytes, "selected": selected_bytes,
                         "retained": incoming_bytes-selected_bytes},
    }


def extend(bundle, post512, report, excluded, opened, base, summarize):
    """Move the certified whole leaves through the native partition ledger."""
    assert __debug__
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    fields = (*INPUT, "full_cost_excluded", "closed_residual")
    predecessor = report["ordered_residual_stages"][PREDECESSOR]
    assert all(report[key] == predecessor[key] for key in fields)
    assert all(report[key] == value for key, value in INPUT.items())
    assert report["additional_certificates"]["tag53420"]["shift"] == str(SHIFT)
    assert LABEL not in excluded and LABEL not in report["ordered_residual_stages"]
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177452
    assert prior.isdisjoint(opened) and len(opened) == 34239
    assert summarize(report, excluded, opened, INPUT["remaining_tagged_rows_sha256"]) == {
        key: report[key] for key in fields}
    rows, outside, retained_hash, membership = source_memberships(
        bundle, post512, report, excluded, opened, base)
    arithmetic = verify_cover(rows, outside)

    moved = {tuple(row[2]) for row in rows}
    assert len(moved) == 357 and moved <= opened
    next_opened = opened - moved
    next_excluded = {**excluded, LABEL: moved}
    updated = prior | moved
    assert not updated & next_opened
    all_leaves = prior | opened
    assert updated | next_opened == all_leaves and len(all_leaves) == 211691
    assert opened - next_opened == updated - prior == moved
    transfer = base["stats"](moved)
    assert transfer == dict(boxes=357, integer_volume=11978932224000000000000000,
                            coordinate_volume="357/17592186044416", root_fraction="357/2199023255552")
    final = summarize(report, next_excluded, next_opened, retained_hash)
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177809, 33882)
    for field in ("boxes", "integer_volume", "coordinate_volume", "root_fraction"):
        assert Q(final["full_cost_excluded"][field]) - Q(report["full_cost_excluded"][field]) == Q(transfer[field])
        assert Q(report["closed_residual"][field]) - Q(final["closed_residual"][field]) == Q(transfer[field])
    assert final["closed_residual"]["hull"] == report["closed_residual"]["hull"]

    result = {**report, **final,
              "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
              "ordered_residual_stages": {**report["ordered_residual_stages"], LABEL: {
                  **final, "transferred": transfer, "predecessor_partition_sha256": INPUT["partition_sha256"],
                  "selected_ordered_tagged_rows_sha256": SELECTED_SHA,
                  "unchanged_leaf_endpoints_sha256": base["endpoint_digest"](all_leaves)}},
              "additional_certificates": {**report["additional_certificates"], "closed357": arithmetic},
              "upper_covariance_closed357": {**membership, "tagged_rows": rows}}
    opened.difference_update(moved)
    excluded[LABEL] = moved
    return result
