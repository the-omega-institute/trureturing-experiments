"""Transfer the one closed tag903 leaf after the tag34466 stage."""

from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations, pairwise, product
import json
from math import prod
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
AXES = (0, 2, 4)
GRID, TICKS = 838860800000, 10**12
BOX = (38092800000, 38118400000, 130662400000, 130713600000, 156800000000, 156825600000)
BOX_902 = (*BOX[:4], 156774400000, BOX[4])
FAMILY = "R115_open_original_probe_1"
ROW = [903, "", list(BOX), 241, FAMILY]
ROW_902 = [902, "", list(BOX_902), 241, FAMILY]
ROW_SHA = "ebeaf81e0d5a9b218f77c1b6994e60ff6759dbf64332bc5314dafc0cd13ed3d4"
ROW_902_SHA = "5226f137959b66db521ab1f90649284bd0c5b58c21436571c5476f70d7e83b8e"
PARENT_SHA = "2d6b5d45e4c8104e18441e583e9eb60620ffe335f5e5c0467c392f6d4970af5a"
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
PREDECESSOR = "R151_lower_covariance_tag34466"
LABEL = "R154_physical_tag903"
INPUT = {
    "partition_sha256": "c2f029985734c4360206643b07d658ca97644bb91957fdbed02fbfa871d24b6c",
    "excluded_endpoints_sha256": "aa73b8e1b07c0e7c2a8c8dd67cc7e4c535c7f3c8f1ab10ce84d9bf0b715bd1bc",
    "remaining_endpoints_sha256": "1e61c339b0affc5c5efeebb4fe4470da1d0aaa78a11f25df3b02b5de3ceab9cc",
    "remaining_tagged_rows_sha256": "32e72e4996c6ba4077e2a4e077b759c88afc796a9f4c895f42bb245e09186294",
}
OUTPUT = {
    "partition_sha256": "030e3939b2394897b39d7ffce879039485b33a55ca7a93617591d2cdb3d87ab5",
    "excluded_endpoints_sha256": "9adfaaed8652b8b947034dcba39b92bc89ca00839448249d8e7b6931e57f4709",
    "remaining_endpoints_sha256": "179b2ef14df6f6ca636e1ce1fd915e0588837d2180df4e856a12b949d3eb6534",
    "remaining_tagged_rows_sha256": "1eb362dcc7bb823e51084adb5a059adf2f26644bacdee0caef4d7d3b08487990",
}

def encode(value):
    return (json.dumps(value, default=str, separators=(",", ":"), sort_keys=True,
                       allow_nan=False) + "\n").encode()


def width(a, b):
    return [min(a[i+1], b[i+1]) - max(a[i], b[i]) for i in AXES]


def volume(box):
    return prod(box[i+1] - box[i] for i in AXES)


def ancestry(bundle, base, split, opened, excluded, expected):
    source = bundle / "r115/remaining.json"
    data = base["load"](source)
    assert data["grid"] == GRID
    parent = data["cells"][241]
    assert parent == [38092800000, 38195200000, 130662400000, 130867200000, 156774400000, 156876800000]
    steps = [(parent[i+1]-parent[i])//4 for i in AXES]
    offsets = [divmod(BOX[i]-parent[i], step) for i, step in zip(AXES, steps)]
    assert offsets == [(0, 0), (0, 0), (1, 0)]
    assert all(parent[i+1]-parent[i] == 4*step == 4*(BOX[i+1]-BOX[i])
               for i, step in zip(AXES, steps))
    with gzip.open(bundle / "r116/certificate.jsonl.gz", "rb") as file:
        assert json.loads(next(file)) == dict(depth=6, eta="3/1000", grid=GRID,
                                             source_sha256=base["describe"](source)["sha256"])
        start = file.tell()
        for _ in range(241):
            start += len(next(file))
        raw = next(file)
    assert sha256(raw).hexdigest() == PARENT_SHA
    index, markers = json.loads(raw)
    assert index == 241 and len(markers) == 32
    addresses = [address for address, _, _ in markers]
    assert addresses == sorted(set(addresses))
    assert all(not b.startswith(a) for a, b in pairwise(addresses))
    leaves = [split(parent, address) for address in addresses]
    assert sum(map(volume, leaves)) == volume(parent)
    assert all(min(width(a,b)) <= 0 for a,b in combinations(leaves,2))
    for box, (address, mark, proof) in zip(leaves, markers, strict=True):
        assert box in opened or box in excluded
        if box in expected:
            assert (address, mark, proof) == (expected[box], "open", [])
        if mark != "open":
            assert box in excluded
    assert set(expected) <= set(leaves)
    return dict(parent=241, parent_endpoints=parent, r116_address="000100",
                quarter_offsets=[v for v, _ in offsets],
                parent_marker_count=len(markers), parent_line_sha256=PARENT_SHA,
                parent_line_byte_offset=start, parent_line_bytes=len(raw))


def stream(path, base, opened=None):
    expected = {tuple(r[:2]): r for r in (ROW, ROW_902)}
    seen = set()
    wanted, matches = {}, {}
    digest, retained = sha256(), sha256()
    n = size = total = source_offset = 0
    previous = None
    for source_ordinal, (raw, row) in enumerate(base["residual_rows"](path), 1):
        key, box = tuple(row[:2]), tuple(row[2])
        if key in expected or box in (BOX, BOX_902):
            assert key in expected and row == expected[key] and key not in matches
            assert raw == base["encode"](row)
            matches[key] = dict(source_ordinal=source_ordinal, byte_offset=source_offset,
                                length=len(raw), sha256=sha256(raw).hexdigest())
        source_offset += len(raw)
        if opened is None or box not in opened:
            continue
        assert box not in seen and raw == base["encode"](row)
        assert previous is None or previous < key
        previous = key
        seen.add(box)
        n += 1
        if key in expected:
            wanted[key] = dict(ordinal=n, byte_offset=size, length=len(raw),
                               sha256=sha256(raw).hexdigest())
        digest.update(raw)
        size += len(raw)
        total += volume(box)
        if box != BOX:
            retained.update(raw)
    assert matches.keys() == expected.keys()
    left, right = matches[902,""], matches[903,""]
    assert left["source_ordinal"] + 1 == right["source_ordinal"]
    assert left["byte_offset"] + left["length"] == right["byte_offset"]
    if opened is None:
        return matches
    assert seen == opened and wanted.keys() == expected.keys()
    assert wanted[902,""]["ordinal"] + 1 == wanted[903,""]["ordinal"]
    assert wanted[902,""]["byte_offset"] + wanted[902,""]["length"] == wanted[903,""]["byte_offset"]
    lhs = wanted[903,""]["sha256"]
    assert lhs == matches[903,""]["sha256"] == ROW_SHA
    return dict(tag902=wanted[902,""], tag903=wanted[903,""],
                source_rows=[matches[(tag,"")] for tag in (902,903)],
                rows=n, bytes=size, integer_volume=total, rows_sha256=digest.hexdigest(),
                retained_rows_sha256=retained.hexdigest())


# The two R148 determinant band checks, as authenticated by R150 and R154.
def covariance_arithmetic(g):
    assert __debug__
    assert g["SHIFT"]==Q(1,125)
    c=g["coordinates"](list(BOX))
    sqrt_hi,bracket=g["upper_sqrt"],g["bracket"]
    c0=Q(43,2000)
    cutoff=4-c0
    assert Q(5128,1721)<3<Q(19003,1000)-4*(4-c["sl"]**2)
    assert 0<Q(3,1000)+3*c["sh"]**2 < cutoff-3
    lower_A=1-2*c["tl"]+c["rh"]-c0+c["eps_hi"]
    lower_B=2*c["th"]-c["rl"]-c["hlo"]-c0
    assert 0<lower_B<c["B"]<min(c["tl"],c["rl"],Q(1,2))
    assert 0<2*c["tl"]-c["rh"]-c["hhi"]-c0
    # The beta interval in geometry encloses sqrt(t*(1-t)) by
    # monotonicity of t*(1-t) on the already checked interval t<1/2.
    def bands(A,B,N,method):
        assert A>B>0
        h=sha256()
        min_guards={}
        worst_trace = worst_squared = None
        area=Q(0)
        for j in range(N):
            dlo,dhi=B*j/N,B*(j+1)/N
            assert 0<=dlo<dhi<=B
            for k in range(N):
                flo,fhi=Q(k,N),Q(k+1,N)
                assert 0<=flo<fhi<=1
                area+=(dhi-dlo)*(fhi-flo)
                assert Q(j,N) == dlo/B and Q(j+1,N) == dhi/B
                assert Q(k,N) == flo and Q(k+1,N) == fhi
                geo=g["geometry"](c,dhi,flo,fhi)
                for key in ("i1","i2","b1","b2","mui","mub","om","T","g","V","floor"):
                    assert geo[key]>0
                    min_guards[key]=min(geo[key],min_guards.get(key,geo[key]))
                V=geo["V"]
                if method=="cauchy":
                    cap_sq=B*(A+dhi+V)
                    extra={}
                else:
                    mid=(dlo+dhi)/2
                    eta=sqrt_hi(V*mid/((A+mid)*(B-mid)))
                    assert eta>0
                    gamma=1+eta
                    beta=(1+1/eta)*V-gamma*(A-B)
                    star=min(dhi,max(dlo,beta/(2*gamma)))
                    cap_sq=gamma*(A*B-star**2)+beta*star
                    extra=dict(eta=eta,vertex=star)
                assert cap_sq>0
                delta=geo["floor"]-sqrt_hi(cap_sq)
                delta_sq=geo["floor"]**2-cap_sq
                assert delta > (Q(1,100) if method=="cauchy" else Q(1,1000))
                assert delta_sq > (Q(8,1000) if method=="cauchy" else Q(1,1000))
                band=dict(index=[j,k],D=[dlo,dhi],f=[flo,fhi],floor=geo["floor"],V=V,cap_squared=cap_sq,
                    margin=delta,squared_margin=delta_sq,**extra)
                h.update(encode(band))
                if worst_trace is None or delta<worst_trace["margin"]:
                    worst_trace=band
                if worst_squared is None or delta_sq<worst_squared["squared_margin"]:
                    worst_squared=band
        assert area==B
        return dict(A=A,B=B,band_count=N*N,coverage_area=area,band_stream_sha256=h.hexdigest(),
            minimum_trace_margin_band=worst_trace,minimum_trace_margin_ticks=bracket(worst_trace["margin"]),
            minimum_squared_margin_band=worst_squared,minimum_squared_margin_ticks=bracket(worst_squared["squared_margin"]),
            minimum_guard_ticks={k:bracket(v) for k,v in min_guards.items()})
    lower=bands(lower_A,lower_B,2,"cauchy")
    upper=bands(c["A"],c["B"],16,"young")

    assert lower["band_stream_sha256"] == "82e5c7e20b066389fd6894d6b86e43e5a3594d4f451815e7e210f3ce6734afda"
    assert upper["band_stream_sha256"] == "135edd2c8abf6da83c0ef78ccc6e2cd6d3696c844c9ba385af9dfc245cf3d103"
    return dict(tick_scale=g["SCALE"], coordinate_brackets={key:bracket(c[key]) for key in
        ("r_guard","t_guard","hlo","hhi","Flo","Fhi","alpha","eps_hi","bt_lo","bt_hi")},
        lower_order_minor=lower, upper_covariance_shift=Q(1,125), upper_covariance=upper)


# The separate R154 check at the actual covariance ceiling.
def rayleigh_arithmetic(model):
    assert (model["GRID"], model["SCALE"]) == (GRID, TICKS)
    c = model["coordinates"](list(BOX))
    h_min = c["hlo"]
    k_max = 2*c["th"]-c["rl"]
    ceiling = 4-c["sl"]**2
    # From q+w2>=7+h, w2<=4-s^2 and q=3+k-D.
    deficit_cap = k_max-h_min-c["sl"]**2
    assert deficit_cap == Q(14873659, 131072000)
    assert 0 < deficit_cap < min(c["tl"], c["rl"], Q(1, 2))
    ratio = Q(3, 8)
    beta = 1-ratio**2
    norm_squared = 1+ratio**2
    target = 4+Q(7, 1000)
    size = 8
    deficits = [deficit_cap*i/size for i in range(size+1)]
    fractions = [Q(j, size) for j in range(size+1)]
    assert deficits[0] == fractions[0] == 0 and deficits[-1] == deficit_cap and fractions[-1] == 1
    ledger = sha256()
    worst = None
    minimum_squared_slack = None
    for i, j in product(range(size), repeat=2):
        low, high = deficits[i:i+2]
        f_low, f_high = fractions[j:j+2]
        geometry = model["geometry"](c, high, f_low, f_high)
        for guard in ("i1", "i2", "b1", "b2", "mui", "mub", "om", "T", "g", "floor", "V"):
            assert geometry[guard] > 0
        V, floor = geometry["V"], geometry["floor"]
        # The unique unbounded minimizer in sqrt(D) is ratio*sqrt(V)/beta.
        Dstar = min(high, max(low, ratio**2*V/beta**2))
        radicand = V*Dstar
        rad_upper = model["upper_sqrt"](radicand)
        assert rad_upper**2 >= radicand
        affine = 7+h_min-beta*(3+k_max)+2*ratio*floor+beta*Dstar
        lower = (affine-2*ratio*rad_upper)/norm_squared
        delta = affine-target*norm_squared
        squared_slack = delta**2-4*ratio**2*radicand
        assert delta > 0 and squared_slack > 0 and lower > target
        band = dict(index=[i, j], deficit=[low, high], mismatch=[f_low, f_high], min_D=Dstar,
                    trace_floor=floor, V=V, rad_upper=rad_upper, lower=lower, squared_slack=squared_slack)
        ledger.update(encode(band))
        if worst is None or lower < worst["lower"]:
            worst = band
        if minimum_squared_slack is None or squared_slack < minimum_squared_slack:
            minimum_squared_slack = squared_slack
    return dict(grid=GRID, hull=BOX, intervals=[[Q(BOX[i],GRID),Q(BOX[i+1],GRID)] for i in AXES],
                h_min=h_min, k_max=k_max, lambda1_upper=ceiling, deficit_cap=deficit_cap,
                direction="(8 v + 3 sign(C) u)/sqrt(73)", target=target,
                strict_separation_above_ceiling=target-ceiling, scale=TICKS, bands=size**2,
                deficit_endpoints=deficits, mismatch_endpoints=fractions,
                worst_band=worst, minimum_squared_slack=minimum_squared_slack,
                worst_surplus_ticks=model["bracket"](worst["lower"]-target),
                worst_separation_ticks=model["bracket"](worst["lower"]-ceiling),
                band_stream_sha256=ledger.hexdigest())


def arithmetic():
    if not __debug__:
        raise RuntimeError("The tag903 certificate requires enabled assertions")
    kernel_path = HERE / "upper-covariance-parent129-certificate.py"
    assert sha256(kernel_path.read_bytes()).hexdigest() == KERNEL_SHA
    kernel = runpy.run_path(str(kernel_path))
    covariance = covariance_arithmetic(kernel)
    rayleigh = rayleigh_arithmetic(kernel)
    assert covariance["lower_order_minor"]["minimum_squared_margin_ticks"] == [8752146716, 8752146717]
    assert covariance["upper_covariance"]["minimum_trace_margin_ticks"] == [1950433102, 1950433103]
    assert rayleigh["band_stream_sha256"] == "c65ddd40e391629c8a59d7f610d13ff9754fb8e1a7c01384bd8d18ef0de7d54a"
    assert rayleigh["target"] > rayleigh["lambda1_upper"]
    assert rayleigh["worst_separation_ticks"] == [9370980962, 9370980963]
    return json.loads(encode(dict(covariance=covariance, actual_ceiling=rayleigh)))


def extend(bundle, post512, report, excluded, opened, base, summarize):
    """Verify the inherited partition and classify the exact source row."""
    assert __debug__
    assert (report["threshold"], report["grid"], report["partition_leaves"],
            report["global_inclusive_threshold"]) == ("19003/1000", GRID, 211691, "open")
    fields = (*INPUT, "closed_residual", "full_cost_excluded")
    previous = report["ordered_residual_stages"][PREDECESSOR]
    assert all(report[key] == previous[key] for key in fields)
    assert all(report[key] == value for key, value in INPUT.items())
    assert LABEL not in excluded and LABEL not in report["ordered_residual_stages"]
    assert LABEL not in report["by_exclusion_pass"] and "tag903" not in report["additional_certificates"]
    assert "physical_tag903" not in report

    original = stream(bundle / "projection/remaining.jsonl.gz", base)
    assert [original[tag, ""]["source_ordinal"] for tag in (902, 903)] == [875, 876]
    assert original[902, ""]["sha256"] == ROW_902_SHA
    assert original[903, ""]["sha256"] == ROW_SHA
    prior = set().union(*excluded.values())
    assert len(prior) == sum(map(len, excluded.values())) == 177811
    assert prior.isdisjoint(opened) and len(opened) == 33880 and {BOX, BOX_902} <= opened
    raw_row = base["encode"](ROW)
    assert len(raw_row) == 120 and sha256(raw_row).hexdigest() == ROW_SHA
    native = stream(post512, base, opened)
    assert native["rows"] == len(opened) and native["bytes"] == 4154319
    assert (native["tag903"]["ordinal"], native["tag903"]["byte_offset"]) == (290, 34680)
    assert native["integer_volume"] == report["closed_residual"]["integer_volume"]
    assert native["tag902"]["sha256"] == ROW_902_SHA
    assert summarize(report, excluded, opened, native["rows_sha256"]) == {key: report[key] for key in fields}
    decode = runpy.run_path(str(HERE / "balanced.py"))["decode_address"]
    origin = ancestry(bundle, base, decode, opened, prior, {BOX: "000100", BOX_902: "000000"})
    face = [bound for i in AXES for bound in (
        max(BOX[i], BOX_902[i]), min(BOX[i + 1], BOX_902[i + 1]))]
    assert face == [*BOX[:4], BOX[4], BOX[4]]

    certificate = arithmetic()
    moved = {BOX}
    next_opened = opened - moved
    next_excluded = {**excluded, LABEL: moved}
    all_leaves = prior | opened
    leaf_hash = base["endpoint_digest"](all_leaves)
    assert leaf_hash == previous["unchanged_leaf_endpoints_sha256"]
    assert (prior | moved).isdisjoint(next_opened) and (prior | moved | next_opened) == all_leaves
    assert BOX_902 in next_opened
    transfer = base["stats"](moved)
    assert transfer["coordinate_volume"] == "1/17592186044416"
    final = summarize(report, next_excluded, next_opened, native["retained_rows_sha256"])
    assert all(final[key] == value for key, value in OUTPUT.items())
    assert (final["full_cost_excluded"]["boxes"], final["closed_residual"]["boxes"]) == (177812, 33879)
    assert final["closed_residual"]["hull"] == report["closed_residual"]["hull"]
    assert final["full_cost_excluded"]["integer_volume"] - report["full_cost_excluded"]["integer_volume"] == transfer["integer_volume"]
    assert report["closed_residual"]["integer_volume"] - final["closed_residual"]["integer_volume"] == transfer["integer_volume"]
    contacts = runpy.run_path(str(HERE / "upper-covariance-tag52768.py"))["closed_contacts"]
    prior_contacts = contacts(BOX, prior)
    retained_contacts = contacts(BOX, next_opened)
    assert prior_contacts == {"0": 2, "1": 2, "2": 3, "3": 0}
    assert retained_contacts == {"0": 0, "1": 3, "2": 3, "3": 0}

    result = {
        **report, **final,
        "by_exclusion_pass": {**report["by_exclusion_pass"], LABEL: transfer},
        "ordered_residual_stages": {**report["ordered_residual_stages"], LABEL: {
            **final, "transferred": transfer, "predecessor_partition_sha256": INPUT["partition_sha256"],
            "selected_ordered_tagged_rows_sha256": ROW_SHA, "unchanged_leaf_endpoints_sha256": leaf_hash,
        }},
        "additional_certificates": {**report["additional_certificates"], "tag903": certificate},
        "physical_tag903": {
            **origin, "tagged_row": ROW, "raw_tagged_line_including_lf": raw_row.decode(),
            "row_sha256": ROW_SHA, "selected_endpoints_sha256": base["endpoint_digest"](moved),
            "original_projection": {str(tag): original[tag, ""] for tag in (902, 903)},
            "post512_source_rows": native["source_rows"],
            "post_tag34466": {str(tag): native[f"tag{tag}"] for tag in (902, 903)},
            "stream_bytes": {"incoming": native["bytes"], "selected": len(raw_row),
                             "retained": native["bytes"] - len(raw_row)},
            "shared_closed_face_with_tag902": face,
            "retained_tag902": ROW_902,
            "intersections": {"prior_compared": len(prior), "retained_compared": len(next_opened),
                              "prior_closed": prior_contacts, "retained_closed": retained_contacts},
        },
    }
    opened.remove(BOX)
    excluded[LABEL] = moved
    return result
