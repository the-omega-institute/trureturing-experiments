"""Replay the fixed catalog intersection using the preregistered J(0)."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import groupby, product
import json
import os
from pathlib import Path
import re
from runpy import run_path
from traceback import extract_tb
from unittest.mock import patch

# Each process operates on small matrices. Keep the BLAS within that process.
for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
HEIGHTS = "ch39-prime-two-zero-heights.u96be"
HEIGHT_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
MANIFEST = "ch39-decoded-catalog-gauge-first-hit-counts.md"
MANIFEST_SHA = "183e0911610e3cdc79895a6e9cfc7733c28d6e79af59b15e6e13f337ff0faf5f"
BITMAP_SHA = "922b4b7a8d5609fca0ca6b47e501f5e5cf36d4e235554f1933c29c3271dae7d4"
COUNT = 72152
ZERO = (0, 0, 0, 0)
PLACES = 15
MODEL_FILES = (
    "ch39-phase-density-audit512.py",
    "ch39-adjacent-phase-density-lower-six-boxes.py",
    "ch39-eight-gauge-hit-yukawa-cells.py",
    "ch39-holdout64-finite-prime-dyadic-ground.py",
    "ch39-selected-overlap-dirac-singular-gap.py",
    "ch39-yukawa-source-holdout16-reveal.py",
    "ch39-weyl-full-clock-endpoint.py",
    "ch39-charged-unification-decade.py",
    "ch39-charged-down-branches.py",
    "ch39-continuum-charged-running.py",
    "ch39-affine-scale-two-loop.py",
    "ch39-sharp-gauge-taylor.py",
)
AUDIT = run_path(str(ROOT / MODEL_FILES[0]))
THRESHOLD = AUDIT["THRESHOLD"]
assert THRESHOLD == ".49196"


def bitmap(ids):
    data = bytearray(COUNT // 8)
    for n in ids:
        data[(n-1)//8] |= 1 << (7-(n-1)%8)
    return data


def inputs():
    source = (ROOT / MANIFEST).read_bytes()
    assert sha256(source).hexdigest() == MANIFEST_SHA
    block, = re.findall(rb"^```json\n(.*?)\n```$", source, re.M | re.S)
    manifest = json.loads(block)
    assert (manifest["total"], manifest["has_root"], manifest["no_root"],
            manifest["unresolved"]) == (COUNT, 562, 71590, 0)
    hits = manifest["hit_indices"]
    assert len(hits) == 562 and hits == sorted(set(hits)) and 1 <= hits[0] <= hits[-1] <= COUNT
    assert sha256(bitmap(hits)).hexdigest() == manifest["bitmap_sha256"] == BITMAP_SHA
    assert manifest["files_sha256"][HEIGHTS] == HEIGHT_SHA
    for name, digest in manifest["files_sha256"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    data = (ROOT / HEIGHTS).read_bytes()
    assert len(data) == 12*COUNT and sha256(data).hexdigest() == HEIGHT_SHA
    codes = [int.from_bytes(data[i:i+12], "big") for i in range(0, len(data), 12)]
    assert 0 < codes[0] < codes[-1] < 56000*2**80
    assert all(x < y for x, y in zip(codes, codes[1:]))
    return [(n, codes[n-1]) for n in hits], {
        HEIGHTS: HEIGHT_SHA,
        MANIFEST: MANIFEST_SHA,
        "gauge_manifest_json_bytes": sha256(block).hexdigest(),
        "gauge_membership_bitmap": BITMAP_SHA,
        **manifest["files_sha256"],
        **{name: sha256((ROOT / name).read_bytes()).hexdigest() for name in MODEL_FILES},
    }


def opposite(k):
    return tuple(-i % 13 for i in k)


def lower_bound(value):
    return int((value.lower()*10**PLACES).floor().unique_fmpz())


def interval(value):
    return [lower_bound(value), int((value.upper()*10**PLACES).ceil().unique_fmpz())]


def rounded_scalar(x):
    mid = float(x.mid())
    assert abs(x-mid) < arb("1e-13") and abs(x) < 2
    return mid


def rounded_matrix(m):
    data = np.array([[complex(z) for z in row] for row in m.tolist()])
    assert all(abs(m[i, j]-complex(z)) < arb("1e-13") and abs(m[i, j]) < 2
               for i, row in enumerate(data) for j, z in enumerate(row))
    return data


@cache
def model():
    # The roots of unity and clock frequencies are used at the same precision
    # as the enclosed input heights. The dependencies initialize their own ctx.
    cells = run_path(str(ROOT / "ch39-eight-gauge-hit-yukawa-cells.py"))
    six = run_path(str(ROOT / "ch39-adjacent-phase-density-lower-six-boxes.py"))
    ctx.prec = 256
    origins = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    rates = [val-origins[0] for val in origins[1:]]
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    modes = [k for k in product(range(13), repeat=4) if k <= opposite(k)]
    assert len(modes) == 14281 and modes[0] == ZERO
    indices = np.array([(*k, -sum(k) % 13) for k in modes])
    sine, cosine = (np.array([rounded_scalar(pair[i]) for pair in trig])[indices]
                    for i in range(2))
    return cells, six["centered_strength"], rates, trig, modes, indices, sine, cosine


def small_product(left, right):
    # Fixed binary64 multiply/add order, without using BLAS for a certificate.
    value = left[..., :, 0, None] * right[..., None, 0, :]
    for j in range(1, left.shape[-1]):
        value += left[..., :, j, None] * right[..., None, j, :]
    return value


def higgs(grid, angles, trig, modes, indices, sine, cosine, arb_check):
    fields = list(grid["words"](arb(1), *angles))
    rounded = np.array([[rounded_scalar(x) for x in w] for w in fields])
    scalar = small_product(cosine, rounded[:, :1])[:, 0]
    x, y, z = small_product(sine, rounded[:, 1:]).T
    scores = scalar + np.sqrt(x*x+y*y+z*z)
    # Input balls and binary64 operations give <1e-10 per score.
    assert np.all(np.isfinite(scores))
    best = int(np.argmax(scores))
    others = float(np.max(np.delete(scores, best)))
    gap = arb(float(scores[best]))-arb(others)-arb("2e-10")
    if arb_check or not gap > 0:
        fixture = grid["certify"](Fraction(1), Fraction(1), *angles,
                                  trig, list(zip(modes, map(tuple, indices))))
        assert fixture is not None, "Higgs momentum or condensate"
        _, k, exact_gap, _, _ = fixture
        if gap > 0:
            assert modes[best] == k
        else:
            gap = exact_gap
            best = modes.index(k)

    k = modes[best]
    phases = [trig[i] for i in indices[best]]
    scalar = sum(w[0]*cs for w, (_, cs) in zip(fields, phases))
    vector = [sum(w[j]*sn for w, (sn, _) in zip(fields, phases)) for j in (1, 2, 3)]
    if k == ZERO:
        return best, gap, scalar-4, None, None
    x, y, z = vector
    radius = sum(v*v for v in vector).nonnegative_part().sqrt()
    assert radius > 0, "Higgs color gap"
    return best, gap, scalar+radius-4, acb_mat([[z, acb(x,-y)], [acb(x,y),-z]])/radius, 2*radius


def fermion_scan(terms, indices):
    """Enclose the left squared ground level at every opposite-pair representative."""
    free, table = terms
    h = rounded_matrix(free)[None, :, :]
    for j, row in enumerate(table):
        hop = np.array([rounded_matrix(m) for m in row])[indices[:, j]]
        h = h+hop+hop.conj().swapaxes(-1, -2)
    assert np.max(np.abs(h)) < 10
    values, basis = np.linalg.eigh(h)
    adjoint = basis.conj().swapaxes(-1, -2)
    assert np.max(np.abs(values)) < 16 and np.max(np.abs(basis)) < 1.001
    assert np.max(np.abs(small_product(adjoint, basis) - np.eye(8))) < 1e-12
    assert np.max(np.abs(small_product(h, basis) - basis*values[:, None, :])) < 1e-12

    # Each bound includes certified Arb-to-binary64 input errors, assembly,
    # measured residuals, their rounding errors and the polar correction.
    delta = 2e-8
    gaps = np.nextafter(np.min(np.abs(values), axis=1)-delta, -np.inf)
    assert np.min(gaps) > 1e-7, "Wilson gap fallback required"
    q = basis[:, :4, :]
    approx_sign = small_product(q*np.sign(values)[:, None, :], q.conj().swapaxes(-1, -2))
    block = 2*(np.eye(4)+approx_sign)
    levels, vectors = np.linalg.eigh(block)
    adjoint = vectors.conj().swapaxes(-1, -2)
    assert np.max(np.abs(block)) < 5 and np.max(np.abs(levels)) < 5
    assert np.max(np.abs(vectors)) < 1.001
    assert np.all(levels[:, :-1] <= levels[:, 1:])
    assert np.max(np.abs(small_product(adjoint, vectors) - np.eye(4))) < 1e-12
    assert np.max(np.abs(small_product(block, vectors) - vectors*levels[:, None, :])) < 1e-12
    # Use the minimum of the two Wilson spectral gaps in the sign inequality.
    # The doubled constant and the additive allowance cover endpoint rounding.
    error = np.nextafter(4*delta/gaps + 1e-8, np.inf)
    lower = np.nextafter(levels[:, 0]-error, -np.inf)
    upper = np.nextafter(levels[:, 0]+error, np.inf)
    return lower, upper, arb(float(np.min(gaps)))


def exact_levels(cells, terms, k):
    src = cells["src"]
    kernel = cells["kernel_at"](k, terms)
    sign, _ = src["kernel"]["matrix_sign"](kernel, [], arb(11).sqrt(), 14)
    block = 2*(src["eye"](4)+src["kernel"]["submatrix"](sign, 0, 0))
    eigen = block.eig(multiple=True)
    assert len(eigen) == 4 and all(v.imag.contains(0) for v in eigen)
    values = sorted((v.real for v in eigen), key=lambda t: t.mid())
    # The minimum has this enclosure even when the balls overlap.
    low = min(x.lower() for x in values)
    high = min(x.upper() for x in values)
    return block, values, low.union(high)


def fermion(cells, terms, modes, indices):
    try:
        lower, upper, wilson = fermion_scan(terms, indices)
    except AssertionError:
        # Use the original interval matrix sign on every representative when
        # the global rounded certificate cannot enclose the scan.
        candidates = list(range(len(modes)))
        outsider = None
        wilson = None
    else:
        candidates = np.flatnonzero(lower <= np.min(upper)).tolist()
        residue = np.delete(lower, candidates)
        outsider = arb(float(np.min(residue))) if len(residue) else None
    exact = {i: exact_levels(cells, terms, modes[i]) for i in candidates}
    winner = min(exact, key=lambda i: exact[i][2].upper())
    rivals = [row[2].lower() for i, row in exact.items() if i != winner]
    if outsider is not None:
        rivals.append(outsider)
    gap = min(rivals)-exact[winner][2].upper()
    assert gap > 0, ("fermion momentum gap", [modes[i] for i in candidates])
    return winner, exact[winner], gap, wilson, len(candidates)


def local_projection(src, block, levels, color):
    gap = min(v.lower() for v in levels[1:])-levels[0].upper()
    assert gap > 0, "lowest left rank"
    if color is None:
        return arb(1), gap
    eye = src["eye"](4)
    projector = eye
    for higher in levels[1:]:
        projector = projector*(block-higher*eye)/(levels[0]-higher)
    weight = (projector*src["kron"](src["eye"](2), color)).trace()
    assert weight.imag.contains(0) and weight.real > 0
    return weight.real, gap


def arb_check_fermion(cells, terms, modes, winner, minimum):
    src = cells["src"]
    for i, k in enumerate(modes):
        kernel = cells["kernel_at"](k, terms)
        (left, _), error, gap = cells["residual_blocks"](kernel, src)
        assert gap > 0
        if i != winner:
            assert src["positive"](left, (minimum.upper()+error).sqrt()), k


def score(item):
    n, code, arb_check = item
    cells, centered_strength, rates, trig, modes, indices, sine, cosine = model()
    grid, src = cells["fiber"]["grid"], cells["src"]
    height = arb(2*code, 1)/2**81
    tau = 2*arb.pi()
    angles = []
    for rate in rates:
        theta = rate*height
        turns = int((theta/tau+arb(1)/2).mid().floor().unique_fmpz())
        angles.append(theta-turns*tau)
    row = {"index": n, "gauge_roots": 1, "height_code": str(code),
           "angles": [interval(x) for x in angles]}
    try:
        hi, hgap, condensate, direction, cgap = higgs(
            grid, angles, trig, modes, indices, sine, cosine, arb_check)
        h = modes[hi]
        row.update(higgs_rep=h, higgs_score_gap_lower=lower_bound(hgap),
                   higgs_rank_per_fiber=2 if h == ZERO else 1,
                   higgs_color_gap_lower=lower_bound(cgap) if cgap is not None else None,
                   condensate=interval(condensate.nonnegative_part()))
        native = src["ground"]["regge"]["native"]
        with patch.dict(native, dict(zip(("a", "b"), angles))):
            terms = src["noncommuting_terms"](arb(1))
        fi, (block, levels, minimum), fgap, wilson, count = fermion(cells, terms, modes, indices)
        if arb_check:
            arb_check_fermion(cells, terms, modes, fi, minimum)
            row["independent_arb_scan"] = True
        f = modes[fi]
        gap = min(v.lower() for v in levels[1:])-levels[0].upper()
        assert gap > 0, "minimum left rank"
        row.update(fermion_rep=f, fermion_squared_gap_lower=lower_bound(fgap),
                   left_rank_per_fiber=1, left_squared_gap_lower=lower_bound(gap),
                   wilson_gap_lower=lower_bound(wilson) if wilson is not None else None, refined_momenta=count)
        j = arb(0)
        if hi != fi:
            reason = "disjoint-ground-momenta"
        elif condensate < 0:
            reason = "no-condensate"
        else:
            assert condensate > 0, "condensate threshold"
            if h == ZERO:
                reason = "common-zero-momentum"
                j = (condensate/2).intersection(centered_strength(angles))
            else:
                reason = "common-nonzero-pair"
                color = (src["eye"](2)-direction)/2
                plus, _ = local_projection(src, block, levels, color)
                minus_block, minus_levels, _ = exact_levels(cells, terms, opposite(h))
                minus, _ = local_projection(src, minus_block, minus_levels, (src["eye"](2)+direction)/2)
                j = condensate * plus.intersection(minus)
        row.update(branch=reason, J=interval(j))
        threshold = arb(THRESHOLD)
        if j > threshold:
            row["classification"] = "pass"
        elif j <= threshold:
            row["classification"] = "fail"
        else:
            raise AssertionError("strict J threshold")
    except (AssertionError, ArithmeticError, ValueError) as exc:
        frame = extract_tb(exc.__traceback__)[-1]
        row.update(classification="unresolved",
                   error=f"{Path(frame.filename).name}:{frame.lineno}: {type(exc).__name__}: {exc}")
    return row


def run_summary(ids):
    if not ids:
        return {"first": None, "length": 0, "runs": []}
    runs = [[r[0], r[-1]] for _, group in groupby(enumerate(ids), lambda pair: pair[1]-pair[0])
            if (r := [n for _, n in group])]
    length = max(b-a+1 for a, b in runs)
    return {"first": ids[0], "length": length, "runs": [[a, b] for a, b in runs if b-a+1 == length]}


def summarize(rows):
    by_class = {c: [r["index"] for r in rows if r["classification"] == c]
                for c in ("pass", "fail", "unresolved")}
    passed = by_class["pass"]
    potential = sorted(passed+by_class["unresolved"])
    scope = range(1, COUNT+1)
    actual_pass, can_pass = set(passed), set(potential)
    cutoff = int(Decimal(THRESHOLD)*10**PLACES)
    upper = sorted((r for r in rows if r["classification"] == "pass"),
                   key=lambda r: r["J"][0])
    lower = sorted((r for r in rows if r["classification"] == "fail"),
                   key=lambda r: -r["J"][1])
    near = {}
    for key, side, direction, bound in (("above", upper, 1, 0), ("below", lower, -1, 1)):
        selected = side[:5]
        assert all(direction*(v["J"][bound]-cutoff) >= 0 for v in selected)
        near[key] = [{k: r[k] for k in ("index", "J", "branch")} for r in selected]
        neighbor = selected[1:]+side[5:6]
        near[key+"_ordering_certified"] = all(
            direction*(y["J"][bound]-x["J"][1-bound]) > 0
            for x, y in zip(selected, neighbor))
    zero = [r["index"] for r in upper if r["branch"] == "common-zero-momentum"]
    return {
        "counts": {c: len(v) for c, v in by_class.items()},
        "branch_counts": dict(sorted(Counter(r.get("branch", "unresolved") for r in rows).items())),
        "indices": by_class,
        "pass_bitmap_sha256": sha256(bitmap(passed)).hexdigest(),
        "hit_runs": run_summary(passed),
        "possible_hit_runs": run_summary(potential),
        "miss_runs": run_summary([n for n in scope if n not in can_pass]),
        "possible_miss_runs": run_summary([n for n in scope if n not in actual_pass]),
        "near_J_threshold": near,
        "common_zero_pass_indices": sorted(zero),
        "common_zero_pass_runs": run_summary(sorted(zero)),
        "pass_by_branch": dict(sorted(Counter(r["branch"] for r in upper).items())),
    }


def main():
    if not __debug__:
        raise RuntimeError("Certificates require assertions")
    float_info = np.finfo(np.float64)
    assert float_info.nmant == 52 and float_info.eps == 2**-52
    p = ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--indices", type=int, nargs="+", help="replay selected gauge hits")
    p.add_argument("--arb-check", action="store_true",
                   help="also certify each selected case with the original per-momentum Arb residuals")
    args = p.parse_args()
    assert args.workers > 0
    cases, digests = inputs()
    if args.indices:
        selected = set(args.indices)
        cases = [(n, h) for n, h in cases if n in selected]
        assert {n for n, _ in cases} == selected
    work = [(n, h, args.arb_check) for n, h in cases]
    if args.workers == 1:
        rows = list(map(score, work))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(score, work, chunksize=1 if args.arb_check else 3))
    assert [r["index"] for r in rows] == [n for n, _ in cases]
    result = {"height_catalog_size": COUNT, "gauge_hit_count": 562,
              "complete_subset": args.indices is None, "reference_index": 35,
              "target_tower_copies": 12, "J_threshold": THRESHOLD,
              "threshold_policy": "original charged-unification-decade classifier, with simultaneous threshold ticks grouped by its schedule",
              "interval_denominator": 10**PLACES, "input_sha256": digests,
              "first_and_longest_runs_use_full_catalog": True,
              "rows": rows}
    if args.indices is None:
        result["summary"] = summarize(rows)
    print(json.dumps(result, separators=(",", ":"), ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
