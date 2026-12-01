"""Screen four integer dilations of each actual two-clock zeta-zero phase."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

HERE = Path(__file__).resolve().parent
atlas = import_module("ch39-magnetic-area-union")
census = import_module("ch39-complete-height-magnetic-box-census")
GRID = atlas.GRID
LAST = 77152
BAND = 10000
POWERS = (1, 2, 3, 4)
AUDIT_ROWS = "29820957f532164268054879f7362576e961c6b32ec641006aa935b1205d82b5"
AUDIT_THREES = "23ed460ab336c0dad82984e724f8c2ed6c1943f50859bcc7f173fd3eaa0d38d7"
DOUBLED_SHA = "62da04051f8dc471cec266148a65ad82b56ac7cc09905dbc80420ac1924068c0"
ZERO_GRID_SHA = "fe40d74b0257db29e3af4215ccfb6d096db526016a690dbac55f0b0834dcc3e2"
PHASE_BINS = 8
MAX_CERTIFICATES = 32


def emit(row):
    print(json.dumps(row, separators=(",", ":"), sort_keys=True, allow_nan=False), flush=True)


def box_rect(box, scale):
    (x0, x1), (y0, y1) = box
    edges = [Fraction(v) * GRID / scale for v in (x0, x1, y0, y1)]
    assert all(v.denominator == 1 for v in edges)
    return tuple(int(v) for v in edges)


def read_double(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == DOUBLED_SHA
    *rows, summary = map(json.loads, raw.splitlines())
    region = box_rect(summary["newton_minimum"]["image_in_1024_units"], 1024)
    leaves = set()
    images = [region]
    old_numbers = []
    for row in rows:
        if "newton_envelope_leaf" in row:
            box = row["newton_envelope_leaf"]
            bounds = box_rect(box["image_in_1024_units"], 1024)
            assert box["index"] == 0 and box["schur_gap_lower_ticks_e12"] > 0
            leaves.add(bounds)
        elif "magnetic_box" in row:
            assert row["index"] == 0 and row["schur_gap_lower_ticks_e12"] > 0
            images.append(box_rect(row["image_in_1024_units"], 1024))
        elif row["actual_point_h1"]["newton_cell"]:
            old_numbers.append(row["actual_point_h1"]["index"])
    x0, x1, y0, y1 = region
    assert len(leaves) == summary["newton_envelope_leaves"] == 256
    assert leaves == {(x, x+92, y, y+88)
                      for x, y in product(range(x0, x1, 92), range(y0, y1, 88))}
    assert (x1-x0, y1-y0) == (16*92, 16*88)
    assert len(images) == 7
    assert atlas.digest(old_numbers) == "c95966330fa9d6107b19dec208a703d0a63e74c06700763bdb75e174ce979a4b"
    images = [(*rect, 0) for rect in images]
    return images + [atlas.reflect(images[0])], set(old_numbers)


def zero_cells():
    source = import_module("ch39-unit-gauge-root-index-range-zero")
    parts = source.covering() + [(-6, -6, 12)]
    cells = set()
    for i, j, w in parts:
        for u, v in product(range(4*i, 4*(i+w)), range(4*j, 4*(j+w))):
            a, b = u % 1024, v % 1024
            cells.update(((a, b), (1023-a, 1023-b)))
    assert len(cells) == 57600 and atlas.digest(sorted(cells)) == ZERO_GRID_SHA
    return cells


def read_index(args):
    audit = import_module("ch39-full-candidate-magnetic-audit")
    numbers = audit.read_manifest(args.manifest)
    blocks = sorted(audit.audit_shard(path, numbers) for path in args.magnetic_shards)
    rows = []
    for first, block in blocks:
        assert first == len(rows)+1
        rows.extend(block)
    assert len(rows) == 3625 and atlas.digest(rows) == AUDIT_ROWS
    assert atlas.digest([row["zero"] for row in rows if row["I"] == 3]) == AUDIT_THREES
    return {row["zero"]: row["I"] for row in rows}


def labels_for_atlas(args):
    newton, pending, _ = atlas.read_newton(args.depth3)
    free, _, _ = atlas.read_free(args.free_boxes)
    doubled, old_numbers = read_double(args.doubled)
    six_rects = [(*box_rect(box, GRID), 3) for box in census.BOXES]
    census.verify_cover(args.free_boxes)
    # The pending children reconstruct all parent geometry but supply no label.
    newton_parents = {(left//32, bottom//32) for left, _, bottom, _, _ in newton+pending}
    assert len(newton_parents) == 718
    assert atlas.digest(sorted(newton_parents)) == "819cca9e5ff5241149b1df850f6aef51331e0f45e415d2220f4c89522407bc4b"
    old_rows = atlas.grid_rows([atlas.square(i, j, 1, 3, 1024) for i, j in newton_parents]
                               + six_rects)
    all_labels = atlas.grid_rows(newton + free + doubled)
    atlas.closed_strips_compatible(all_labels, GRID)
    return all_labels, old_rows, old_numbers


def coordinates(code, floors, power, grid):
    return [atlas.coordinate_cells(code, floor, grid*power)[0] for floor in floors]


def coordinate_scan(args):
    codes = atlas.height_codes(HERE / "ch39-prime-two-zero-heights.u96be", "heights", 72152)
    codes.extend(atlas.height_codes(args.extension, "extension", 5000))
    assert len(codes) == LAST and all(a < b for a, b in zip(codes, codes[1:]))
    floors = atlas.slope_floors()
    labelled, old_rows, expected_old = labels_for_atlas(args)
    indexed = read_index(args)
    broad_zero = zero_cells()
    results, old, phases, mined = {}, [], {}, {}
    certificates = {}
    representatives = {}
    for n, code in enumerate(codes, 1):
        values = []
        methods = []
        for k in POWERS:
            a, b = coordinates(code, floors, k, GRID)
            label = atlas.label_at(labelled, a, b, GRID)
            counts = [(label, "closed_box")]
            d = GRID // 1024
            if all((u//d % 1024, v//d % 1024) in broad_zero for u, v in product(a, b)):
                counts.append((0, "net_zero_cover"))
            if k == 1 and n in indexed:
                counts.append((indexed[n], "magnetic_catalogue"))
            if (n, k) in {(38, 1), (38, 2), (38, 3), (128, 1), (128, 3)}:
                point_label = {(38, 1): 3, (38, 2): 2, (38, 3): 0, (128, 1): 0, (128, 3): 3}
                counts.append((point_label[n, k], "published_point"))
            known = [(index, method) for index, method in counts if index is not None]
            assert len({index for index, _ in known}) <= 1, (n, k, counts)
            values.append(known[0][0] if known else None)
            methods.append([method for _, method in known])
            if k == 1 and atlas.label_at(old_rows, a, b, GRID) == 3:
                old.append(n)
        results[n] = values
        if n in expected_old:
            assert values[1] == 0
        elif any(value is not None and value != 3 for value in values):
            certificates[n] = methods
        else:
            first_bin = coordinates(code, floors, 1, PHASE_BINS)
            # Use the enclosure's first touched bin for sample selection only.
            bin_id = tuple(c.start % PHASE_BINS for c in first_bin)
            band = (n-1)//BAND
            representatives.setdefault((band, bin_id), n)
            if values[0] == 3:
                mined[n] = code
    assert set(old) == expected_old
    for n in sorted(set(representatives.values()) | mined.keys()):
        phases[n] = codes[n-1]
    return codes, results, certificates, old, phases, representatives


def failure(values):
    """First failure, provided every preceding entry has been certified as 3."""
    for k, value in zip(POWERS, values, strict=True):
        if value is None:
            return None
        if value != 3:
            return k
    return None


def exact_summary(values, old):
    old = set(old)
    first = Counter()
    failed, unresolved, positive = [], [], []
    for n, labels in values.items():
        if n in old:
            continue
        if any(i is not None and i != 3 for i in labels):
            failed.append(n)
            first[failure(labels)] += 1
        elif labels == [3]*4:
            positive.append(n)
        else:
            unresolved.append(n)
    assert len(failed)+len(unresolved)+len(positive)+len(old) == LAST
    return {
        "old_domain": len(old), "exclusions_outside_old_domain": len(failed),
        "first_failures": {str(k): v for k, v in first.items()},
        "unresolved": len(unresolved), "successful": positive,
        "excluded_sha256": atlas.digest(failed), "unresolved_sha256": atlas.digest(unresolved),
        "unresolved_by_band": dict(Counter((n-1)//BAND for n in unresolved)),
    }


def point_angles(code, frequencies, power):
    zero = import_module("ch39-free-reference-real-zero-candidates")
    from flint import arb
    tau = 2 * arb.pi()
    raw = [power*zero.height_ball(code)*f for f in frequencies]
    # Any exact integer shift of each lift keeps the integer-addressed kernel.
    return tuple(angle - int(float(angle.mid()/tau))*tau for angle in raw)


def floating_screen(kernel, entries, strict, frequencies):
    import numpy as np
    from flint import arb

    tau = 2 * arb.pi()
    rows = {}
    for n, code in entries.items():
        labels = strict[n].copy()
        tested = []
        for k in POWERS:
            if labels[k-1] is None:
                angles = point_angles(code, frequencies, k)
                a, b = [float(angle.mid()/tau*1024) for angle in angles]
                eigenvalues = np.linalg.eigvalsh(kernel.numeric_matrix(a, b))
                labels[k-1] = int(np.count_nonzero(eigenvalues < 0))-518
                tested.append([k, labels[k-1], float(np.min(np.abs(eigenvalues)))])
            if labels[k-1] != 3:
                break
        rows[n] = labels
        emit({"float_screen": n, "indices": labels, "computed": tested})
    return rows


def shortlist(proposals, strict):
    exact_positive = [n for n, values in proposals.items() if values == [3]*4]
    positive_set = set(exact_positive)
    others = {}
    for n, values in proposals.items():
        if n in positive_set:
            continue
        key = ((n-1)//BAND, strict[n][0] == 3)
        others.setdefault(key, []).append((failure(values), n))
    ordered = exact_positive.copy()
    for key in sorted(others):
        group = others[key]
        ordered.extend(n for _, n in sorted(group, key=lambda p: (-p[0], p[1]))[:2])
    return ordered[:MAX_CERTIFICATES]


def strict_screen(certifier, data, numbers, codes, values, frequencies):
    from flint import arb
    for n in numbers:
        details = []
        # A new positive needs four quantitative gaps at the actual phase.
        all_gaps = True
        for k in POWERS:
            previous = values[n][k-1]
            if previous is not None:
                all_gaps = False
                if previous != 3:
                    break
                continue
            cert = certifier.certify(data, point_angles(codes[n-1], frequencies, k))
            details.append({"power": k, **cert})
            if cert["status"] != "invertible":
                break
            values[n][k-1] = cert["I"]
            if cert["I"] != 3:
                break
        row = {"arb_certificate": n, "computed": details, "indices": values[n],
               "first_failure": failure(values[n])}
        if values[n] == [3]*4:
            if not all_gaps:
                details = [{"power": k, **certifier.certify(data, point_angles(
                    codes[n-1], frequencies, k))} for k in POWERS]
            assert all(item.get("I") == 3 for item in details), (n, details)
            # Each incident phase-degree sum is at most 18. In radians,
            # width moves the kth Schur block in operator norm by at most 18*k*width.
            half_width = min(Fraction(item["schur_ticks"], 36*item["power"]*10**12)
                             for item in details)
            assert half_width > 0
            row["all_gap_certificates"] = details
            row["open_half_width_radians"] = str(half_width)
            row["RH_density_lower_bound_rational"] = str((half_width*113/355)**2)
            assert arb(half_width.numerator)/half_width.denominator < arb.pi()
        emit(row)


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("extension", type=Path)
    parser.add_argument("depth3", type=Path)
    parser.add_argument("free_boxes", type=Path)
    parser.add_argument("doubled", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("magnetic_shards", nargs="+", type=Path)
    parser.add_argument("--coordinate-only", action="store_true")
    args = parser.parse_args()
    codes, values, evidence, old, candidates, representatives = coordinate_scan(args)
    for n, sources in evidence.items():
        emit({"closed_screen": n, "indices": values[n], "sources": sources,
              "first_failure": failure(values[n])})
    emit({"coordinate_summary": exact_summary(values, old), "exact_labels": {
        str(k): sum(row[k-1] is not None for row in values.values()) for k in POWERS},
        "float_scope": list(candidates), "selected_phase_bins": len(representatives),
        "known_three_in_float_scope": sum(values[n][0] == 3 for n in candidates),
        "coordinate_labels_sha256": atlas.digest(list(values.values()))})
    if args.coordinate_only:
        return

    from flint import arb, ctx
    import numpy as np
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    kernel_module = import_module("ch39-newton-remainder-magnetic")
    ctx.prec, ctx.threads = 128, 1
    a, b, c = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    frequencies = b-a, c-a
    data = certifier.prepare()
    base, _, hops, links = data
    assert max(sum(abs(p)+abs(q) for a, b, _, p, q in links if v in (a, b))
               for v in {x for a, b, *_ in links for x in (a, b)}) == 18
    kernel = kernel_module.Kernel((base, [np.array(h.tolist(), dtype=complex) for h in hops],
                                   hops, links))
    proposals = floating_screen(kernel, candidates, values, frequencies)
    selected = shortlist(proposals, values)
    emit({"floating_summary": {
        "first_failures": dict(Counter(str(failure(row)) for row in proposals.values())),
        "proposed_four": [n for n, row in proposals.items() if row == [3]*4],
        "strict_selection": selected,
        "screened": len(proposals),
    }})
    strict_screen(certifier, data, selected, codes, values, frequencies)
    emit({"final_summary": exact_summary(values, old)})


if __name__ == "__main__":
    main()
