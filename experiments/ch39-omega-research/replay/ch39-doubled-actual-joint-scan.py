"""Replay the fixed n:2n pairing inside the original closed gauge window."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import re
from runpy import run_path

for key in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

from flint import arb, ctx

BASELINE = "338f1938dcd694200672e4fb9483bfb4cd7a0bc2"
LIMIT = 38576
UNION_SHA = "1a7c51d99639fa1bf74ca55540198642f5127b47458c20c5ff012d30d72fe003"
CATALOG_SHA = "318173eb5fc254bf2c4a0734899db6b3e077a72f50555ac2920fdf61a90c996b"
GAUGE_EXCLUSION_SHA = "21a846e9d4e4e74c80e17115c0afd3105954f33fab8d8ad39c7aa2b26f742bd0"
EXTENSION_SHA = "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b"
MANIFEST_SHA = "bb37365629841148e8c177eace2554afc9d66b776734ae388a9e819d4d9151aa"


def compact(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def digest(data):
    return sha256(compact(data).encode("ascii")).hexdigest()


def emit(kind, **row):
    print(compact({"kind": kind, **row}), flush=True)


def load(sources, name):
    return run_path(str(sources / f"ch39-{name}.py"))


def replay_union(sources, prior):
    report = json.loads(prior.read_text().splitlines()[-1])
    excluded = report["gauge_excluded_indices"]
    assert len(excluded) == 3284 and digest(excluded) == GAUGE_EXCLUSION_SHA
    catalogue = sorted({34, *excluded, *report["gauge_undecided_indices"]})
    assert len(catalogue) == 3625 and digest(catalogue) == CATALOG_SHA
    evidence = (sources / "ch39-free-reference-candidate-magnetic-index.md").read_text()
    pattern = r"^\| \d+ \| ([0-9,]+) \| \d+ \| \d+ \| (\d+) \| \d+ \| \d+ \|$"
    magnetic = {int(n.replace(",", "")): int(i)
                for n, i in re.findall(pattern, evidence, re.MULTILINE)}
    assert sorted(magnetic) == catalogue[:64]
    net_three = {n for n, i in magnetic.items() if i == 3}
    for stem, key, expected in (
        ("first-eight-index-three-gauge", "INDICES", {94, 125, 318, 442, 614, 663, 707}),
        ("next-eight-index-three-gauge", "TARGETS", {995, 1042, 1094, 1141, 1189, 1236, 1242, 1491}),
    ):
        actual = set(load(sources, stem)[key])
        assert actual == expected and actual <= net_three
        net_three -= actual
    assert net_three == {34} and len(set(excluded) & magnetic.keys()) == 60
    return sorted(set(catalogue) - set(excluded) - magnetic.keys())


def target_indices(sources, union, prior):
    remaining = (replay_union(sources, prior) if prior
                 else json.loads(union.read_text())["remaining_indices"])
    assert len(remaining) == 337 and remaining == sorted(set(remaining))
    assert 1 <= remaining[0] <= remaining[-1] <= 2*LIMIT
    assert digest(remaining) == UNION_SHA
    return [n for n in remaining if n % 2 == 0]


def heights(zeros, extension):
    known = zeros["frozen_codes"]()
    if extension is None:
        extra, counts = zeros["extension_codes"]()
        assert counts == [72152, 77152]
        raw = b"".join(h.to_bytes(12, "big") for h in extra)
    else:
        raw = extension.read_bytes()
        extra = [int.from_bytes(raw[i:i+12], "big") for i in range(0, len(raw), 12)]
    assert len(raw) == 5000*12 and sha256(raw).hexdigest() == EXTENSION_SHA
    codes = known + extra
    assert len(codes) == 2*LIMIT and all(a < b for a, b in zip(codes, codes[1:]))
    return codes


def certify_heights(indexed, codes, needed):
    with ctx.workprec(224):
        for n in needed:
            h = codes[n-1]
            lo, hi = (arb(2*h+sign)/2**81 for sign in (-1, 1))
            assert [t.zeta_nzeros().unique_fmpz() for t in (lo, hi)] == [n-1, n], n
            assert indexed["hardy_z"](lo)*indexed["hardy_z"](hi) < 0, n


def ticks(value, scale=10**12):
    return [int((scale*value.lower().fmpq()).floor()),
            int((scale*value.upper().fmpq()).ceil())]


def projection_filter(catalog, bands, entries, targets, max_depth):
    """Each projected value uses both fixed spectra and a shared flow enclosure."""
    free, flow = catalog["free"], catalog["flow"]
    specs = [free["gauge"]["projection"](row) for row in catalog["rows"]]
    dot = flow["dot"]
    scores = {}
    for target in targets:
        reference_logs, target_logs = (entries[n][1] for n in (target//2, target))
        combined = [t+r/12 for r,t in zip(reference_logs, target_logs, strict=True)]
        scores[target] = tuple(dot(spec[2], combined) for spec in specs)
    offsets = catalog["Offsets"](specs)
    offsets.prepare_prefix()
    global_tables = free["make_tables"](bands, bands)
    parts = catalog["PARTS"]
    endpoints = [Fraction(k, parts) for k in range(parts+1)]
    intervals = list(zip(endpoints, endpoints[1:]))
    pending = {(*wi, *li): set(targets) for wi, li in product(intervals, repeat=2)}
    zero_reference = (arb(0),)*len(specs)
    stages = []
    log32 = arb(32).log()

    @cache
    def local_tables(members):
        tables = []
        for species in range(len(bands)):
            ref = [catalog["hull"](entries[n//2][0][species][rank] for n in members)
                   for rank in range(9)]
            target = [catalog["hull"](entries[n][0][species][rank] for n in members)
                      for rank in range(9)]
            tables.append([x-log32 for x in ref + 12*target])
        return tables

    survivors = set(targets)
    assert 0 <= max_depth <= catalog["DEPTH"]
    for depth in range(max_depth+1):
        if not pending:
            break
        survivors = set()
        children = {}
        for box, members in pending.items():
            tables = global_tables if depth == 0 else local_tables(tuple(sorted(members)))
            bounds = offsets.window(tables, box, zero_reference)
            active = {n for n in members if catalog["matching"](scores[n], bounds)}
            survivors.update(active)
            if active and depth < max_depth:
                children.update((child, active) for child in catalog["split"](box))
        stages.append({"parts_per_axis": parts*2**depth, "boxes": len(pending),
                       "remaining": len(survivors)})
        pending = children
    return survivors, stages


def magnetic_join(manifest, directory, rooted):
    """Check only already-published atomic segments that contain a fixed-reference root."""
    raw = manifest.read_bytes()
    assert sha256(raw).hexdigest() == MANIFEST_SHA
    data = json.loads(raw)
    indices = data["frozen"]["candidate_indices"] + data["extension"]["candidate_indices"]
    assert len(indices) == 3625 and digest(indices) == CATALOG_SHA
    ranks = {n: i for i, n in enumerate(indices, 1)}
    hits = {}
    for target in rooted:
        rank = ranks[target]
        first = 65 + 96*((rank-65)//96)
        last = min(first+95, len(indices))
        assert 65 <= first <= rank <= last
        hits.setdefault((first, last), []).append(target)
    classified, unknown = {}, set(rooted)
    for (first, last), wanted in sorted(hits.items()):
        path = directory / f"{first:04d}-{last:04d}.jsonl"
        try:
            raw = path.read_bytes()
        except FileNotFoundError:
            continue
        header, *rows, footer = map(json.loads, raw.splitlines())
        assert header == {"first":first, "last":last, "free_inertia":[518,518],
                          "gap_scale":10**12, "free_wilson_gap_lower":"1/10",
                          "inverse_error_upper":"1e-9"}
        assert [r["rank"] for r in rows] == list(range(first,last+1))
        assert [r["zero"] for r in rows] == indices[first-1:last]
        assert footer["statuses"] == dict(Counter(r["status"] for r in rows))
        certified = [r for r in rows if r["status"] == "invertible"]
        assert footer["indices"] == dict(Counter(str(r["I"]) for r in certified))
        assert footer["new_exclusions"] == sum(r["I"] != 3 for r in certified)
        for target in wanted:
            result = rows[ranks[target]-first]
            if result["status"] == "invertible":
                assert result["positive"] + result["negative"] == 1036
                assert result["I"] == result["negative"] - 518
                assert result["schur_ticks"] > 0 and result["wilson_ticks"] > 0
                classified[target] = result["I"]
                unknown.remove(target)
            emit("magnetic", segment=path.name, segment_sha256=sha256(raw).hexdigest(),
                 **result)
    return classified, sorted(unknown)


def newton_step(decade, tables, box):
    center = tuple(x.mid() for x in box)
    equal = decade["equal"]
    masses = (tables[0], decade["charged"]["high"])
    a, b, c = equal["taylor"]["end"](
        masses, *center, species_light=tables, split_down=True)
    values = (a-b, c-b)
    dw, dl = equal["transverse"]["sensitivity"](
        masses, *box, 1024, species_light=tables, split_down=True)
    a, b = dw
    c, d = dl
    det = a.mid()*d.mid()-b.mid()*c.mid()
    assert not det.contains(0)
    rows = tuple(tuple((v/det).mid() for v in row)
                 for row in ((d.mid(), -c.mid()), (-b.mid(), a.mid())))
    assert not (rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]).contains(0)

    image, margins = [], []
    for i, (u, v) in enumerate(rows):
        shift = u*values[0] + v*values[1]
        defect = (int(i == 0)-u*a-v*b, int(i == 1)-u*c-v*d)
        radius = sum(abs(x)*y.rad() for x, y in zip(defect, box, strict=True))
        image.append(center[i] - shift + arb(0, radius.upper()))
        margins.append(box[i].rad() - abs(shift) - radius)
    return tuple(image), tuple(margins)


def contains(box, enclosed):
    return all(a.contains(b) for a, b in zip(box, enclosed, strict=True))


def closed_window(decade, tables):
    w0, w1 = -arb(9)/20, -arb(2)/5
    l0, l1 = 12*arb(10).log(), 13*arb(10).log()
    window = (w0.union(w1), l0.union(l1))
    for row, shift in zip(tables, decade["flow"]["mass_shifts"](window[0]), strict=True):
        assert len(row) == 117 and all(-6 < t+shift < 0 for t in row)
        assert decade["charged"]["high"] + shift > 0
    pending = [(window, 0)]
    certificate = root = None
    visited = excluded = covered = unseen = 0
    trace = []
    for _ in range(128):
        if not pending:
            break
        box, depth = pending.pop()
        visited += 1
        image, margins = newton_step(decade, tables, box)
        trace.append({"box": list(map(ticks, box)), "image": list(map(ticks, image))})
        if not all(a.overlaps(b) for a, b in zip(box, image, strict=True)):
            excluded += 1
            continue
        narrowed = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
        if certificate is not None and contains(certificate, narrowed):
            covered += 1
            continue
        interior = w0 < box[0] < w1 and l0 < box[1] < l1
        if certificate is None and interior and all(m > 0 for m in margins):
            certificate, root = box, narrowed
            for _ in range(3):
                image, _ = newton_step(decade, tables, root)
                root = tuple(a.intersection(b) for a, b in zip(root, image, strict=True))
            covered += 1
            continue
        if depth >= 24:
            unseen += 1
            continue
        if any(b.rad() < a.rad()/2 for a, b in zip(box, narrowed, strict=True)):
            pending.append((narrowed, depth+1))
            continue
        axis = int(40*narrowed[0].rad() < narrowed[1].rad())
        cut = narrowed[axis]
        for part in (cut.lower().union(cut.mid()), cut.mid().union(cut.upper())):
            child = list(narrowed)
            child[axis] = part
            pending.append((tuple(child), depth+1))

    unknown = unseen + len(pending)
    result = {"status": ("undecided" if unknown else "unique_root" if root else "excluded"),
              "visited": visited, "excluded_boxes": excluded, "covered_boxes": covered,
              "unresolved_boxes": unknown, "trace": trace}
    if root is not None:
        w, length = root
        result["root"] = {"w_e12": ticks(w), "L_e12": ticks(length),
                          "energy_GeV": ticks(1000*length.exp(), scale=1),
                          "contraction_box_e12": list(map(ticks, certificate))}
    return result


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True,
                        help="Replay path extracted with git archive at the pinned baseline")
    prior = parser.add_mutually_exclusive_group(required=True)
    prior.add_argument("--union", type=Path, help="JSON containing pinned remaining_indices")
    prior.add_argument("--prior-replay", type=Path, help="Stdout of the pinned catalogue filter")
    parser.add_argument("--extension-codes", type=Path, help="Optional pinned 5000 height codes")
    parser.add_argument("--projection-depth", type=int, choices=range(4), default=3,
                        help="Use zero for only the common 8x8 pass before interval Newton")
    parser.add_argument("--magnetic-manifest", type=Path, help="Pinned magnetic candidate manifest")
    parser.add_argument("--magnetic-dir", type=Path, help="Directory of atomic magnetic segments")
    args = parser.parse_args()
    if (args.magnetic_manifest is None) != (args.magnetic_dir is None):
        parser.error("--magnetic-manifest and --magnetic-dir must be supplied together")
    sources = args.sources.resolve()
    ctx.prec = 192
    ctx.threads = 1
    targets = target_indices(sources, args.union, args.prior_replay)
    assert len(targets) == 174
    emit("inputs", baseline=BASELINE, union_sha256=UNION_SHA, last_n=LIMIT,
         targets=targets, prior_joint_excluded=LIMIT-len(targets))
    catalog = load(sources, "catalog-free-reference-gauge-filter")
    indexed = load(sources, "indexed-reference-two-tower")
    zeros = catalog["zeros"]
    square, decade, model = indexed["load_model"](sources)
    bands = catalog["tower"]["rank_bounds"](model)
    codes = heights(zeros, args.extension_codes)
    required = sorted({*targets, *(n//2 for n in targets)})
    certify_heights(indexed, codes, required)
    angles = {n: indexed["clock_angles"](model, zeros["height_ball"](codes[n-1]))
              for n in required}
    # Public point enclosure uses a geometry placeholder in the first two tuple items.
    entries = catalog["energy_at_angles"](
        model, bands, {n: (None, None, pair) for n, pair in angles.items()})
    survivors, stages = projection_filter(catalog, bands, entries, targets, args.projection_depth)
    emit("projection", excluded=sorted(set(targets)-survivors), survivors=sorted(survivors),
         stages=stages)

    @cache
    def spectrum(n):
        try:
            return decade["charged"]["phase_spectra"](model, indexed["phases"](angles[n]))
        except AssertionError:
            return indexed["tower_box"](square, model, angles[n], arb(0))

    counts = Counter()
    rooted, undecided = [], []
    for target in targets:
        n = target//2
        if target not in survivors:
            result = {"status": "projection_excluded"}
        else:
            try:
                tables = indexed["tables"](spectrum(n), spectrum(target))
                result = closed_window(decade, tables)
            except (AssertionError, ArithmeticError) as exc:
                result = {"status": "undecided", "failed_certificate": str(exc)}
        status = result["status"]
        counts[status] += 1
        if "root" in result:
            rooted.append(target)
        if status == "undecided":
            undecided.append(target)
        emit("pair", n=n, target=target, reference_code=codes[n-1],
             target_code=codes[target-1], **result)
    assert sum(counts.values()) == len(targets)
    indices, magnetic_unknown = {}, rooted
    if rooted and args.magnetic_manifest is not None:
        indices, magnetic_unknown = magnetic_join(args.magnetic_manifest, args.magnetic_dir, rooted)
    joint_positive = sorted(n for n, i in indices.items() if i == 3)
    joint_unknown = sorted(set(magnetic_unknown) | (set(undecided)-indices.keys()))
    joint_excluded = LIMIT - len(joint_positive) - len(joint_unknown)
    emit("summary", counts=dict(counts), targets_with_gauge_root=rooted,
         targets_with_gauge_undecided=undecided, even_targets_sha256=digest(targets),
         joint_positive_targets=joint_positive, joint_unresolved_targets=joint_unknown,
         joint_excluded_n=joint_excluded)


if __name__ == "__main__":
    main()
