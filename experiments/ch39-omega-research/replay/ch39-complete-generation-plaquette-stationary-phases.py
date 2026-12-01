"""Certify stationary phases of the 15-weight Wilson plaquette trace."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import combinations
from pathlib import Path
import os

for variable in (
    "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
SOURCE = "ch39-magnetic-action-stationary-phases"
SOURCE_SHA = "353e7a13e8b63d0150b253f054412bfac6facd8881a46d66c5dd3756ddbdd077"
# Signed line powers, with each color included.
POWERS = {
    "Q": (1, 0) * 3, "L": (-1, -2), "u^c": (-2,) * 3,
    "d^c": (1,) * 3, "e^c": (3,),
}
PAIR_CENTERS = (
    (218180563, 6464345740324),
    (325420235, 6915710612988),
    (1213867794, 2583285843848),
    (2382388465129, 7444948222150),
    (2385088115286, 6442363004406),
    (2386200984718, -469100931),
    (2389548075808, 6886635993149),
    (2391202064960, 5000268881023),
    (2393559143247, 2561364002654),
    (2396951751553, 3549204403229),
    (2400525028866, 3114618916534),
    (3324116992038, 2572740382572),
    (3324227270231, 7480119267123),
    (3324311161076, 5002198088406),
    (3326701209196, 3163285064748),
    (3326776276600, 6823183639882),
    (3327169078317, 15094342),
    (3327950105958, 3575690498359),
    (3328992585257, 6413939466314),
    (4062854662751, 2559145864396),
    (4063273505974, 3125551667217),
    (4069148471731, 3545231303119),
    (4070310095937, 7387459719928),
    (4070505753126, 5001364667752),
    (4071096792062, 830088583),
    (4079373488056, 6881565149011),
    (4085759566413, 6471304918246),
    (4981190575236, 3588677719383),
    (4982296058113, 8339605062111),
    (4989667404089, 7839603104372),
)
ISOLATOR_RADIUS = 1024
INDEX_RADIUS_TICKS = 10


def trace_harmonics(addresses):
    line_counts = Counter(abs(k) for weights in POWERS.values() for k in weights)
    assert line_counts == {0: 3, 1: 7, 2: 4, 3: 1}
    harmonics = Counter()
    trace_constant, face_count, zero_addresses = 0, 0, 0
    for p, q, count in addresses:
        face_count += count
        for power, multiplicity in line_counts.items():
            if power and (p or q):
                harmonics[power*p, power*q] += multiplicity*count
            else:
                trace_constant += multiplicity*count
        if not p and not q:
            zero_addresses += count
    assert face_count == 285610 and zero_addresses == 284220
    assert trace_constant == 4267470 and sum(harmonics.values()) == 16680
    assert trace_constant + sum(harmonics.values()) == 15*face_count
    return [(*mode, n) for mode, n in sorted(harmonics.items())], {
        "face_count": face_count,
        "zero_address_count": zero_addresses,
        "line_counts_by_absolute_power": line_counts,
        "constant_from_zero_power_weights": line_counts[0]*face_count,
        "raw_trace_fourier_constant": trace_constant,
        "raw_trace_at_identity": 15*face_count,
        "normalized_action_fourier_constant": sum(harmonics.values()),
    }


def reflect(center, scale):
    return tuple((-tick+scale//16) % scale-scale//16 for tick in center)


def radius_box(center, scale):
    return tuple(arb(arb(tick)/scale, arb(INDEX_RADIUS_TICKS)/scale)
                 for tick in center)


def certify_stationary(faces, replay, tau):
    scale = replay.PHASE_SCALE
    centers = replay.FIXED + PAIR_CENTERS
    full_centers = set(centers) | {reflect(center, scale) for center in centers}
    assert len(full_centers) == 64
    domain_lo, domain_hi = -arb(1)/16, arb(15)/16
    roots = {}
    for center in sorted(full_centers):
        isolator = tuple(arb(arb(tick)/scale, arb(1)/ISOLATOR_RADIUS)
                         for tick in center)
        narrow = radius_box(center, scale)
        assert all(domain_lo < u < domain_hi for u in isolator)
        assert all(outer.contains_interior(inner)
                   for outer, inner in zip(isolator, narrow, strict=True))
        replay.krawczyk(faces, isolator, tau)
        enclosed = replay.krawczyk(faces, narrow, tau)
        if center in replay.FIXED:
            # All the sine arguments are integer multiples of pi.
            enclosed = tuple(arb(tick)/scale for tick in center)
            assert replay.derivatives(faces, enclosed)[0] == (0, 0)
        kind = replay.hessian_kind(faces, enclosed)
        roots[center] = replay.Stationary(center, isolator, enclosed, kind)
    for first, second in combinations(roots.values(), 2):
        assert any(not a.overlaps(b)
                   for a, b in zip(first.isolator, second.isolator, strict=True))
    for root in roots.values():
        image = roots[reflect(root.center, scale)]
        assert root.kind == image.kind
        for left, right in zip(root.enclosure, image.isolator, strict=True):
            if root.center not in replay.FIXED:
                # The wrapped reflection of the root must be in its paired isolator.
                shift = (left.mid() + right.mid()).floor()
                if (left.mid() + right.mid() - shift) > arb(1)/2:
                    shift += 1
                assert right.contains_interior(shift-left)
    return roots


def signed_cover(faces, roots, replay):
    # A partition by closed dyadic boxes includes both period seams and every edge.
    scale = replay.GRID
    span = (-scale//16, 15*scale//16)
    pending = [(span, span)]
    counts = Counter()
    while pending:
        cell = pending.pop()
        box = tuple(arb(lo+hi, hi-lo)/(2*scale) for lo, hi in cell)
        gradient, _ = replay.derivatives(faces, box)
        for axis, value in enumerate(gradient, start=1):
            if value > 0:
                counts[f"g{axis}_positive"] += 1
                break
            if value < 0:
                counts[f"g{axis}_negative"] += 1
                break
        else:
            if any(all(outer.contains(inner) for outer, inner in
                       zip(root.isolator, box, strict=True))
                   for root in roots.values()):
                counts["inside_isolator"] += 1
                continue
            axis = int(cell[1][1]-cell[1][0] > cell[0][1]-cell[0][0])
            lo, hi = cell[axis]
            mid = (lo+hi)//2
            assert lo < mid < hi, cell
            for interval in ((lo, mid), (mid, hi)):
                child = list(cell)
                child[axis] = interval
                pending.append(tuple(child))
            counts["split"] += 1
    assert counts.total() == 2*counts["split"] + 1
    return dict(counts)


def action_ticks(faces, root, replay):
    if root.center in replay.FIXED:
        half = replay.PHASE_SCALE//2
        x, y = (tick//half for tick in root.center)
        value = 2*replay.ACTION_SCALE*sum(n for p, q, n in faces if (p*x+q*y) % 2)
        return [value, value]
    return replay.action_ticks(faces, root)


def certify_minima(ranked, tau, replay):
    wilson = replay.load("ch39-free-reference-candidate-magnetic-index")
    data = wilson.prepare()
    free = {"status": "invertible", "I": 0, "negative": 518, "positive": 518,
            "wilson_ticks": wilson.SCALE//10}
    hits = Counter()
    for rank, (action, root) in enumerate(ranked, start=1):
        lines = {0: free}
        for power in (1, 2, 3):
            if root.center in replay.FIXED:
                # These phases have order at most two, so the powered point is exact.
                canonical = tuple(power*tick % replay.PHASE_SCALE for tick in root.center)
                if canonical == replay.FIXED[0]:
                    lines[power] = free
                    continue
                if power == 3:
                    lines[power] = lines[1]
                    continue
                phase = root.enclosure
            else:
                phase = radius_box(root.center, replay.PHASE_SCALE)
                assert all(box.contains_interior(value)
                           for box, value in zip(phase, root.enclosure, strict=True))
            lines[power] = wilson.certify(data, tuple(power*tau*x for x in phase))
            assert lines[power]["status"] == "invertible", (root.center, power)
        multiplicity = 1 if root.center in replay.FIXED else 2
        f1, f2, f3 = [lines[k]["I"] for k in (1, 2, 3)]
        hits["F1_equals_3"] += multiplicity*(f1 == 3)
        hits["all_three_singlet_lines_equal_3"] += multiplicity*(f1 == f2 == f3 == 3)
        representation_indices = {
            rep: sum(lines[abs(k)]["I"] for k in weights) for rep, weights in POWERS.items()
        }
        replay.emit({
            "action_rank": rank, "action_ticks": action,
            "minimum_center_ticks": root.center, "multiplicity": multiplicity,
            "line_indices_F1_F2_F3": [f1, f2, f3],
            "lines": {k: lines[k] for k in (1, 2, 3)},
            "representation_indices": representation_indices,
            "minimum_complete_wilson_ticks": min(row["wilson_ticks"] for row in lines.values()),
        })
    replay.emit({
        "gap_scale": wilson.SCALE, "non_torsion_wilson_radius_phase_ticks": INDEX_RADIUS_TICKS,
        "minimum_hits": dict(hits),
    })


def certify_height_guards(faces, low, fourth, replay, tau):
    heights = low.load("ch39-four-high-magnetic-targets.py")
    frequencies = fourth["clocks"]()
    for index in low.WITNESSES:
        _, proof = heights["certify_height"](index, lambda d: (1-arb(d)/1734).acos())
        height_scale = heights["HEIGHT_SCALE"]
        lo, hi = proof["guard_ticks_over_2_to_24"]
        guard = (arb(lo)/height_scale).union(arb(hi)/height_scale)
        phase = tuple(guard*f/tau-k for f, k in zip(frequencies, proof["turns"], strict=True))
        gradient, _ = replay.derivatives(faces, phase)
        slope = sum(f*g for f, g in zip(frequencies, gradient, strict=True))
        assert not slope.contains(0), (index, slope)
        action = sum(2*m*((p*phase[0]+q*phase[1]).sin_pi())**2 for p, q, m in faces)
        replay.emit({
            "height_guard": proof, "height_guard_scale": height_scale,
            "guard_gradient_in_radians": [g.str(16, more=True) for g in gradient],
            "guard_height_derivative": slope.str(16, more=True),
            "guard_action": action.str(16, more=True),
        })


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--stationary-only", action="store_true",
                        help="replay the full torus cover without Wilson or zero calculations")
    args = parser.parse_args()
    assert sha256((ROOT / (SOURCE + ".py")).read_bytes()).hexdigest() == SOURCE_SHA
    replay = import_module(SOURCE)
    ctx.prec, ctx.threads = 128, 1
    low = replay.load("ch39-magnetic-action-low-energy-density")
    fourth = low.load("ch39-prime-response-magnetic-fourth-moment.py")
    magnetic = low.load("ch39-fifth-root-index-torus.py")
    square, _, _ = fourth["square_replay"](magnetic)
    faces, constants = trace_harmonics(square["square_address_counts"])
    tau = 2*arb.pi()
    roots = certify_stationary(faces, replay, tau)
    cover = signed_cover(faces, roots, replay)
    counts = Counter(root.kind for root in roots.values())
    stationary = {center: action_ticks(faces, root, replay) for center, root in roots.items()}
    representatives = replay.FIXED + PAIR_CENTERS
    ranked = [(stationary[center], roots[center]) for center in representatives
              if roots[center].kind == "minimum"]
    ranked.sort()
    assert all(x[0][1] < y[0][0] for x, y in zip(ranked, ranked[1:]))
    replay.emit({
        "edge_sha256": square["edge_sha256"], "harmonics": faces, "trace": constants,
        "phase_scale": replay.PHASE_SCALE, "action_scale": replay.ACTION_SCALE,
        "isolator_radius": f"1/{ISOLATOR_RADIUS}", "cover": cover, "counts": dict(counts),
        "stationary_points": [[c, r.kind, stationary[c]] for c, r in roots.items()],
    })
    if not args.stationary_only:
        certify_minima(ranked, tau, replay)
        certify_height_guards(faces, low, fourth, replay, tau)


if __name__ == "__main__":
    main()
