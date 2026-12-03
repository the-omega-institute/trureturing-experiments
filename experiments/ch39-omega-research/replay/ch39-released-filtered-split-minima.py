"""Exact fixed-metric action minima for determinant-one parallel five-line splits."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from operator import add
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PIN = "05314bb14a56f706f039b081dccd328b4a1fa6b3"
PRIOR = "ch39-filtered-flux-lift-gap"
PRIOR_CODE = "25f63f0463fe873a7094121eeffc9b2f016b17c03e9abce346662cd99b3b3069"
PRIOR_CERTIFICATE = "c275d10e55038674b66fa8f78c047d74c1a9c23838a649c2e409786fe7bdf5d8"
PAIRS = tuple(combinations(range(4), 2))
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,) * 4,)
ZERO = (0,) * 6
LINE_FLOOR = 170

PLUS_THREE = ((-1, -1, 1, 0, 0, -1), (0, 1, 0, 0, -1, 0), (1, 0, -1, 0, 1, 1))
FOUR_LINE_TRIAL = (
    (-1, -1, 1, 1, -1, -1), (0, 1, 0, -1, 0, 1),
    (0, 0, -1, -1, 1, -1), (1, 0, 0, 1, 0, 1),
)
FIVE_LINE_TRIAL = (
    (-1, -1, 1, -1, 0, -1), (-1, -1, 1, -1, 1, -1), (0, 0, 0, 0, 1, 0),
    (1, 1, -1, 1, -1, 1), (1, 1, -1, 1, -1, 1),
)


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def negative(f):
    return tuple(-x for x in f)


def sum_flux(frame):
    return tuple(sum(column) for column in zip(*frame)) if frame else ZERO


def data(f):
    a, b, c, d, e, h = f
    faces = (a, b, c, d, e, h, -a-b-c, a-d-e, b+d-h, c+e+h)
    q = sum(x*x for x in faces)
    zero_count = sum(x % 169 == 0 for x in faces)
    return (17 + zero_count**2)*q, a*h - b*e + c*d, q, zero_count


def squared_ball(dim, cap):
    if dim == 0:
        yield ()
        return
    radius = isqrt(cap)
    for coordinate in range(-radius, radius + 1):
        for tail in squared_ball(dim - 1, cap - coordinate**2):
            yield (coordinate, *tail)


def catalogue(cut):
    rows = {}
    for f in squared_ball(6, cut // 17):
        row = data(f)
        if 0 < row[0] <= cut:
            rows[f] = row
    return rows


def form_matrix(f):
    a, b, c, d, e, h = f
    return ((0, a, b, c), (-a, 0, d, e), (-b, -d, 0, h), (-c, -e, -h, 0))


def wedge_basis_sign(pair, complement):
    sequence = pair + complement
    if len(set(sequence)) != 4:
        return 0
    return (-1)**sum(i > j for i, j in combinations(sequence, 2))


def independent_catalogue(cut):
    inverse = tuple(tuple(1 + int(i == j) for j in range(4)) for i in range(4))
    gram = [[inverse[i][k]*inverse[j][l] - inverse[i][l]*inverse[j][k]
             for k, l in PAIRS] for i, j in PAIRS]
    face_forms = [
        tuple(a[i]*b[j] - a[j]*b[i] for i, j in PAIRS)
        for a, b in combinations(STEPS, 2)
    ]
    wedge = [[wedge_basis_sign(pair, complement) for complement in PAIRS] for pair in PAIRS]
    radius = isqrt(cut // 17)
    rows = {}
    for f in product(range(-radius, radius + 1), repeat=6):
        if not 0 < sum(x*x for x in f) <= cut // 17:
            continue
        powers = [sum(x*y for x, y in zip(coeffs, f)) for coeffs in face_forms]
        z = sum(power % 169 == 0 for power in powers)
        q = sum(f[i]*f[j]*gram[i][j] for i in range(6) for j in range(6))
        cost = q*(17+z*z)
        if cost <= cut:
            twice_index = sum(f[i]*f[j]*wedge[i][j] for i in range(6) for j in range(6))
            require(twice_index % 2 == 0, "integral half wedge square")
            rows[f] = (cost, twice_index//2, q, z)
    return rows


def flux_order(rows, line_count, cut):
    edge_cap = cut - (line_count - 1)*LINE_FLOOR
    vectors = sorted((f for f in rows if rows[f][0] <= edge_cap), key=lambda f: (rows[f][0], f))
    return vectors, [rows[f][0] for f in vectors]


def joined_frames(rows, line_count, cut):
    """Choose the least expensive prefix, then join to its required pair sum."""
    vectors, costs = flux_order(rows, line_count, cut)
    pair_cut = cut - (line_count - 2)*LINE_FLOOR
    pairs = defaultdict(list)
    for i, fi in enumerate(vectors):
        if 2*costs[i] > pair_cut:
            break
        for j in range(i, len(vectors)):
            total = costs[i] + costs[j]
            if total > pair_cut:
                break
            pairs[tuple(map(add, fi, vectors[j]))].append((i, j, total))

    def visit(prefix, flux, spent, start, remaining):
        if remaining == 2:
            for i, j, total in pairs.get(negative(flux), ()):
                if i >= start and spent + total <= cut:
                    yield tuple(sorted(prefix + (vectors[i], vectors[j])))
            return
        for i in range(start, len(vectors)):
            cost = costs[i]
            if spent + remaining*cost > cut:
                break
            f = vectors[i]
            yield from visit(prefix + (f,), tuple(map(add, flux, f)), spent+cost, i, remaining-1)

    return visit((), ZERO, 0, 0, line_count)


def direct_frames(rows, line_count, cut):
    """Search prefixes of individual lines, then complete with the last one."""
    vectors, costs = flux_order(rows, line_count, cut)
    positions = {f: j for j, f in enumerate(vectors)}

    def visit(prefix, needed, remaining_budget, start, remaining):
        if remaining == 1:
            pos = positions.get(needed, -1)
            if pos >= start and costs[pos] <= remaining_budget:
                yield tuple(sorted(prefix + (needed,)))
            return
        for i in range(start, len(vectors)):
            cost = costs[i]
            if remaining*cost > remaining_budget:
                break
            f = vectors[i]
            yield from visit(
                prefix + (f,), tuple(x-y for x, y in zip(needed, f)),
                remaining_budget-cost, i, remaining-1,
            )

    return visit((), ZERO, cut, 0, line_count)


def weighted_stress_times_ten(frame):
    entries = [(i, j) for i in range(4) for j in range(i, 4)]
    stress = [0]*len(entries)
    # Ordered upper triangle including the diagonal.
    for f in frame:
        cost, _, q, _ = data(f)
        if not q:
            continue
        matrix = form_matrix(f)
        for n, (i, j) in enumerate(entries):
            contraction = sum(a*b for a, b in zip(matrix[i], matrix[j])) + sum(matrix[i])*sum(matrix[j])
            stress[n] += (cost//q)*(10*contraction - q*(5*int(i == j)-1))
    return stress


def reflected(frame):
    return tuple(sorted((-a, d, e, b, c, h) for a, b, c, d, e, h in frame))


def record(frame):
    frame = tuple(frame) + (ZERO,)*(5-len(frame))
    rows = [data(f) for f in frame]
    return {
        "fluxes": frame,
        "line_filtered_energies": [r[0] for r in rows],
        "line_indices": [r[1] for r in rows],
        "line_plain_energies": [r[2] for r in rows],
        "line_zero_faces_mod_169": [r[3] for r in rows],
        "weighted_stress_times_ten": weighted_stress_times_ten(frame),
    }


def totals(frame, rows):
    return sum(rows[f][0] for f in frame), sum(rows[f][1] for f in frame)


def census(rows, frames):
    return Counter(totals(frame, rows) for frame in frames)


def verified_previous():
    path = HERE / f"{PRIOR}.py"
    require(sha256(path.read_bytes()).hexdigest() == PRIOR_CODE, "pinned replay source")
    certificate = run_path(str(path))["replay"]()
    exact_stdout = (json.dumps(certificate, indent=2) + "\n").encode()
    require(sha256(exact_stdout).hexdigest() == PRIOR_CERTIFICATE, "pinned replay output")
    return certificate


def compare_searches(primary, independent, active, cut):
    main = set(joined_frames(primary, active, cut))
    check = set(direct_frames(independent, active, cut))
    require(main == check, f"independent determinant match at active={active}, cut={cut}")
    for frame in main:
        require(sum_flux(frame) == ZERO, "zero flux sum")
        cost, index = totals(frame, primary)
        mirror = reflected(frame)
        require(mirror in main and totals(mirror, primary) == (cost, -index), "orientation reversal")
    return main


def replay():
    prior = verified_previous()
    reference = tuple(map(tuple, prior["reference"]["fluxes"]))
    reference_energy = sum(data(f)[0] for f in reference)
    require(reference_energy == 1290, "reference action")
    require(sum_flux(reference) == ZERO, "reference determinant")
    require(sum(data(f)[1] for f in reference) == 3, "reference index")
    require(not any(weighted_stress_times_ten(reference)), "reference zero stress")
    trials = (PLUS_THREE, FOUR_LINE_TRIAL, FIVE_LINE_TRIAL)
    cuts = {}
    for frame in trials:
        require(sum_flux(frame) == ZERO and all(f != ZERO for f in frame), "admissible trial")
        require(sum(data(f)[1] for f in frame) == 3, "trial index +3")
        cuts[len(frame)] = sum(data(f)[0] for f in frame)
    main_cut = cuts[3]
    require(max(cuts.values()) <= reference_energy, "trial cutoff")
    cap = max(main_cut-LINE_FLOOR, *(cut-(n-1)*LINE_FLOOR for n, cut in cuts.items()))
    primary = catalogue(cap)
    independent = independent_catalogue(cap)
    require(primary == independent, "independent catalogue equality")
    require(min(row[0] for row in primary.values()) == LINE_FLOOR, "attained line floor")
    require(all(primary[negative(f)] == row for f, row in primary.items()), "line duality")

    main = [()] + sorted(compare_searches(primary, independent, 2, main_cut))
    main += sorted(compare_searches(primary, independent, 3, main_cut))
    require(4*LINE_FLOOR > main_cut, "four and five lines excluded at main cutoff")
    sectors = {}
    for index in range(-3, 4):
        candidates = sorted((cost, frame) for frame in main
                            for cost, signed in (totals(frame, primary),) if signed == index)
        minimum, witness = candidates[0]
        sectors[str(index)] = {
            "minimum_filtered_energy": minimum,
            "curvature_multisets_at_minimum": sum(e == minimum for e, _ in candidates),
            "witness": record(witness),
        }
    require(all(sectors[str(i)]["minimum_filtered_energy"] == sectors[str(-i)]["minimum_filtered_energy"]
                for i in (1, 2, 3)), "opposite sectors")
    require(sectors["3"]["minimum_filtered_energy"] == main_cut, "sharp main trial")
    levels = census(primary, main)
    first_positive_zero = min(e for e, i in levels if i == 0 and e > 0)

    rank_rows = {}
    for active, cut in cuts.items():
        frames = ([f for f in main if len(f) == 3] if active == 3
                  else compare_searches(primary, independent, active, cut))
        index_three = sorted((cost, frame) for frame in frames
                             for cost, signed in (totals(frame, primary),) if signed == 3)
        minimum, witness = index_three[0]
        minimizers = [f for e, f in index_three if e == minimum]
        rank_rows[str(active)] = {
            "trial_cut": cut,
            "catalogue_size_after_line_bound": len(flux_order(primary, active, cut)[0]),
            "multisets_within_cut_all_indices": len(frames),
            "minimum_filtered_energy": minimum,
            "curvature_multisets_at_minimum": len(minimizers),
            "distinct_nonzero_flux_counts_at_minimum": dict(sorted(Counter(len(set(f)) for f in minimizers).items())),
            "zero_stress_multisets_at_minimum": sum(not any(weighted_stress_times_ten(f)) for f in minimizers),
            "witness": record(witness),
            "distinct_nonzero_flux_witness": record(next(f for f in minimizers if len(set(f)) == active)),
        }

    return {
        "source_commit": PIN,
        "source_replay_sha256": PRIOR_CODE,
        "source_certificate_sha256": PRIOR_CERTIFICATE,
        "half_grid_with_records": prior["half_grid"]["attainable_energy_index_pairs"],
        "coordinate_order": ["12", "13", "14", "23", "24", "34"],
        "normalization": "S_F = (2*pi)^2 / sqrt(5) * filtered_energy",
        "reference_energy": reference_energy,
        "reference": record(reference),
        "nonzero_line_floor": LINE_FLOOR,
        "main_inclusive_cut": main_cut,
        "catalogue_cap": cap,
        "catalogue_size": len(primary),
        "first_positive_filtered_energy_at_index_zero": first_positive_zero,
        "global_split_minima_by_signed_index": sectors,
        "index_plus_three_by_nonzero_line_count": rank_rows,
        "levels_through_main_cut": [
            {"filtered_energy": e, "index": i, "curvature_multisets": count}
            for (e, i), count in sorted(levels.items())
        ],
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
