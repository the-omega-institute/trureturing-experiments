#!/usr/bin/env python3
"""Bound the phase of the reconstructed kernel across the entire CKM box."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
PARENT = "ch39-natural-coherent-two-prime-five-zeros"
PARENT_CODE_SHA = "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d"
PARENT_DATA_SHA = "1bbef722d770a9c0b2fea903873a204b32b2af9d665e9940a4933cc4ea34f0b3"
CANDIDATES = ((1, 29, 431), (9246927185, 29, 443), (17407131733, 31, 389))
GAP = Fraction(1, 2000)
MAX_DEPTH = 36


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def checked_file(suffix, expected_sha):
    path = ROOT / (PARENT + suffix)
    require(sha256(path.read_bytes()).hexdigest() == expected_sha, f"SHA-256: {path.name}")
    return path


def adjoint(matrix):
    return matrix.conjugate().transpose()


def cover(bounds, model, axes, eliminated_angles, interval):
    theta23, theta13 = map(interval, bounds)
    derived = eliminated_angles(theta23, theta13, model)
    require(derived is not None, "recoverable theta12 on the free rectangle")
    theta12, cosine = derived
    if not theta12.overlaps(axes[0]):
        return None, "theta12"
    if not cosine.overlaps(axes[3]):
        return None, "cos_delta"
    theta12 = theta12.intersection(axes[0])
    delta = cosine.intersection(axes[3]).acos()
    require(delta.is_finite(), "positive arccos branch")
    return (theta12, theta23, theta13, delta), None


def source_data(height, p, q, permutation):
    alpha, beta = (acb(0, -height * arb(prime).log()).exp() / arb(prime).sqrt()
                   for prime in (p, q))
    kernel = ((alpha * beta).conjugate(), -(alpha + beta).conjugate(), acb(1))
    a2, b2 = arb(1) / (p * q), abs(alpha + beta)**2
    norm2 = 1 + a2 + b2
    squared = (a2 / norm2, b2 / norm2, 1 / norm2)
    model = tuple(squared[j] for j in permutation)
    light = tuple(kernel[j] / norm2.sqrt() for j in permutation)
    sources = acb_mat([[alpha**j, beta**j] for j in permutation])
    adj = adjoint(sources)
    gram = adj * sources
    gram_det = gram.det().real
    require(gram_det > 0, "two independent source columns")
    left = gram.inv() * adj
    require(all(x > 0 for x in model), "nonzero light components")
    return alpha, beta, left, light, model, gram_det


def kernel_enclosure(angles, left, light, model, rho, matrix):
    v, _, _ = matrix((*angles, rho))
    # At a compatible point D_i = W_i/V_id = W_i conjugate(V_id)/|W_i|².
    # The second expression avoids interval complex division by the light column.
    phases = [light[i] * acb(v[i][0]).conjugate() / model[i] for i in range(3)]
    heavy = acb_mat([[phases[i] * v[i][j] for j in (1, 2)] for i in range(3)])
    factors = left * heavy
    # This is exactly L D G D† L†, evaluated by the two spectral factors.
    kpp, kqq = (rho * abs(factors[i, 0])**2 + abs(factors[i, 1])**2 for i in range(2))
    kpq = (rho * factors[0, 0] * factors[1, 0].conjugate()
           + factors[0, 1] * factors[1, 1].conjugate())
    if not (kpp > 0 and kqq > 0):
        return None, None, v
    return kpq.imag / (kpp * kqq).sqrt(), (kpp, kpq.real, kpq.imag, kqq), v


def physical_enclosure(v, light_squared):
    # The analytic projection identity yields D V as the full eigenbasis.
    # Use the fixed light moduli and directly enclose all other moduli and J.
    moduli = [light_squared[i] if j == 0 else abs(v[i][j])**2
              for i in range(3) for j in range(3)]
    jarlskog = (v[0][0] * v[1][1] * (v[0][1] * v[1][0]).conjugate()).imag
    require(jarlskog > 0, "positive oriented CKM J in every retained box")
    return (*moduli, jarlskog)


def update_ranges(ranges, values):
    return [
        (min(old_lo, value.lower()), max(old_hi, value.upper()))
        for (old_lo, old_hi), value in zip(ranges, values, strict=True)
    ]


def scan(height, candidate, witness, parent, matrix):
    n, p, q = candidate
    permutation = tuple(witness["permutation"])
    require(permutation == (2, 1, 0), "published CKM row permutation")
    alpha, beta, left, light, model, gram_det = source_data(height, p, q, permutation)
    angle_box = parent["ANGLE_BOX"]
    rational, interval = parent["rational"], parent["interval"]
    eliminated = parent["eliminated_angles"]
    rho = rational(Fraction(1, 2500))
    axes = [interval(axis) for axis in angle_box]
    axes[3] = axes[3].cos()
    domain = tuple(tuple(map(Fraction, angle_box[i])) for i in (1, 2))

    def evaluate_point(point):
        t23, t13 = map(rational, point)
        t12, cosine = eliminated(t23, t13, model)
        angles = (t12, t23, t13, cosine.acos())
        if all(rational(lo) < x < rational(hi) for x, (lo, hi) in zip(angles, angle_box)):
            phase, _, _ = kernel_enclosure(angles, left, light, model, rho, matrix)
            require(phase is not None and phase < 0, "nonzero certified witness")
            return phase, angles
        return None, None

    best_point = tuple(map(Fraction, witness["free_coordinates"]))
    best, best_angles = evaluate_point(best_point)
    require(best is not None, "original interior witness")
    pending = [(domain, 0)]
    count = Counter()
    terminal_depth = Counter()
    phase_and_kernel = [(arb.pos_inf(), arb.neg_inf())] * 5
    moduli_and_j = [(arb.pos_inf(), arb.neg_inf())] * 10
    while pending:
        bounds, depth = pending.pop()
        count["examined"] += 1
        angles, rejected_by = cover(bounds, model, axes, eliminated, interval)
        if rejected_by:
            count[f"excluded_{rejected_by}"] += 1
            terminal_depth[depth] += 1
            continue
        midpoint = tuple((lo + hi) / 2 for lo, hi in bounds)
        point_phase, point_angles = evaluate_point(midpoint)
        if point_phase is not None and point_phase.lower() > best.lower():
            best, best_angles, best_point = point_phase, point_angles, midpoint
        phase, kernel_values, v = kernel_enclosure(angles, left, light, model, rho, matrix)
        if phase is not None and phase < 0 and phase.upper() < best.lower() + rational(GAP):
            count["enclosed"] += 1
            terminal_depth[depth] += 1
            phase_and_kernel = update_ranges(phase_and_kernel, (phase, *kernel_values))
            moduli_and_j = update_ranges(moduli_and_j, physical_enclosure(v, model))
            continue
        require(depth < MAX_DEPTH, f"unresolved closed box at ordinal {n}: {bounds}")
        count["split"] += 1
        axis = depth % 2
        for segment in ((bounds[axis][0], midpoint[axis]), (midpoint[axis], bounds[axis][1])):
            child = list(bounds)
            child[axis] = segment
            pending.append((tuple(child), depth + 1))

    count["unresolved"] = 0
    require(count["enclosed"] and count["examined"] == 2 * count["split"] + 1,
            "complete binary tree")
    require(sum(Fraction(number, 2**depth) for depth, number in terminal_depth.items()) == 1,
            "terminal closed boxes cover the entire free rectangle")
    phase_lo, phase_hi = phase_and_kernel[0]
    require(phase_lo < best.lower() <= best.upper() < phase_hi < 0,
            "certified negative upper bound and interior witness")
    require(phase_hi - best.lower() < rational(GAP), "near-sharp upper bound")

    outward = parent["outward"]

    def edges(value):
        lo, hi = value
        return [outward(lo)[0], outward(hi)[1]]

    spectra = [edges(bounds) for bounds in moduli_and_j[:9]]
    kpp, kpq_real, kpq_imag, kqq = map(edges, phase_and_kernel[1:])
    determinant = rho / gram_det
    # Independently diagonalize the reconstructed Gram at the near-upper witness.
    readout = parent["reconstruct"](alpha, beta, permutation, best_angles, matrix)
    return {
        "ordinal": n, "p": p, "q": q, "permutation": permutation,
        "box_counts": dict(count), "terminal_depth_counts": dict(sorted(terminal_depth.items())),
        "phase_range": edges(phase_and_kernel[0]),
        "all_compatible_K": {"K_pp": kpp, "Re_K_pq": kpq_real, "Im_K_pq": kpq_imag, "K_qq": kqq},
        "all_compatible_det_K": outward(determinant),
        "all_compatible_J": edges(moduli_and_j[9]),
        "all_compatible_CKM_modulus_squared": [spectra[i:i + 3] for i in range(0, 9, 3)],
        "near_upper_witness": {
            "theta23_theta13": list(map(str, best_point)),
            "phase_range": outward(best),
            "direct_gram_readout": readout,
        },
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    parent = run_path(str(checked_file(".py", PARENT_CODE_SHA)))
    previous = json.loads(checked_file(".json", PARENT_DATA_SHA).read_text())
    phase, ckm = [parent["source"](*entry) for entry in parent["SOURCES"]]
    outer, inner = [phase["load_source"](*entry) for entry in phase["SOURCES"]]
    records = {row[2]: row[4] for row in inner["WITNESSES"]}
    surviving = {}
    for row in previous["ordinals"]:
        for item in row["component_survivors"]:
            require(item["status"] in ("inside", "outside"), "resolved prior enumeration")
            if item["status"] == "inside":
                surviving[row["ordinal"], item["p"], item["q"]] = (row, item)
    require(tuple(surviving) == CANDIDATES, "precisely the three published survivors")

    results = []
    for candidate, (row, witness) in surviving.items():
        n = candidate[0]
        height, evidence = parent["height_for"](
            n, outer["hardy_sign"], records, inner["DYADIC_DENOMINATOR"]
        )
        require(evidence["height"] == row["zero"]["height"], "recomputed published height box")
        result = scan(height, candidate, witness, parent, ckm["matrix"])
        result["zero"] = evidence
        results.append(result)

    weakest = max(results, key=lambda row: row["phase_range"][1])
    strict_ceiling = Fraction(22318, 100000)
    require(Fraction(weakest["phase_range"][1], parent["SCALE"]) < -strict_ceiling,
            "uniform phase bound across all three ordinals")
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "prior_enumeration_sha256": PARENT_DATA_SHA,
        "precision_bits": ctx.prec,
        "bounds_denominator": parent["SCALE"],
        "angle_box_closed": parent["ANGLE_BOX"],
        "positive_delta_branch": True,
        "normalized_squared_mass_spectrum": ["0", "1/2500", "1"],
        "source_phase_order": "p<q; Im(S_0p K_pq conjugate(S_0q))",
        "upper_bound_witness_gap_lt": str(GAP),
        "uniform_strict_upper": str(-strict_ceiling),
        "weakest_ordinal": weakest["ordinal"],
        "results": results,
    }, indent=2))


if __name__ == "__main__":
    main()
