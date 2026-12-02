#!/usr/bin/env python3
"""Test all pairs of seven counted zeros for shared nonnegative CKM amplitudes."""

from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx

SOURCES = {
    "ch39-natural-coherent-two-prime-five-zeros.json":
        "1bbef722d770a9c0b2fea903873a204b32b2af9d665e9940a4933cc4ea34f0b3",
    "ch39-six-actual-gauge-flavor-closure.json":
        "6cd72f20609ae46d88f0e8d23a45348799585b1fcac3a2524bf893ccefffd9f9",
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    "ch39-2852211511-two-prime-ckm.json":
        "c360bbcde7fca981b7ee9443609e08589474de3b2e832590157221f243f76dd8",
    "ch39-two-prime-schur-ckm.py":
        "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9",
    "ch39-integer-prime-clock-ckm.py":
        "1b0f2102c72fe5adaba4a4cdd3a8a1120049d9dd114b66bfa4d56024bb21e61d",
    "ch39-frozen-prime-amplitude-holdouts.py":
        "a4d54f6380e487a61de383ac00c21e1e0801d7dcfa3c10fe2ca809a44cb8c4e8",
}
ANCHORS = (1, 1_665_780_304, 2_852_211_511, 8_533_062_591, 9_246_927_185,
           11_261_467_729, 17_407_131_733)
FOCUS = 2_852_211_511
FIT_COMMIT = "32aba0a60bb11c06c7a4e5e2d2b587c59e4523f5"
TILES = 2
GRID_SIZES = (4, 8, 16, 32)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    path = Path(__file__).with_name(name)
    data = path.read_bytes()
    require(sha256(data).hexdigest() == SOURCES[name], f"source digest: {name}")
    return json.loads(data) if path.suffix == ".json" else run_path(str(path))


def certify_phases(outer, inner, hardy, outward):
    evidence, phases = {}, {}
    for row in (*outer["outer_rows"], *inner["ordinals"]):
        n, zero = row["ordinal"], row["zero"]
        # Reuse the first zero's published height to place strict dyadic
        # Hardy-sign guards. The other six already have exact nested guards.
        if n == 1:
            lo, hi = (arb(tuple(t)) for t in zero["height"])
            scale = 2**100
            inner_lo = (lo * scale).floor() / scale
            inner_hi = (hi * scale).ceil() / scale
            outer_lo, outer_hi = arb(14), arb(15)
        else:
            inner_lo, inner_hi = (arb(tuple(t)) for t in zero["inner"])
            outer_lo, outer_hi = (arb(value) / zero["outer_denominator"] for value in zero["outer"])
        guards = (outer_lo, inner_lo, inner_hi, outer_hi)
        require(all(t.is_exact() for t in guards) and outer_lo < inner_lo < inner_hi < outer_hi,
                f"nested exact dyadic guards at {n}")
        counts = tuple(t.zeta_nzeros() for t in (outer_lo, outer_hi))
        require(all(count.is_exact() for count in counts) and counts == (n - 1, n),
                f"full-strip multiplicity counts at {n}")
        signs = tuple(map(hardy, (inner_lo, inner_hi)))
        require(set(signs) == {-1, 1}, f"strict Hardy sign change at {n}")
        gamma = inner_lo.union(inner_hi)
        eta = acb(0, gamma * (arb(3) / 2).log()).exp()
        z2, z3 = (acb(0, gamma * arb(p).log()).exp() for p in (2, 3))
        require(eta.overlaps(z3 * z2.conjugate()), f"positive phase direction at {n}")
        phases[n] = eta
        evidence[n] = {
            "outer_then_inner_dyadic_endpoints": [
                tuple(map(int, t.man_exp())) for t in (outer_lo, outer_hi, inner_lo, inner_hi)
            ],
            "full_strip_counts": (n - 1, n),
            "inner_hardy_signs": signs,
            "cos_theta_cos_2theta_sin_theta": tuple(map(outward, (eta.real, (eta**2).real, eta.imag))),
        }
    require(tuple(sorted(phases)) == ANCHORS, "the seven fixed anchors")
    return evidence, phases


def target_cp(box, matrix, outward, scale):
    axes = []
    for lo, hi in box:
        low, high = arb(lo), arb(hi)
        mid = (low + high) / 2
        axes.append((low.union(mid), mid.union(high)))
    bounds = []
    for parameters in product(*axes):
        t12, t23, t13, delta, rho = parameters
        s12, c12 = t12.sin_cos()
        s23, c23 = t23.sin_cos()
        s13, c13 = t13.sin_cos()
        j = s12 * c12 * s23 * c23 * s13 * c13**2 * delta.sin()
        _, _, gram = matrix(parameters)
        diagonal = gram[0][0].real * gram[1][1].real * gram[2][2].real
        require(diagonal > 0, "positive product of the target diagonals")
        bounds.append(outward(j * rho * (1 - rho) / diagonal))
    lo = min(left for left, _ in bounds)
    hi = max(right for _, right in bounds)
    require(0 < lo < hi, "strictly positive signed target CP")
    return (lo, hi), (arb(lo) / scale).union(arb(hi) / scale)


def row_intervals(size):
    for i in range(size):
        lo = arb(2 * i - size) / size
        hi = arb(2 * (i + 1) - size) / size
        max_abs = max(abs(lo), abs(hi))
        min_abs = arb(0) if lo <= 0 <= hi else min(abs(lo), abs(hi))
        yield lo.union(hi), (1 - max_abs**2).sqrt().union((1 - min_abs**2).sqrt())


def compatible_rows(size, cosine, target, scale):
    rows = tuple(row_intervals(size))
    relations = []
    for cos, (lo, hi) in zip(cosine, target, strict=True):
        lower, upper = arb(lo) / scale, arb(hi) / scale
        relation = []
        for zi, ui in rows:
            mask = 0
            for j, (zj, uj) in enumerate(rows):
                estimate = (1 - zi * zj - ui * uj * cos) / 2
                if not (estimate < lower or estimate > upper):
                    mask |= 1 << j
            relation.append(mask)
        relations.append(tuple(relation))
    return tuple(relations)


def triangle_count(left, right):
    pairs01, pairs02, pairs12 = (
        tuple(a & b for a, b in zip(relation_a, relation_b, strict=True))
        for relation_a, relation_b in zip(left, right, strict=True)
    )
    return sum((mask02 & pairs12[j]).bit_count()
               for mask01, mask02 in zip(pairs01, pairs02, strict=True)
               for j in range(len(pairs01)) if mask01 & (1 << j))


def cp_transfer(left, right, cp, outward):
    require(all(eta.imag > 0 or eta.imag < 0 for eta in (left, right)), "sin(theta) avoids zero")
    ratios = tuple(cp / eta.imag for eta in (left, right))
    gap = abs(ratios[0] - ratios[1]) - abs(left.real - right.real) / 2
    return outward(gap)[0]


def check_orientations(parameters, matrix, gram, phases):
    # Check the signs independently of the window calculations. Include
    # zero coefficients at both boundaries of the nonnegative row angles.
    t12, t23, t13, delta, rho = parameters
    s12, c12 = t12.sin_cos()
    s23, c23 = t23.sin_cos()
    s13, c13 = t13.sin_cos()
    signed_j = s12 * c12 * s23 * c23 * s13 * c13**2 * delta.sin()
    _, _, g = matrix(parameters)
    loop = (g[0][1] * g[1][2] * g[2][0]).imag
    require(loop > 0 and loop.overlaps(signed_j * rho * (1 - rho)), "PDG signed CP direction")
    for a, b in (((1, 2, 3), (4, 5, 6)), ((0, 3, 4), (1, 2, 0))):
        d = tuple(x**2 + y**2 for x, y in zip(a, b, strict=True))
        z = tuple(arb(x**2 - y**2) / n for x, y, n in zip(a, b, d, strict=True))
        k0, k1, k2 = (arb(x * y) / n for x, y, n in zip(a, b, d, strict=True))
        for eta in phases.values():
            h = gram(a, b, eta)
            for i, j in combinations(range(3), 2):
                direct = 1 - abs(h[i][j])**2 / (d[i] * d[j])
                predicted = (1 - z[i] * z[j] - 4 * (a[i] * b[i] * a[j] * b[j])
                             * (eta**(j - i)).real / (d[i] * d[j])) / 2
                require(direct.overlaps(predicted), "principal-minor identity")
            cp = (h[0][1] * h[1][2] * h[2][0]).imag / (d[0] * d[1] * d[2])
            predicted = eta.imag * (2 * eta.real * k0 * k2 * z[1] - k0 * k1 * z[2] - k1 * k2 * z[0])
            require(cp.overlaps(predicted), "directed CP transfer identity")


def holdouts(fit, phases, integer, original):
    witness = fit["minimum_integer_box_fit"]
    a, b = witness["A"], witness["B"]
    require((a, b) == ([6, 57, 1293], [5, 25, 232]), "original integer witness")
    records = {}
    for n, eta in sorted(phases.items()):
        values = integer["spectral_readout"](a, b, eta)
        state = tuple("below" if value < arb(lo) else "above" if value > arb(hi)
                      else "inside" if arb(lo) < value < arb(hi) else "unresolved"
                      for value, (lo, hi) in zip(values, integer["BOX"], strict=True))
        expected = {"inside"} if n == FOCUS else {"below", "above"}
        require(set(state) <= expected, f"the fixed witness classification at {n}")
        rho, j = original["observables"](a, b, eta)
        require(rho.overlaps(values[-1]), f"independent spectral checks at {n}")
        records[n] = {
            "five_intervals": tuple(map(integer["outward"], values)),
            "five_statuses": state,
            "signed_J": integer["outward"](j),
        }
    return {"A": a, "B": b, "results": records}


def main():
    ctx.prec, ctx.threads = 192, 1
    integer = load("ch39-integer-prime-clock-ckm.py")
    matrix = load("ch39-two-prime-schur-ckm.py")["matrix"]
    outward, scale = integer["outward"], integer["SCALE"]
    outer = load("ch39-six-actual-gauge-flavor-closure.json")
    inner = load("ch39-natural-coherent-two-prime-five-zeros.json")
    hardy = load("ch39-two-fixed-mass-actual-zeros.py")["hardy_sign"]
    fit = load("ch39-2852211511-two-prime-ckm.json")
    original = load("ch39-frozen-prime-amplitude-holdouts.py")
    box, names = integer["BOX"], integer["NAMES"]
    require(fit["closed_reference_windows"] == dict(zip(names, map(list, box), strict=True)),
            "same five-dimensional closed box as the original fit")
    phase_evidence, phases = certify_phases(outer, inner, hardy, outward)
    center = tuple((arb(lo) + arb(hi)) / 2 for lo, hi in box)
    check_orientations(center, matrix, original["gram"], phases)
    target = integer["box_bounds"](matrix, TILES)
    cp_bounds, cp = target_cp(box, matrix, outward, scale)
    pairs = tuple(combinations(ANCHORS, 2))
    counts = {pair: [] for pair in pairs}
    for size in GRID_SIZES:
        compatible = {}
        for n, eta in phases.items():
            c1, c2 = eta.real, (eta**2).real
            compatible[n] = compatible_rows(size, (c1, c2, c1), target[2:], scale)
        for a, b in pairs:
            counts[a, b].append(triangle_count(compatible[a], compatible[b]))
    comparisons = []
    for a, b in pairs:
        gap = cp_transfer(phases[a], phases[b], cp, outward)
        surviving = counts[a, b]
        tests = []
        if 0 in surviving:
            tests.append("principal_minors")
        if gap > 0:
            tests.append("signed_CP_transfer")
        comparisons.append({"ordinals": (a, b), "compatible_cell_triples": surviving,
                            "cp_separation_lower": gap, "excluding_tests": tests})
    focus = [row for row in comparisons if FOCUS in row["ordinals"]]
    require(len(focus) == 6 and all(row["excluding_tests"] for row in focus), "all six focus pairs excluded")
    critical, = (row for row in focus if 8_533_062_591 in row["ordinals"])
    require(critical["cp_separation_lower"] > scale * 24793 // 100000, "strict CP gap exceeds 0.24793")
    data = {
        "fixed_model_commit": FIT_COMMIT,
        "sources_sha256": SOURCES,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "outward_denominator": scale,
        "primes": (2, 3),
        "row_characters": (0, 1, 2),
        "closed_box_order": names,
        "closed_box_endpoints": box,
        "closed_box_tiles_per_axis": TILES,
        "target_diagonal_ratios_then_minors_01_02_12": target,
        "target_signed_CP": cp_bounds,
        "zero_certificates": phase_evidence,
        "cells_per_row_axis": GRID_SIZES,
        "pair_tests": comparisons,
        "excluded_pairs": sum(bool(row["excluding_tests"]) for row in comparisons),
        "undecided_pairs": [row["ordinals"] for row in comparisons if not row["excluding_tests"]],
        "fixed_integer_holdout": holdouts(fit, phases, integer, original),
    }
    print(json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
