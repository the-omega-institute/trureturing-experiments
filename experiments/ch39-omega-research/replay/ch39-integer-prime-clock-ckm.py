#!/usr/bin/env python3
"""Certify and exhaust positive integer two-prime CKM amplitudes at zero 8533062591."""

import argparse
from bisect import bisect_left, bisect_right
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ORDINAL = 8_533_062_591
BOX = (("0.22622", "0.22786"), ("0.04233", "0.04317"), ("0.00369", "0.00385"),
       ("1.116", "1.162"), ("0.000396", "0.000404"))
NAMES = ("theta12", "theta23", "theta13", "delta", "rho")
PAIRS = ((0, 1), (0, 2), (1, 2))
SCALE = 10**16
GIVEN = ((11, 55, 364), (12, 117, 2719))
OUTER = (49834603375751943190948, 49834603375751943595951)
INNER = (919286174487318177514880508036996436907071,
         919286174487318177514880508036996437312074)


def require(condition, failure):
    if not condition:
        raise ArithmeticError(failure)


def source(name, digest):
    path = Path(__file__).with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest {name}")
    return run_path(str(path))


def phase_and_matrix():
    reference = source("ch39-two-prime-schur-ckm.py",
                       "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9")
    phase = source("ch39-two-clocks-prime-phases.py",
                   "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab")
    hardy = phase["load_source"](*phase["SOURCES"][0])["hardy_sign"]
    outer = tuple(arb(n) / 2**44 for n in OUTER)
    inner = tuple(arb(n) / 2**108 for n in INNER)
    height = phase["zero_height"](ORDINAL, outer, inner, hardy)
    eta = acb(0, height * (arb(3) / 2).log()).exp()
    return eta, reference["matrix"]


def spectral_readout(a, b, eta):
    phases = (acb(1), eta, eta**2)
    columns = acb_mat([[a[i], b[i] * phases[i]] for i in range(3)])
    adjoint = columns.conjugate().transpose()
    gram = columns * adjoint
    two = adjoint * columns
    aa, bb, ab = two[0, 0].real, two[1, 1].real, two[0, 1]
    overlap_squared = (ab * ab.conjugate()).real
    determinant = aa * bb - overlap_squared
    gap = ((aa - bb)**2 + 4 * overlap_squared).sqrt()
    high = (aa + bb + gap) / 2
    require(determinant > 0 and gap > 0, f"ordered rank-two spectrum for {(a, b)}")
    low = determinant / high
    square = gram * gram
    p_high = [(square[i, i].real - low * gram[i, i].real) / (high * gap)
              for i in range(3)]
    p_low = [(high * gram[i, i].real - square[i, i].real) / (low * gap)
             for i in range(3)]
    s13 = p_high[0].sqrt()
    s12 = (p_low[0] / (1 - p_high[0])).sqrt()
    s23 = (p_high[1] / (1 - p_high[0])).sqrt()
    c12, c23 = ((1 - s**2).sqrt() for s in (s12, s23))
    jarlskog = (gram[0, 1] * gram[1, 2] * gram[2, 0]).imag / (determinant * gap)
    cd_squared = 1 - p_high[1] - p_low[1]
    # These two quantities are the same positive multiple of cos(delta), sin(delta).
    cos_scaled = (cd_squared - (s12 * c23)**2 - (c12 * s23 * s13)**2) / 2
    sin_scaled = jarlskog / (1 - p_high[0])
    delta = acb(cos_scaled, sin_scaled).arg()
    return (s12.asin(), s23.asin(), s13.asin(), delta, low / high)


def classify(readout):
    if any(value < arb(lo) or value > arb(hi) for value, (lo, hi) in zip(readout, BOX, strict=True)):
        return "outside"
    if all(arb(lo) < value < arb(hi) for value, (lo, hi) in zip(readout, BOX, strict=True)):
        return "inside"
    return "unresolved"


def outward(value):
    lower = (value * SCALE).lower().floor().unique_fmpz()
    upper = (value * SCALE).upper().ceil().unique_fmpz()
    require(lower is not None and upper is not None, f"finite directed bounds for {value}")
    return int(lower), int(upper)


def box_bounds(matrix, tiles):
    axes = []
    for lo, hi in BOX:
        lo, hi = arb(lo), arb(hi)
        points = [lo + (hi - lo) * i / tiles for i in range(tiles + 1)]
        axes.append([left.union(right) for left, right in zip(points, points[1:])])

    results = []
    for parameters in product(*axes):
        v, vc, gram = matrix(parameters)
        diagonal = [gram[i][i].real for i in range(3)]
        require(all(d > 0 for d in diagonal), "positive target Gram diagonal")
        coords = [diagonal[i] / diagonal[2] for i in (0, 1)]
        for i, j in PAIRS:
            k = 3 - i - j
            coords.append((parameters[-1] * v[k][0] * vc[k][0]).real /
                          (diagonal[i] * diagonal[j]))
        results.append([outward(x) for x in coords])
    return tuple((min(lo for lo, _ in axis), max(hi for _, hi in axis))
                 for axis in zip(*results, strict=True))


def ceil_quotient(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def norm_bands(norm, ratio):
    lo, hi = ratio
    return ceil_quotient(lo * norm, SCALE), hi * norm // SCALE


def row_pairs(limit, min_norm, max_norm):
    if max_norm < max(2, min_norm):
        return
    for a in range(1, min(limit, isqrt(max_norm - 1)) + 1):
        aa = a * a
        b_min = isqrt(max(0, min_norm - aa - 1)) + 1
        b_max = min(limit, isqrt(max_norm - aa))
        for b in range(b_min, b_max + 1):
            bb = b * b
            yield (aa + bb, aa, bb, a * b, a, b)


def minor_window(left, right, cos_bounds, target_bounds):
    n0, aa0, bb0, ab0, _, _ = left
    n1, aa1, bb1, ab1, _, _ = right
    center = (aa0 * bb1 + bb0 * aa1) * SCALE
    cross = 2 * ab0 * ab1
    denominator = n0 * n1
    c_lo, c_hi = cos_bounds
    t_lo, t_hi = target_bounds
    return center - cross * c_hi <= denominator * t_hi and center - cross * c_lo >= denominator * t_lo


def sieve(limit, bounds, cos):
    d0, d1, m01, m02, m12 = bounds
    require(all(0 < lo < hi for lo, hi in bounds), "positive nonempty target bounds")
    top = 2 * limit**2
    rows0 = list(row_pairs(limit, 2, norm_bands(top, d0)[1]))
    rows1 = sorted(row_pairs(limit, 2, norm_bands(top, d1)[1]))
    norms1 = [row[0] for row in rows1]
    counts = dict(row0=len(rows0), splits02_diagonal=0, splits02_minor=0,
                  triples_diagonal=0, triples_minor01=0, triples_all_minors=0)
    hits = []
    for row0 in rows0:
        min2 = ceil_quotient(SCALE * row0[0], d0[1])
        max2 = min(top, SCALE * row0[0] // d0[0])
        if min2 > max2:
            continue

        # Minor 01 depends only on the first two rows. Filter it once across
        # the union of possible row-1 norms for this row 0.
        first = bisect_left(norms1, norm_bands(min2, d1)[0])
        last = bisect_right(norms1, norm_bands(max2, d1)[1])
        rows01 = [row1 for row1 in rows1[first:last] if minor_window(row0, row1, cos[0], m01)]
        norms01 = [row[0] for row in rows01]
        for row2 in row_pairs(limit, min2, max2):
            counts["splits02_diagonal"] += 1
            if not minor_window(row0, row2, cos[1], m02):
                continue
            counts["splits02_minor"] += 1
            min1, max1 = norm_bands(row2[0], d1)
            counts["triples_diagonal"] += bisect_right(norms1, max1) - bisect_left(norms1, min1)
            start, stop = bisect_left(norms01, min1), bisect_right(norms01, max1)
            counts["triples_minor01"] += stop - start
            for row1 in rows01[start:stop]:
                if minor_window(row1, row2, cos[0], m12):
                    counts["triples_all_minors"] += 1
                    hits.append(tuple(zip(row0[-2:], row1[-2:], row2[-2:], strict=True)))
    return counts, hits


def report(label, result):
    print(json.dumps({label: result}, ensure_ascii=False), flush=True)


def readout_bounds(a, b, eta):
    values = spectral_readout(a, b, eta)
    return classify(values), dict(zip(NAMES, map(outward, values), strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, required=True)
    parser.add_argument("--tiles", type=int, default=4)
    args = parser.parse_args()
    require(args.limit > 0 and args.tiles > 0, "positive limit and subdivision")
    ctx.prec, ctx.threads = 192, 1
    eta, matrix = phase_and_matrix()
    status, intervals = readout_bounds(*GIVEN, eta)
    require(status == "inside", "supplied witness fits the entire joint acceptance test")
    report("supplied_witness", {"A": GIVEN[0], "B": GIVEN[1], "intervals": intervals})
    bounds = box_bounds(matrix, args.tiles)
    phase_cosines = tuple(outward((eta**power).real) for power in (1, 2))
    report("directed_bounds", {"denominator": SCALE, "tiles_per_axis": args.tiles,
                              "diagonal_02_12_then_minors_01_02_12": bounds,
                              "cos_phi_and_cos_2phi": phase_cosines})
    counts, candidates = sieve(args.limit, bounds, phase_cosines)
    report("sieve", {"K": args.limit, **counts})

    outside, inside, unresolved = 0, [], []
    for a, b in candidates:
        status, intervals = readout_bounds(a, b, eta)
        if status == "inside":
            inside.append((max(*a, *b), a, b, intervals))
        elif status == "outside":
            outside += 1
        else:
            unresolved.append((a, b, intervals))
    report("terminal", {"K": args.limit, "outside": outside, "inside": len(inside),
                        "unresolved": unresolved, "smallest_witness": min(inside, default=None)})


if __name__ == "__main__":
    main()
