#!/usr/bin/env python3
"""Certify both CP1 phase-alignment roots for the fixed central CKM data."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx


HOLDOUT_SOURCE = "ch39-frozen-prime-amplitude-holdouts.py"
HOLDOUT_SHA256 = "a4d54f6380e487a61de383ac00c21e1e0801d7dcfa3c10fe2ca809a44cb8c4e8"
ORDINAL = 8533062591
PAIRS = tuple(combinations(range(3), 2))
CENTERS = (("0.00274262366", "-0.13374397195"), ("-0.21258946", "-0.20278800"))
ROOT_SIGNS = ((1, 1, 1), (-1, 1, -1))
RATIOS = (("0.93437553971270", "0.93437553971272"),
          ("0.47069028084588", "0.47069028084590"),
          ("0.13380796672167", "0.13380796672168"))
MAX_DEPTH = 48


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def published_inputs():
    path = Path(__file__).with_name(HOLDOUT_SOURCE)
    require(sha256(path.read_bytes()).hexdigest() == HOLDOUT_SHA256,
            "published holdout source digest")
    holdout = run_path(str(path))
    ckm, phase = (holdout["source"](*entry) for entry in holdout["SOURCES"])
    outer, inner = (phase["load_source"](*entry) for entry in phase["SOURCES"])
    record, = (row for row in inner["WITNESSES"] if row[2] == ORDINAL)
    denom = inner["DYADIC_DENOMINATOR"]
    require(denom == 2**44
            and record[4] == (49834603375751943190948, 49834603375751943595951),
            "fixed published dyadic bracket")
    height = holdout["ordinate"](record, denom, outer["hardy_sign"], phase["zero_height"])
    eta = holdout["relative_phase"](height)
    require(ckm["CENTRAL"] == ("0.22704", "0.04275", "0.00377", "1.139", "0.0004"),
            "fixed central input")
    parameters = (*tuple(map(ckm["exact_decimal"], ckm["CENTRAL"][:4])), arb(1) / 2500)
    v, _, gram = ckm["matrix"](parameters)
    x = tuple(acb(row[1]) / 50 for row in v)
    y = tuple(acb(row[2]) for row in v)
    return holdout, ckm, parameters, height, eta, x, y, gram


def phase_function(coefficients, eta):
    phases = tuple(eta.conjugate()**(j - i) for i, j in PAIRS)

    def evaluate(box):
        coordinate = acb(*box)
        q = tuple(a + coordinate * (b + coordinate * c) for a, b, c in coefficients)
        derivative = tuple(b + 2 * coordinate * c for _, b, c in coefficients)
        channels, jacobian = [], []
        for (i, j), phase in zip(PAIRS, phases, strict=True):
            channels.append(q[j] * q[i].conjugate() * phase)
            left = derivative[j] * q[i].conjugate()
            right = q[j] * derivative[i].conjugate()
            jacobian.append((((left + right) * phase).imag, ((left - right) * phase).real))
        return tuple(channels), tuple(jacobian)

    return evaluate


def isolate(evaluate, center, signs):
    point = tuple(arb(value).mid() for value in center)
    radius = arb(1) / 2**19
    box = tuple((value - radius).union(value + radius) for value in point)
    _, ((a, b), (c, d), _) = evaluate(point)
    determinant = a * d - b * c
    require(not determinant.contains(0), "nonsingular point Jacobian")
    inverse = tuple(tuple((value / determinant).mid() for value in row)
                    for row in ((d, -b), (-c, a)))
    (a, b), (c, d) = inverse
    require(not (a * d - b * c).contains(0), "invertible point preconditioner")

    def image(domain, center):
        channels, _ = evaluate(center)
        _, derivative = evaluate(domain)
        defect = tuple(tuple(int(i == j) - sum(inverse[i][k] * derivative[k][j]
                                               for k in range(2)) for j in range(2))
                       for i in range(2))
        enclosed = tuple(center[i] - sum(inverse[i][k] * channels[k].imag for k in range(2))
                         + sum(defect[i][j] * (domain[j] - center[j]) for j in range(2))
                         for i in range(2))
        norm = max(sum(abs(entry).upper() for entry in row).upper() for row in defect)
        return enclosed, norm

    enclosed, norm = image(box, point)
    require(norm < arb("0.001"), "uniform strict contraction")
    require(all(abs(value - midpoint) < radius
                for value, midpoint in zip(enclosed, point, strict=True)),
            "Krawczyk image strictly inside nominal box")
    for _ in range(4):
        enclosed, _ = image(enclosed, tuple(value.mid() for value in enclosed))

    channels, _ = evaluate(enclosed)
    require(all(channel.imag.contains(0) and sign * channel.real > 0
                for channel, sign in zip(channels, signs, strict=True)),
            "strict signs at the isolated root")
    # At the exact root, C01*C12 = |q1|^2*C02 and C01,C02 are nonzero.
    # Thus the third channel vanishes in imaginary part at the very same root.
    require(abs(acb(*enclosed)) < arb(1) / 2, "root represented in only one search square")
    print(f"  contraction <= {norm.str(12)}, C signs = {signs}")
    return point, radius, enclosed


def dyadic(point):
    value = arb(point.numerator) / point.denominator
    require(value.is_exact(), "exact dyadic tree boundary")
    return value


def cover(evaluate, center, radius, positive):
    endpoints = (Fraction(-1), Fraction(1))
    stack = [((endpoints, endpoints), 0)]
    counts = Counter({key: 0 for key in ("derivative", "interval", "max_depth",
                                          "negative", "root_box", "splits", "visited")})
    while stack:
        bounds, depth = stack.pop()
        counts["visited"] += 1
        counts["max_depth"] = max(counts["max_depth"], depth)
        box = tuple(dyadic(lo).union(dyadic(hi)) for lo, hi in bounds)
        channels, jacobian = evaluate(box)
        if any(not channel.imag.contains(0) for channel in channels):
            counts["interval"] += 1
            continue
        if positive and any(channel.real < 0 for channel in channels):
            counts["negative"] += 1
            continue
        midpoint = tuple(dyadic((lo + hi) / 2) for lo, hi in bounds)
        values, _ = evaluate(midpoint)
        displacement = tuple(domain - point for domain, point in zip(box, midpoint, strict=True))
        if any(not (value.imag + sum(a * b for a, b in zip(row, displacement, strict=True))).contains(0)
               for value, row in zip(values, jacobian, strict=True)):
            counts["derivative"] += 1
            continue
        if all(abs(value - point) < radius for value, point in zip(box, center, strict=True)):
            counts["root_box"] += 1
            continue
        require(depth < MAX_DEPTH, f"unresolved dyadic box {bounds}")
        axis = depth % 2
        lo, hi = bounds[axis]
        mid = (lo + hi) / 2
        for interval in ((mid, hi), (lo, mid)):
            child = list(bounds)
            child[axis] = interval
            stack.append((tuple(child), depth + 1))
        counts["splits"] += 1
    leaves = sum(counts[key] for key in ("interval", "negative", "derivative", "root_box"))
    require(counts["visited"] == counts["splits"] + leaves == 2 * leaves - 1,
            "complete binary cover")
    return dict(sorted(counts.items()))


def sparse_check(ckm, parameters, eta):
    # C_i from the Schur identity has the argument of this cofactor ratio.
    targets = ckm["ratios"](parameters)
    turns = ckm["turns"](eta.arg())
    minimum = arb(1)
    for i, target in enumerate(targets):
        j, k = ckm["other_rows"](i)
        for orientation in (1, -1):
            clock = ckm["principal"](orientation * (j - k) * turns)
            angle = ckm["turns"](target.arg())
            distance = ckm["circle_distance"](clock, (angle, angle))
            minimum = min(minimum, distance.lower())
    require(minimum > arb("0.03324801095208"), "sparse phase obstruction in either source order")
    print(f"  sparse exclusion distance >= {minimum.str(16)} turns")


def invariant_jacobian(A, B, eta):
    # Output coordinates are H_ii and |H_ij|^2 in the calibrated mass units.
    diagonal = [[2 * A[i] * int(i == j) for j in range(3)]
                + [2 * B[i] * int(i == j) for j in range(3)] for i in range(3)]
    off_diagonal = []
    for i, j in PAIRS:
        c = (eta**(j - i)).real
        a, b = A[i] * A[j], B[i] * B[j]
        da, db = 2 * (a + c * b), 2 * (b + c * a)
        row_a = [da * (A[j] * int(k == i) + A[i] * int(k == j)) for k in range(3)]
        row_b = [db * (B[j] * int(k == i) + B[i] * int(k == j)) for k in range(3)]
        off_diagonal.append(row_a + row_b)
    return arb_mat(diagonal + off_diagonal).det()


def positive_profile(holdout, x, y, eta, root, target):
    a, b, A, B = holdout["amplitudes"](x, y, root)
    require(0 < A[0] < A[1] < A[2] and 0 < B[0] < B[1] < B[2],
            "both positive profiles have three distinct row amplitudes")
    row_phase = tuple(entry / magnitude for entry, magnitude in zip(a, A, strict=True))
    global_phase = b[0] / (row_phase[0] * B[0])
    require(all(abs(b[i] - global_phase * row_phase[i] * B[i] * eta**i) < arb("1e-16")
                for i in range(3)), "signed reconstruction of the second column")
    reconstructed = holdout["gram"](A, B, eta)
    require(all(abs(row_phase[i] * reconstructed[i][j] * row_phase[j].conjugate()
                    - target[i][j]) < arb("1e-16")
                for i in range(3) for j in range(3)), "direct central Gram reconstruction")
    ratios = tuple(a / b for a, b in zip(A, B, strict=True))
    for ratio, (lower, upper) in zip(ratios, RATIOS, strict=True):
        require(arb(lower) < ratio < arb(upper), "outward amplitude-ratio interval")
    require(ratios[0] - ratios[1] > arb("0.46368525886680")
            and ratios[1] - ratios[2] > arb("0.33688231412420"), "pairwise ratio separation")
    cycle = target[0][1] * target[1][2] * target[2][0]
    require(cycle.imag > 0, "nonzero oriented cycle phase")
    determinant = invariant_jacobian(A, B, eta)
    require(not determinant.contains(0), "invertible six-amplitude Jacobian")
    print(f"  A={tuple(value.str(19) for value in A)}")
    print(f"  B={tuple(value.str(19) for value in B)}")
    print(f"  A/B={tuple(value.str(19) for value in ratios)}")
    print(f"  invariant Jacobian determinant={determinant.str(19)}")


def main():
    ctx.prec, ctx.threads = 192, 1
    holdout, ckm, parameters, height, eta, x, y, gram = published_inputs()
    print(f"  gamma={height.str(45)}, eta={eta.str(30)}")
    sparse_check(ckm, parameters, eta)
    coefficients = holdout["polynomial_data"](x, y)
    charts = (coefficients, tuple(entry[::-1] for entry in coefficients))
    for label, data, center, signs in zip(("z", "s"), charts, CENTERS, ROOT_SIGNS, strict=True):
        print(f"{label} chart:")
        evaluate = phase_function(data, eta)
        point, radius, root = isolate(evaluate, center, signs)
        print(f"  root={acb(*root).str(24)}")
        unsigned = cover(evaluate, point, radius, positive=False)
        positive = cover(evaluate, point, radius, positive=True)
        require(unsigned["root_box"] > 0, f"isolated unsigned root in {label} chart")
        require((positive["root_box"] > 0) == (label == "z"),
                f"positive root count at chart {label}")
        print(f"  unsigned tree: {unsigned}")
        print(f"  positive tree: {positive}")
        if label == "z":
            positive_profile(holdout, x, y, eta, acb(*root), gram)
        else:
            print(f"  reciprocal z={(1 / acb(*root)).str(24)}")
    print("CP1: two unsigned roots, one strictly positive root, no zero-amplitude root.")


if __name__ == "__main__":
    main()
