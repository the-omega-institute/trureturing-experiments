#!/usr/bin/env python3
"""Recompute the CKM Schur phase boxes and compare six isolated zeta ordinates."""

from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_series, arb, ctx


# The four exact-decimal Table 2 intervals quoted at ee6bce472, then rho.
CENTRAL = ("0.22704", "0.04275", "0.00377", "1.139", "0.0004")
HALF_WIDTHS = ("0.00082", "0.00042", "0.00008", "0.023", "0.000004")
# Signs of the phase derivatives in the five input coordinates.
DERIVATIVE_SIGNS = ((-1, -1, 1, 1, 1), (-1, -1, 1, 1, -1), (1, 1, -1, 1, 1))
FOCAL_ORDINAL = 8533062591
SOURCE_ORDERS = ((2, 3), (3, 2))
DIFFERENCES = (-2, -1, 1, 2)
PHASE_SOURCE = "ch39-two-clocks-prime-phases.py"
PHASE_SHA256 = "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact_decimal(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def matrix(parameters):
    t12, t23, t13, delta, rho = parameters
    s12, c12 = t12.sin_cos()
    s23, c23 = t23.sin_cos()
    s13, c13 = t13.sin_cos()
    imaginary_angle = delta * acb(0, 1)
    q, qc = imaginary_angle.exp(), (-imaginary_angle).exp()

    def mixing(phase, inverse_phase):
        return (
            (c12 * c13, s12 * c13, s13 * inverse_phase),
            (-s12 * c23 - c12 * s23 * s13 * phase, c12 * c23 - s12 * s23 * s13 * phase, s23 * c13),
            (s12 * s23 - c12 * c23 * s13 * phase, -c12 * s23 - s12 * c23 * s13 * phase, c23 * c13),
        )

    v, vc = mixing(q, qc), mixing(qc, q)
    g = tuple(tuple(rho * v[j][1] * vc[k][1] + v[j][2] * vc[k][2]
                    for k in range(3)) for j in range(3))
    return v, vc, g


def cofactor_factors(v, vc, g, i):
    j, k = other_rows(i)
    return -v[j][0], vc[k][0], g[j][i], g[i][k]


def ratios(parameters):
    v, vc, g = matrix(parameters)
    require(parameters[-1] > 0, "positive rho")
    require(all(g[i][i].real > 0 and abs(v[i][0]) > 0 for i in range(3)),
            "positive pivots and nonzero light-vector components")
    require(all(abs(g[j][i]) > 0 for j in range(3) for i in range(j)),
            "all off-diagonal entries nonzero")
    result = []
    for i in range(3):
        left, right, row, column = cofactor_factors(v, vc, g, i)
        result.append(left * right / (row * column))
    return tuple(result)


def other_rows(i):
    return tuple(j for j in range(3) if j != i)


def turns(angle):
    return angle / (2 * arb.pi())


def principal(phase):
    lift = (phase.mid() + arb(1) / 2).floor().unique_fmpz()
    require(lift is not None, "unique phase midpoint lift")
    return phase - int(lift)


def axis_endpoints(axis, divisions):
    center, width = (Fraction(values[axis]) for values in (CENTRAL, HALF_WIDTHS))
    return [exact_decimal(center - width + 2 * width * j / divisions) for j in range(divisions + 1)]


def cover(endpoints):
    return [lo.union(hi) for lo, hi in zip(endpoints, endpoints[1:])]


def matrix_along(parameters, axis):
    # f[0] encloses the factor, f[1] encloses its derivative with respect to axis.
    series = tuple(acb_series([x, int(j == axis)]) for j, x in enumerate(parameters))
    return matrix(series)


def derivative_sign(v, vc, g, row, sign):
    a, b, c, d = cofactor_factors(v, vc, g, row)
    derivative = ((a[1] / a[0] + b[1] / b[0]) - (c[1] / c[0] + d[1] / d[0])).imag
    return sign * derivative > 0


def phase_ranges():
    grid = [cover(axis_endpoints(axis, 2)) for axis in range(len(CENTRAL))]
    for parameters in product(*grid):
        # A fixed open half-plane for each ratio gives a single principal lift.
        phases = ratios(parameters)
        require(all(sign * val.imag > 0 for sign, val in zip((1, -1, 1), phases, strict=True)),
                "principal phase lift throughout the box")
        for axis in range(len(CENTRAL)):
            v, vc, g = matrix_along(parameters, axis)
            for row, pattern in enumerate(DERIVATIVE_SIGNS):
                if (row, axis) != (2, 2):
                    require(derivative_sign(v, vc, g, row, pattern[axis]),
                            f"strict derivative sign at row {row + 1}, input {axis + 1}")

    endpoints = [axis_endpoints(axis, 1) for axis in range(len(CENTRAL))]
    ranges = []
    for row, pattern in enumerate(DERIVATIVE_SIGNS):
        minimum, maximum = (tuple(pair[int(direction * sign > 0)]
                                  for pair, sign in zip(endpoints, pattern, strict=True))
                            for direction in (-1, 1))
        if row == 2:
            # The other four signs reduce the row-3 extrema to these two edges.
            for corner in (minimum, maximum):
                for angle in cover(axis_endpoints(2, 32)):
                    v, vc, g = matrix_along((*corner[:2], angle, *corner[3:]), 2)
                    require(derivative_sign(v, vc, g, row, pattern[2]),
                            "strict theta13 derivative on both extremal row-3 edges")
        lower, upper = (turns(ratios(corner)[row].arg()) for corner in (minimum, maximum))
        require(lower < upper, f"ordered phase range at row {row + 1}")
        ranges.append((lower, upper))
    return tuple(ranges)


def outer_source():
    path = Path(__file__).with_name(PHASE_SOURCE)
    require(sha256(path.read_bytes()).hexdigest() == PHASE_SHA256, "prime-phase source digest")
    return run_path(str(path))


def actual_zero_boxes():
    phase = outer_source()
    outer, inner = (phase["load_source"](*record) for record in phase["SOURCES"])
    hardy_sign = outer["hardy_sign"]
    windows = []
    for branch, _, n, _, numerators, _, _ in inner["WITNESSES"]:
        box = tuple(arb(v) / inner["DYADIC_DENOMINATOR"] for v in numerators)
        windows.append((n, branch, box, box))
    for n, k, endpoints, _, bounds, _ in outer["ZEROS"]:
        windows.append((n, "outer", tuple(map(arb, endpoints)), phase["outer_phase_box"](k, bounds)))
    for ordinal, branch, count_box, (lo, hi) in windows:
        sign = hardy_sign(lo)
        require(sign == -hardy_sign(hi), f"original Hardy bracket for {ordinal}")
        for _ in range(18):
            midpoint = (lo + hi) / 2
            require(midpoint.is_exact(), f"dyadic midpoint for {ordinal}")
            if hardy_sign(midpoint) == sign:
                lo = midpoint
            else:
                hi = midpoint
        height = phase["zero_height"](ordinal, count_box, (lo, hi), hardy_sign)
        direct = principal(turns(height * (arb(3) / 2).log()))
        z2, z3 = (acb(0, height * arb(p).log()).exp() for p in (2, 3))
        require(direct.overlaps(turns((z3 * z2.conjugate()).arg()))
                and (-direct).overlaps(turns((z2 * z3.conjugate()).arg())),
                f"both independently evaluated source orders at ordinal {ordinal}")
        yield ordinal, branch, direct


def numerical_central():
    parameters = tuple(map(exact_decimal, CENTRAL))
    v, _, g = matrix(parameters)
    rho = parameters[-1]
    for i, ratio in enumerate(ratios(parameters)):
        j, k = other_rows(i)
        pivot = g[i][i].real.sqrt()
        a = tuple(acb(pivot) if row == i else g[row][i] / pivot for row in range(3))
        A = tuple(abs(entry) for entry in a)
        # Schur_jj = adj(G)_kk / Gii; Schur_kk = adj(G)_jj / Gii.
        B = [arb(0)] * 3
        B[j] = rho.sqrt() * abs(v[k][0]) / pivot
        B[k] = rho.sqrt() * abs(v[j][0]) / pivot
        schur_cross = g[j][k] - a[j] * a[k].conjugate()
        require(abs(schur_cross - rho * ratio * a[j] * a[k].conjugate()) < arb("1e-45"),
                f"central direct Schur and cofactor identities at row {i + 1}")
        target = ratio.arg()
        orders = tuple(permutations(range(3)))
        require({e[j] - e[k] for e in orders} == set(DIFFERENCES), "all exponent differences at each zero row")
        z2 = acb(0, arb("0.37")).exp()
        for exponent in orders:
            difference = exponent[j] - exponent[k]
            for full_source, zero_source in SOURCE_ORDERS:
                orientation = 1 if (full_source, zero_source) == (2, 3) else -1
                z3 = z2 * acb(0, orientation * target / difference).exp()
                full_clock, zero_clock = (z2, z3) if orientation == 1 else (z3, z2)
                row_phase = tuple(a[r] / (A[r] * full_clock**exponent[r]) for r in range(3))
                b = tuple(row_phase[r] * B[r] * zero_clock**exponent[r] for r in range(3))
                require(all(abs(a[r] * a[s].conjugate() + b[r] * b[s].conjugate() - g[r][s])
                            < arb("1e-45") for r in range(3) for s in range(3)),
                        f"central two-column Gram check at row {i + 1}")
        print(f"central zero row {i + 1}: turns={turns(target).str(15)}; "
              f"A={tuple(x.str(13, radius=False) for x in A)}; "
              f"B={tuple(x.str(13, radius=False) for x in B)}")


def circle_distance(phase, target):
    lower, upper = target
    gaps = [(lower - (phase + lift), (phase + lift) - upper) for lift in (-1, 0, 1)]
    left = min(max(arb(0), a.lower(), b.lower()) for a, b in gaps)
    right = min(max(arb(0), a.upper(), b.upper()) for a, b in gaps)
    return left.union(right)


def union_measure(ranges):
    # Three positive preimages per row on (0, 1/2), plus their reflections.
    positive_arcs = []
    for lo, hi in ranges:
        if hi < 0:
            lo, hi = -hi, -lo
        positive_arcs.extend(((lo, hi), (lo / 2, hi / 2), ((1 - hi) / 2, (1 - lo) / 2)))
    positive_arcs.sort(key=lambda interval: interval[0].mid())
    require(0 < positive_arcs[0][0] and positive_arcs[-1][1] < arb(1) / 2,
            "preimages in positive half-circle")
    require(all(hi < next_lo for (_, hi), (next_lo, _) in zip(positive_arcs, positive_arcs[1:])),
            "positive preimage arcs disjoint")
    return 4 * sum(hi - lo for lo, hi in ranges)


def main():
    ctx.prec, ctx.cap, ctx.threads = 192, 2, 1
    numerical_central()
    ranges = phase_ranges()
    print("phase range endpoints (turns):")
    for i, (lo, hi) in enumerate(ranges, 1):
        print(f"  row {i}: {lo.str(16)} to {hi.str(16)}")
    print(f"Haar fraction for the union: {union_measure(ranges).str(16)}")
    for ordinal, branch, phase in actual_zero_boxes():
        print(f"{ordinal} {branch}: turns={phase.str(18)}")
        distances = {}
        for d in DIFFERENCES:
            clock = principal(d * phase)
            require(abs(clock) < arb(1) / 2, "clock lift lies inside the principal interval")
            for row, target in enumerate(ranges, 1):
                distances[d, row] = circle_distance(clock, target)
            if ordinal == FOCAL_ORDINAL:
                print(f"  d={d}: {[distances[d, row].str(12) for row in range(1, 4)]}")
        key, distance = min(distances.items(), key=lambda entry: entry[1].mid())
        require(distance > 0, f"strict exclusion at ordinal {ordinal}")
        require(all(distance < other for case, other in distances.items() if case != key),
                f"unique nearest signed difference and zero row at ordinal {ordinal}")
        if ordinal == FOCAL_ORDINAL:
            require(distance > arb("0.03324801095208"), "focal certificate distance floor")
        print(f"  nearest d={key[0]}, zero row={key[1]}: {distance.str(16)} turns", flush=True)


if __name__ == "__main__":
    main()
