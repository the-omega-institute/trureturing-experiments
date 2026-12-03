#!/usr/bin/env python3
"""Check local Berry curvature and the finite external-flux contrast."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import runpy

from flint import acb, acb_mat, arb, ctx

SOURCES = {
    "ch39-magnetic-cubic-family-index.py":
        "e26e25bad2d7e82a3350b1bfe28685dd55c103bbad6f4102c60f533880ee8945",
    "ch39-grounded-overlap-unit-flux.py":
        "f26bae747253822c33ccd47302cf8c29ecc9c5d6f27b5c817b728cc0f73d3f9c",
}
BITS = 192
SCALE = 10**12


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def pinned_source(name):
    path = Path(__file__).with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest for {name}")
    return runpy.run_path(str(path))


def adjoint(matrix):
    return matrix.conjugate().transpose()


def identity(size):
    return acb_mat([[int(i == j) for j in range(size)] for i in range(size)])


def shell_jet(geometry, angles):
    """Assemble A and its two angular derivatives in a fixed character basis."""
    live, orbits, edges, degrees, _, _ = geometry
    index = {x: i for i, x in enumerate(live)}
    h = acb_mat(18, 18)
    derivatives = [acb_mat(18, 18), acb_mat(18, 18)]
    sqrt3 = arb(3).sqrt()
    for i, x in enumerate(live):
        h[i, i] = degrees[x]
        for j, y in enumerate(live):
            if (x, y) not in edges:
                continue
            u, v, alpha, beta = edges[x, y]
            berry = acb(u, sqrt3 * v) / arb(u*u + 3*v*v).sqrt()
            h[i, j] = -berry * acb(0, alpha*angles[0] + beta*angles[1]).exp()
            for derivative, exponent in zip(derivatives, (alpha, beta)):
                derivative[i, j] = acb(0, exponent) * h[i, j]
    omega = acb(-arb(1) / 2, sqrt3 / 2)
    frame = acb_mat(18, 6)
    for j, orbit in enumerate(orbits):
        for k, x in enumerate(orbit):
            frame[index[x], j] = omega**(-k) / sqrt3
    return [adjoint(frame) * matrix * frame for matrix in [h, *derivatives]]


def cubic_derivative(matrix, derivative):
    return matrix**2 * derivative + matrix * derivative * matrix + derivative * matrix**2


def berry_curvature(matrix, derivatives):
    """Use simple-eigenvalue Arb balls and polynomial spectral projectors."""
    spectrum = matrix.eig(algorithm="rump")
    require(all(z.imag.contains(0) for z in spectrum), "Hermitian eigenvalue enclosure")
    values = sorted((z.real for z in spectrum), key=lambda x: float(x.mid()))
    require(all(x < y for x, y in zip(values, values[1:])), "disjoint real spectral intervals")
    require(values[2] < 0 < values[3], "rank-three positive spectral projection")
    unit = identity(6)
    projectors = []
    for i, eigenvalue in enumerate(values):
        projector = unit
        for j, other in enumerate(values):
            if i != j:
                projector = projector * (matrix - unit * other) / (eigenvalue - other)
        projectors.append(projector)

    positive = sum(projectors[3:], acb_mat(6, 6))
    partials = []
    for derivative in derivatives:
        partial = acb_mat(6, 6)
        for i in range(3, 6):
            for j in range(3):
                cross_term = projectors[i] * derivative * projectors[j]
                partial += (cross_term + adjoint(cross_term)) / (values[i] - values[j])
        partials.append(partial)
    da, db = partials
    curvature = positive * (da * db - db * da) * positive
    norm_sq = sum((z.real**2 + z.imag**2 for z in curvature.entries()), arb(0))
    trace_imag = sum((curvature[i, i].imag for i in range(6)), arb(0))
    return values, norm_sq, trace_imag


def curvature_at_first_zero(cubic):
    scale = 2**145
    zero = acb.zeta_zero(1)
    require(zero.is_finite() and zero.real == arb(1) / 2, "critical-line zero enclosure")
    ticks = cubic["rational_box"](zero.imag, scale)
    record, height = cubic["certify_zero"](1, scale, ticks)
    geometry = cubic["shell"]()
    angles = [height * (cubic["clock_angle"](chord) - cubic["clock_angle"](244))
              for chord in cubic["CLOCK_CHORDS"]]
    a, da, db = shell_jet(geometry, angles)
    b, dba, dbb = shell_jet(geometry, [-angle for angle in angles])
    source_a, source_b = cubic["character_matrices"](geometry, height)
    require(all((built - reference).contains(acb_mat(6, 6))
                for built, reference in ((a, source_a), (b, source_b))), "fixed shell conventions")
    values, norm_sq, trace_imag = berry_curvature(a**3 - b**3, [
        cubic_derivative(a, da) + cubic_derivative(b, dba),
        cubic_derivative(a, db) + cubic_derivative(b, dbb),
    ])
    require(norm_sq > 0, "nonzero Berry curvature at the first zero")
    box = cubic["rational_box"]
    return {
        **record,
        "angle_units": "radians",
        "closed_box_denominator": SCALE,
        "unwrapped_angles": [box(angle, SCALE) for angle in angles],
        "cubic_eigenvalues": [box(value, SCALE) for value in values],
        "berry_ab_frobenius_norm_squared": box(norm_sq, SCALE),
        "berry_ab_trace_imaginary_part": box(trace_imag, SCALE),
    }


def signed_inertia(matrix, shift):
    """Interval Hermitian Schur complements with certified 1x1 pivots."""
    rows = matrix.tolist()
    n = len(rows)
    for i, row in enumerate(rows):
        row[i] = acb(row[i].real - arb(shift.numerator) / shift.denominator)
    positive = negative = 0
    indices = list(range(n))
    while indices:
        k = max(indices, key=lambda i: abs(float(rows[i][i].real.mid())))
        indices.remove(k)
        pivot = rows[k][k].real
        require(pivot > 0 or pivot < 0, f"nonzero Schur pivot at shift {shift}")
        positive += int(pivot > 0)
        negative += int(pivot < 0)
        inverse = 1 / pivot
        for index, i in enumerate(indices):
            factor = rows[i][k] * inverse
            diagonal = rows[i][i] - factor * rows[k][i]
            rows[i][i] = acb(diagonal.real)
            for j in indices[index + 1:]:
                updated = rows[i][j] - factor * rows[k][j]
                rows[i][j] = updated
                rows[j][i] = updated.conjugate()
    return [positive, negative, 0]


def flux_example(wilson, side, gap_interval, expected):
    gamma, kernels = wilson["magnetic_kernel"](side)
    lower, upper = map(Fraction, gap_interval)
    observed = signed_inertia(kernels[1], Fraction(0))
    require(observed == expected, f"Wilson inertia on side {side}")
    inside = [signed_inertia(kernels[1], s)[1] for s in (-lower, lower)]
    outside = [signed_inertia(kernels[1], s)[1] for s in (-upper, upper)]
    require(inside[0] == inside[1] and outside[0] < outside[1],
            f"Wilson spectral gap bracket on side {side}")
    balanced = 2 * side**4
    index = (observed[1] - observed[0]) // 2
    require(sum(observed) == 2 * balanced, "single-sector spin dimension")
    record = {
        "periodic_side": side,
        "flux_in_planes_12_34": [1, 1],
        "positive_mass_H_inertia": observed,
        "negative_mass_H_inertia_by_accretivity": [balanced, balanced, 0],
        "full_six_dimensional_family_H_inertia": [
            3 * (observed[0] + balanced), 3 * (observed[1] + balanced), 0
        ],
        "kernel_gap_open_interval": list(gap_interval),
        "negative_counts_at_minus_L_plus_L": inside,
        "negative_counts_at_minus_U_plus_U": outside,
        "single_flavor_index": index,
        "cubic_family_index": 3 * index,
    }
    if side == 3:
        # Replay the existing overlap gap certificate on the same scalar block.
        _, diagonal, basis = wilson["validated_congruence"](kernels[1])
        record.update(wilson["overlap_zero_mode_bound"](gamma, diagonal, basis))
        record["cubic_family_overlap_zero_modes_positive_negative"] = [0, 3]
    return record


def main():
    ctx.prec = BITS
    cubic = pinned_source("ch39-magnetic-cubic-family-index.py")
    wilson = pinned_source("ch39-grounded-overlap-unit-flux.py")
    print(json.dumps({
        "arb_bits": BITS,
        "dependency_sha256": SOURCES,
        "clock_curvature": curvature_at_first_zero(cubic),
        "wilson_chirality": "Gamma = gamma1 gamma2 gamma3 gamma4",
        "external_wilson": [
            flux_example(wilson, 2, ("0.1715728751", "0.1715728754"), [32, 32, 0]),
            flux_example(wilson, 3, ("0.3455097810", "0.3455097812"), [163, 161, 0]),
        ],
        "flat_links_cubic_family_index": 0,
    }, indent=2))


if __name__ == "__main__":
    main()
