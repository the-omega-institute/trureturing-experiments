"""Certify the single-orbit cubic Higgs readout on the fixed oriented shell."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from subprocess import check_output

from flint import acb, acb_mat, arb, ctx


GEOMETRY = "7badc8183762647835a77b384e02cd71df8c2822"
MAGNETIC = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SPLIT_GAUGE = "147d16cf5cd8504b153b691644b08d0f0e5a0ef7"
GRAPH = "experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py"
GRAPH_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
ZEROS = {
    1: "first actual zero",
    2: "second actual zero, split-gauge witness",
    35: "public reference zero",
    48067: "public gauge control zero",
    16802803: "prior gauge/chirality holdout, evaluated after reveal",
}
SECTORS = {"up": (1, -4), "down": (1, 2), "charged_lepton": (-3, 6)}
# Antusch, Hinze and Saad, arXiv:2510.01312v2, Table 2, 1 TeV.
TARGETS = {
    "up": (("0.00000601", "0.00000629"), ("0.00306", "0.00316"), ("0.8573", "0.8659")),
    "down": (("0.0000133", "0.0000137"), ("0.000265", "0.000271"), ("0.01392", "0.01410")),
    "charged_lepton": (("0.0000028221", "0.0000028233"),
                       ("0.00059452", "0.00059478"), ("0.010099", "0.010103")),
}
ANGLE_TARGETS = (("0.22622", "0.22786"), ("0.04233", "0.04317"), ("0.00369", "0.00385"))
CP_TARGETS = {"delta_rad": ("1.116", "1.162"), "jarlskog": ("0.0000315", "0.0000331")}


def identity(n):
    result = acb_mat(n, n)
    for j in range(n):
        result[j, j] = 1
    return result


def adjoint(matrix):
    return matrix.conjugate().transpose()


def matrix_columns(columns):
    return acb_mat([[column[j, 0] for column in columns] for j in range(columns[0].nrows())])


def column(matrix, j):
    return acb_mat([[matrix[i, j]] for i in range(matrix.nrows())])


def site_vector(n, j):
    result = acb_mat(n, 1)
    result[j, 0] = 1
    return result


def perm_matrix(permutation):
    return matrix_columns([site_vector(len(permutation), j) for j in permutation])


def normalize(vector):
    norm_squared = (adjoint(vector) * vector)[0, 0].real
    assert norm_squared > 0
    return vector * (1 / norm_squared.sqrt())


def shell_inputs(repo):
    data, magnetic = [check_output(["git", "-C", str(repo), "show", f"{pin}:{GRAPH}"])
                      for pin in (GEOMETRY, MAGNETIC)]
    if data != magnetic or sha256(data).hexdigest() != GRAPH_SHA256:
        raise ValueError("Pinned shell graph failed SHA-256 verification.")
    namespace = {"__name__": "fixed_shell_graph"}
    exec(compile(data, GRAPH, "exec"), namespace)
    sites, edges, _ = namespace["build"]()
    n = len(sites)
    assert n == 19 and len(edges) == 270
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    reflection = [sites.index((y, x, z)) for x, y, z in sites]
    for (i, j), (a, b, (u, v)) in edges.items():
        assert edges[rotation[i], rotation[j]] == (a, b, (u, v))
        assert edges[reflection[i], reflection[j]] == (a, b, (u, -v))
    rot, refl = perm_matrix(rotation), perm_matrix(reflection)
    omega = acb(-1, arb(3).sqrt()) / 2
    character = (identity(n) + rot * omega.conjugate() + rot**2 * omega) * (arb(1) / 3)
    seeds = [i for i in range(n) if i < min(rotation[i], rotation[rotation[i]])]
    assert len(seeds) == 6 and 6 in seeds
    orbit = seeds.index(6)
    basis = matrix_columns([normalize(column(character, i)) for i in seeds])
    assert (basis * adjoint(basis) - character).contains(acb_mat(n, n))
    f = matrix_columns([
        normalize(column(character, 0) - column(character, 2)),
        normalize(column(character, 9) - column(character, 10)),
        column(basis, orbit),
    ])
    degrees = Counter(i for i, _ in edges)
    neutral = acb_mat([[degrees[i] if i == j else -int((i, j) in edges)
                        for j in range(n)] for i in range(n)])
    for j, level in enumerate((11, 17, 19)):
        assert (neutral * column(f, j) - column(f, j) * level).contains(acb_mat(n, 1))
    source = column(character, 6) * 3
    b = acb_mat(n, n)
    for i in range(n):
        b[i, i] = -5 * source[i, 0]
    assert (refl * b.conjugate() * refl - b).contains(acb_mat(n, n))
    b_full = basis.transpose() * b * basis
    exact_b = acb_mat(6, 6)
    exact_b[orbit, orbit] = -5
    assert b_full.contains(exact_b)
    s = adjoint(basis) * refl * basis.conjugate()
    f = adjoint(basis) * f
    assert ((identity(6) - f*adjoint(f)) * s * f.conjugate()).contains(acb_mat(6, 3))
    return edges, degrees, s, basis, f, exact_b


def hopping(edges, degrees, charge, height):
    n = len(degrees)
    result = acb_mat(n, n)
    for i, degree in degrees.items():
        result[i, i] = degree
    ref = (1 - arb(244) / 1734).acos()
    da, db = [(1 - arb(d) / 1734).acos() - ref for d in (724, 804)]
    for (i, j), (a, b, (u, v)) in edges.items():
        if i < j:
            berry = acb(u, arb(3).sqrt() * v) / arb(u*u + 3*v*v).sqrt()
            phase = (berry * acb(0, height * (a*da + b*db)).exp())**charge
            result[j, i] = -phase
            result[i, j] = -phase.conjugate()
    return result


def spectrum(matrix):
    pairs = sorted(matrix.eig(algorithm="rump"), key=lambda z: z.real.mid())
    values = [z.real for z in pairs]
    assert all(z.imag.contains(0) and z.is_finite() for z in pairs)
    assert all(a < b for a, b in zip(values, values[1:]))
    return values


def spectral_projector(matrix, values, index):
    identity_matrix = identity(matrix.nrows())
    target = values[index]
    p = identity_matrix
    for j, other in enumerate(values):
        if j != index:
            p = p * (matrix - identity_matrix * other) * (1 / (target - other))
    return p


def positive_frame(d, values):
    projector = sum((spectral_projector(d, values, i) for i, x in enumerate(values) if x > 0),
                    acb_mat(d.nrows(), d.ncols()))
    frame = []
    for _ in range(3):
        candidates = []
        for i in range(d.ncols()):
            vector = column(projector, i)
            for q in frame:
                vector = vector - q * (adjoint(q) * vector)[0, 0]
            candidates.append(vector)
        vector = max(candidates, key=lambda v: (adjoint(v) * v)[0, 0].real.mid())
        frame.append(normalize(vector))
    return matrix_columns(frame)


def pieces(left, right, b):
    return (b, left*b + b*right, left**2*b + left*b*right + b*right**2)


def check_block_derivative(left, right, b, expected):
    n = left.nrows()
    base = acb_mat(2*n, 2*n)
    source = acb_mat(2*n, 2*n)
    b_star = adjoint(b)
    for i in range(n):
        for j in range(n):
            base[i, j] = left[i, j]
            base[n+i, n+j] = right[i, j]
            source[i, n+j] = b[i, j]
            source[n+i, j] = b_star[i, j]
    odd_part = ((base + source)**3 - (base - source)**3) * (arb(1)/2) - source**3
    upper = acb_mat([[odd_part[i, n+j] for j in range(n)] for i in range(n)])
    zero = acb_mat(n, n)
    assert (upper - expected).contains(zero)
    cubic_source = b*b_star*b
    assert (cubic_source - 25*b).contains(zero)


def enclose(x):
    return x.str(16)


def rank_witness(matrix, rank):
    if rank == 0:
        return "0 (exact structural identity)"
    minors = [
        abs(acb_mat([[matrix[i, j] for j in cols] for i in rows]).det())
        for rows in combinations(range(matrix.nrows()), rank)
        for cols in combinations(range(matrix.ncols()), rank)
    ]
    strongest = max(minors, key=lambda x: x.mid())
    assert strongest > 0
    return enclose(strongest)


def disjoint(x, endpoints):
    return x < endpoints[0] or x > endpoints[1]


def dirac_eigenvectors(y, masses, projectors):
    vectors = []
    for mass, projector in zip(masses, projectors, strict=True):
        # In the exact rank-one projector, the selected pivot entry
        # of the normalized column is real and positive.
        index = max(range(projector.ncols()), key=lambda j: projector[j, j].real.mid())
        v = normalize(column(projector, index))
        right = (y.transpose()*v) * (1/mass)
        assert (y.conjugate()*right - v*mass).contains(acb_mat(y.nrows(), 1))
        vectors.append({
            "left_phase_pivot_zero_based": index,
            "left_in_F_real_imag": [[enclose(z.real), enclose(z.imag)] for z in v.entries()],
            "right_in_conjugate_F_real_imag": [[enclose(z.real), enclose(z.imag)] for z in right.entries()],
        })
    return vectors


def observables(y, sector, record_basis):
    # All-left bilinear: the Dirac left mass operator is conjugate(Y) transpose(Y).
    k = y.conjugate() * y.transpose()
    squares = spectrum(k)
    assert all(x > 0 for x in squares)
    masses = [x.sqrt() for x in squares]
    ratios = [mass / masses[-1] for mass in masses[:-1]]
    light, middle, heavy = [tuple(map(arb, pair)) for pair in TARGETS[sector]]
    targets = [(lo/heavy[1], hi/heavy[0]) for lo, hi in (light, middle)]
    misses = [disjoint(x, target) for x, target in zip(ratios, targets)]
    assert all(misses)
    left_projectors = [spectral_projector(k, squares, i) for i in range(3)]
    report = {
        "singular_values_light_to_heavy": list(map(enclose, masses)),
        "ratios_to_heaviest": list(map(enclose, ratios)),
        "ratio_outside_target_box": misses,
    }
    if record_basis:
        report["dirac_flavor_basis"] = dirac_eigenvectors(y, masses, left_projectors)
    return report, masses[-1], left_projectors


def ckm(up, down, cp_is_exact_zero):
    squares = [[(u*d).trace().real for d in down] for u in up]
    assert all(0 < x < 1 for row in squares for x in row)
    moduli = [[x.sqrt() for x in row] for row in squares]
    c13sq = 1 - squares[0][2]
    s12sq, s23sq = squares[0][1]/c13sq, squares[1][2]/c13sq
    s13sq = squares[0][2]
    angles = [x.sqrt().asin() for x in (s12sq, s23sq, s13sq)]
    jarlskog = (up[0]*down[0]*up[1]*down[1]).trace().imag
    cross = (s12sq * (1-s12sq) * s23sq * (1-s23sq) * s13sq).sqrt()
    sin_delta = jarlskog / (cross*c13sq)
    cos_delta = (squares[1][0] - s12sq*(1-s23sq) - (1-s12sq)*s23sq*s13sq)/(2*cross)
    if cp_is_exact_zero:
        assert jarlskog.contains(0) and (cos_delta < 0 or cos_delta > 0)
        jarlskog = arb(0)
        delta = arb(0) if cos_delta > 0 else arb.pi()
    else:
        assert not sin_delta.contains(0)
        delta = acb(cos_delta, sin_delta).arg()
        if delta < 0:
            delta += 2 * arb.pi()
        assert 0 < delta < 2 * arb.pi()
    angle_misses = [disjoint(x, tuple(map(arb, target))) for x, target in zip(angles, ANGLE_TARGETS)]
    cp_misses = {key: disjoint(x, tuple(map(arb, CP_TARGETS[key])))
                 for key, x in (("delta_rad", delta), ("jarlskog", jarlskog))}
    assert all(angle_misses) and all(cp_misses.values())
    return {
        "modulus": [[enclose(x) for x in row] for row in moduli],
        "angles_12_23_13_rad": list(map(enclose, angles)),
        "delta_rad_0_to_2pi": enclose(delta),
        "jarlskog": enclose(jarlskog),
        "angle_outside_target_box": angle_misses,
        "cp_outside_target_boxes": cp_misses,
    }


def zero_test(index, height, inputs):
    edges, degrees, s, basis, f, b = inputs
    charges = sorted({q for pair in SECTORS.values() for q in pair})
    blocks, reflected, frames, diagonal = {}, {}, {}, {}
    for charge in charges:
        h = adjoint(basis) * hopping(edges, degrees, charge, height) * basis
        mirror = adjoint(basis) * hopping(edges, degrees, charge, -height) * basis
        assert (mirror - s*h.conjugate()*adjoint(s)).contains(acb_mat(6, 6))
        d = h**3 - mirror**3
        values = spectrum(d)
        assert values[2] < 0 < values[3]
        assert all((a+b).contains(0) for a, b in zip(values, reversed(values)))
        determinant = d.det().real
        if index == charge == 1:
            assert arb("-0.000001094595") < determinant < arb("-0.000001094594")
        diagonal[str(charge)] = {
            "negative_zero_positive": [3, 0, 3],
            "determinant": enclose(determinant),
            "positive_eigenvalues": list(map(enclose, values[3:])),
        }
        blocks[charge], reflected[charge], frames[charge] = h, mirror, positive_frame(d, values)
    row = {"role": ZEROS[index], "height": enclose(height), "directed_diagonal": diagonal, "variants": {}}
    for basis_name, use_positive in (("arithmetic_F", False), ("positive_D", True)):
        for response, directed in (("cube", False), ("directed_cube", True)):
            readouts, heavy_masses, left_projectors = {}, {}, {}
            for sector, (ql, qr) in SECTORS.items():
                left, right = blocks[ql].transpose(), blocks[qr]
                forward = pieces(left, right, b)
                if basis_name == "arithmetic_F" and response == "cube":
                    check_block_derivative(left, right, b, forward[-1])
                if directed:
                    lh, rh = reflected[ql].transpose(), reflected[qr]
                    reverse = pieces(lh, rh, b)
                    if basis_name == "arithmetic_F":
                        check_block_derivative(lh, rh, b, reverse[-1])
                    words = [a-c for a, c in zip(forward, reverse)]
                else:
                    words = forward
                el, er = (frames[ql], frames[qr]) if use_positive else (f, f)
                y1, y2, y3 = [el.transpose() * w * er for w in words]
                ranks = [0 if directed else 1, 2, 3]
                if directed:
                    assert y1.contains(acb_mat(3, 3))
                record_basis = index == 1 and not use_positive
                report, heavy_masses[sector], left_projectors[sector] = observables(y3, sector, record_basis)
                report["rank_at_degrees_1_2_3"] = ranks
                report["nonzero_minor_witnesses"] = [rank_witness(y, r) for y, r in zip((y1, y2, y3), ranks)]
                readouts[sector] = report
            mixing = ckm(left_projectors["up"], left_projectors["down"], directed and not use_positive)
            row["variants"][f"{basis_name}/{response}"] = {
                "sectors": readouts,
                "ckm": mixing,
                "b_over_t_if_equal_post_locking_coefficients": enclose(heavy_masses["down"]/heavy_masses["up"]),
                "tau_over_t_if_equal_post_locking_coefficients": enclose(
                    heavy_masses["charged_lepton"]/heavy_masses["up"]),
            }
    return row


def hardy_z(t):
    theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    return (acb(0, theta).exp() * acb(arb(1)/2, t).zeta()).real


def zero_height(index):
    z = acb.zeta_zero(index)
    assert z.real == arb(1)/2 and z.imag > 0
    scale = 2**40
    numerator = int((z.imag * scale).floor().unique_fmpz())
    lo, hi = [arb(numerator+k)/scale for k in (0, 1)]
    assert lo < z.imag < hi
    counts = [t.zeta_nzeros().unique_fmpz() for t in (lo, hi)]
    assert counts == [index-1, index]
    zl, zh = hardy_z(lo), hardy_z(hi)
    assert (zl < 0 < zh) or (zh < 0 < zl)
    return z.imag, {
        "height_dyadic_numerators_over_2_to_40": [numerator, numerator+1],
        "full_strip_counts": [int(n) for n in counts],
        "hardy_z_signs": [1 if value > 0 else -1 for value in (zl, zh)],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    args = parser.parse_args()
    ctx.prec = 256
    inputs = shell_inputs(args.repo)
    rows = {}
    for index in ZEROS:
        height, guard = zero_height(index)
        rows[index] = zero_test(index, height, inputs)
        rows[index]["zero_certificate"] = guard
    return {
        "pins": {"oriented_shell_and_higgs": GEOMETRY, "magnetic_background": MAGNETIC,
                 "split_heavy_gauge_projection": SPLIT_GAUGE},
        "precision_bits": ctx.prec,
        "targets_1_TeV_MSbar": TARGETS,
        "ckm_angle_targets_12_23_13_rad": ANGLE_TARGETS,
        "ckm_cp_targets": CP_TARGETS,
        "actual_zeros": rows,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must remain enabled.")
    print(json.dumps(main(), indent=2, allow_nan=False))
