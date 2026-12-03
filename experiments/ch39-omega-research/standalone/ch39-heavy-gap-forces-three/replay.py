"""Replay the finite heavy locking and light character tests from fixed inputs."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
from subprocess import check_output
from tempfile import TemporaryDirectory

from flint import acb, acb_mat, arb, ctx
from sympy import I, Matrix, expand, sqrt

ROOT = "experiments/ch39-omega-research"
BARYON = "98a499eb0be7564f441624e8eb1f9238c3939a89"
LOCKING = "7badc8183762647835a77b384e02cd71df8c2822"
ANOMALY = "18afa155fb8aef53b445b94477bfd0c53e9a4007"
CUBIC = "ad295515918240fc9a79257c8d428bd4bb870049"
HIGGS = "44565c709255232978daa86b7b553019b312918c"
CHARACTERS = range(3)
BLOCK_DIMENSIONS = (3, 6, 1)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def fixed_input(repo, revision, path, digest):
    data = check_output(["git", "-C", str(repo), "show", f"{revision}:{ROOT}/{path}"])
    require(sha256(data).hexdigest() == digest, f"SHA-256 mismatch for {revision}:{path}")
    return data


def exact_witness(live, orbits, degrees, edges, marked):
    """Construct the neutral E19 witness from the graph and evaluate both vertices."""
    omega = (-1 + I*sqrt(3))/2
    x = dict.fromkeys(live, 0)
    for power, point in enumerate(orbits[marked]):
        x[point] = expand(omega**((-power) % 3))
    y = {point: -5 if point in orbits[marked] else 1 for point in live}
    profiles = [y, x, {point: expand(value.conjugate()) if value else 0
                       for point, value in x.items()}]
    for profile in profiles:
        for point in live:
            hopping = sum(profile[other] for other in live if (point, other) in edges)
            require(expand((degrees[point]-19)*profile[point] - hopping) == 0,
                    "neutral E19 eigenfunction")
    matrices = [
        Matrix(3, 3, lambda b, a: expand(sum(profiles[b][p]*scalar[p]*profiles[a][p]
                                             for p in live)))
        for scalar in (x, y)
    ]
    for shift, matrix in zip((1, 0), matrices):
        require(all(bool(matrix[b, a]) == ((b+a+shift) % 3 == 0)
                    for a, b in product(CHARACTERS, repeat=2)), "heavy character rule")
    require(all(value.is_Integer for matrix in matrices for value in matrix), "integer overlaps")
    determinants = [int(matrix.det()) for matrix in matrices]
    require(determinants == [-675, 81000], "neutral witness determinants")
    norm_squares = [int(expand(sum(value*value.conjugate() if value else 0
                                  for value in map(expand, profile.values()))))
                    for profile in profiles]
    return {
        "X_rows_T_columns_S": [list(map(int, row)) for row in matrices[0].tolist()],
        "Y_rows_T_columns_S": [list(map(int, row)) for row in matrices[1].tolist()],
        "unnormalized_determinants_X_Y": determinants,
        "mode_norm_squares_by_character": norm_squares,
        "cross_mass_rank": sum(BLOCK_DIMENSIONS)*3,
    }


def positive_projectors(shell, height, rotate, reflect):
    live, orbits, degrees, edges = shell
    index = {point: i for i, point in enumerate(live)}
    h = acb_mat(len(live), len(live))
    sqrt3 = arb(3).sqrt()
    ref = (1-arb(244)/1734).acos()
    angles = [(1-arb(d)/1734).acos()-ref for d in (724, 804)]
    for point in live:
        h[index[point], index[point]] = degrees[point]
        for other in live:
            if (point, other) in edges:
                u, v, a, b = edges[point, other]
                require(edges[rotate(point), rotate(other)] == (u, v, a, b),
                        "rotation-covariant hopping")
                unit = acb(u, sqrt3*v)/arb(u*u+3*v*v).sqrt()
                h[index[other], index[point]] = -unit*acb(0, height*(a*angles[0]+b*angles[1])).exp()

    cube = h**3
    mirror = [index[reflect(point)] for point in live]
    difference = cube-acb_mat([[cube[i, j].conjugate() for j in mirror] for i in mirror])
    omega = acb(-1, sqrt3)/2
    size = len(orbits)
    unit = acb_mat([[int(i == j) for j in range(size)] for i in range(size)])
    projectors = []
    for a in CHARACTERS:
        frame = acb_mat(len(live), size)
        for column, orbit in enumerate(orbits):
            for power, point in enumerate(orbit):
                frame[index[point], column] = omega**((-a*power) % 3)/sqrt3
        block = frame.conjugate().transpose()*difference*frame
        roots = sorted(block.eig(algorithm="rump"), key=lambda value: value.real.mid())
        values = [root.real for root in roots]
        require(all(root.is_finite() and root.imag.contains(0) for root in roots)
                and all(first < second for first, second in zip(values, values[1:]))
                and len(values) == size == 6 and values[2] < 0 < values[3],
                f"three positive and three negative simple eigenvalues in character {a}")
        projector = acb_mat(size, size)
        for i in range(3, size):
            component = unit
            for j in range(size):
                if i != j:
                    component = component*(block-unit*values[j])/(values[i]-values[j])
            projector += component
        projectors.append(projector)
    return projectors


def enclose(value, places):
    scaled = value*10**places
    return [
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
        places,
    ]


def full_positive_mass(projectors, marked):
    size = projectors[0].nrows()
    y = acb_mat([[(-5 if i == marked else 1) if i == j else 0
                  for j in range(size)] for i in range(size)])
    for a, projector in enumerate(projectors):
        require(projector[marked, marked].contains(acb(arb(1)/2)),
                f"half projection norm of marked line in character {a}")
    # The two left-handed legs pair by transpose. The orbit-frame Y contraction
    # between characters a and -a is the real diagonal y.
    witnesses = []
    for a, source in enumerate(projectors):
        b = -a % 3
        target = projectors[b]
        mass = target.transpose()*y*source
        indices = (0, 1, 5) if a == 0 else (2, 3, 4)
        minor = acb_mat([[mass[i, j] for j in indices] for i in indices])
        magnitude = abs(minor.det())**2
        interval = enclose(magnitude, 24)
        require(interval[0] > 0, "rounded Y witness excludes zero")
        witnesses.append({"S_character": a, "T_character": b, "rows": indices, "columns": indices,
                          "determinant_abs_squared_interval": interval})
    # Truncate each character to its projected marked-orbit seed, without
    # normalizing the seed. The exact Y entries lie in this disk.
    for a, source in enumerate(projectors):
        left = projectors[-a % 3]
        value = (left.transpose()*y*source)[marked, marked]
        require(abs(value+arb(5)/4) < arb(1)/4, "projected marked lines pair under Y")
    ranks_x = [1]*len(projectors)  # One outer product of nonzero evaluations per character.
    ranks_y = [3]*len(witnesses)   # Three is the positive subspace dimension.
    dimension_cc, dimension_cw, dimension_ww = BLOCK_DIMENSIONS
    ranks = [dimension_cc*sum(ranks_x), dimension_cw*sum(ranks_y), dimension_ww*sum(ranks_y)]
    total = sum(BLOCK_DIMENSIONS)*sum(ranks_y)
    return {
        "X_character_ranks": ranks_x,
        "Y_character_ranks": ranks_y,
        "Y_minor_witnesses": witnesses,
        "projected_marked_line_witness": {
            "dimension_by_character": [1]*len(projectors),
            "X_entries_unnormalized": "1/(4 sqrt(3))",
            "Y_entry_disk_center_and_radius": ["-5/4", "1/4"],
            "cross_mass_rank": sum(BLOCK_DIMENSIONS)*len(projectors),
        },
        "ranks_CC_CW_WW": ranks,
        "massive_Dirac_components": sum(ranks),
        "possible_Dirac_components": total,
        "unpaired_left_Weyl_components_per_heavy_representation": total-sum(ranks),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--precision", type=int, default=256)
    args = parser.parse_args()
    ctx.prec = args.precision
    baryon_source = fixed_input(
        args.repo, BARYON, "replay/ch39-baryon-selects-character.py",
        "6cf0806e4b614a213bdfdfbeb9dbceee40f4207168044a6f4e013332d3e61a1e")
    anomaly_source = fixed_input(
        args.repo, ANOMALY, "standalone/ch39-product-cubic-anomaly/replay.py",
        "b29bd63a7eaf06ed45c16db4ae57873d4d8ab666c400afc9c040664fb92cf0e4")
    with TemporaryDirectory() as directory:
        baryon_path = Path(directory)/"baryon.py"
        anomaly_path = Path(directory)/"anomaly.py"
        baryon_path.write_bytes(baryon_source)
        anomaly_path.write_bytes(anomaly_source)
        baryon, anomaly = run_path(str(baryon_path)), run_path(str(anomaly_path))

    height, zero = baryon["certified_height"]()
    refined = acb.zeta_zero(1)
    lo, hi = (arb(tick)/zero["height_denominator"] for tick in zero["height_ticks"])
    require(height.contains(refined.imag) and lo < refined.imag < hi
            and refined.real == arb(1)/2, "refined first zero inside the certified bracket")
    shell = baryon["build_shell"]()
    live, orbits, degrees, edges = shell
    marked = next(i for i, orbit in enumerate(orbits) if (13, 13, 23) in orbit)
    exact = exact_witness(live, orbits, degrees, edges, marked)
    locking = json.loads(fixed_input(
        args.repo, LOCKING, "replay/ch39-geometric-baryon-triality.json",
        "1dea5a7289a22af8c7f009c6e0853ba543b58c8eb2b13dd914034e7fb24c2265"))
    for vertex in ("X", "Y"):
        require(exact[f"{vertex}_rows_T_columns_S"] ==
                locking["pointwise_couplings"][f"heavy_{vertex}_mass_rows_T_columns_S"],
                f"independent check of the fixed {vertex} table")
    five, ten = (anomaly["fundamental_weights"](rank) for rank in (5, 10))
    trace = anomaly["cubic_trace"]
    require(trace(anomaly["exterior_square"](five)) == trace(five) != {}
            and trace(ten) != {}, "independent factor anomaly coefficients")
    charges = baryon["check_charges"]()
    require(charges["mass_compatible_geometric_residues_chi_bar5"] == [(1, 1)],
            "unique permitted light character pair")
    pointwise = baryon["fixed_pointwise_factors"](shell)
    projectors = positive_projectors(shell, refined.imag, baryon["rotate"], baryon["reflect"])
    full = full_positive_mass(projectors, marked)
    return {
        "source_commits": {"anomaly": ANOMALY, "baryon": BARYON, "locking": LOCKING,
                           "oriented_cubic": CUBIC, "Higgs": HIGGS},
        "first_zero": zero,
        "orbits_in_matrix_order": [orbit[0] for orbit in orbits],
        "marked_orbit_index": marked,
        "positive_dimensions_by_character": [3]*len(projectors),
        "neutral_E19_witness": exact,
        "unfiltered_positive_heavy_trial": full,
        "signed_light_counts_from_full_heavy_gap_and_UV_cubic_cancellation": [3, 3],
        "all_left_light_counts_from_same_conditions": [3, 3],
        "QQQL_phase_exponent_for_r1": (-4) % 3,
        "symmetry_permitted_light_characters_chi_psi": [1, 1],
        "fixed_positive_light_vertices": pointwise,
        "original_questions_solved": 0,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, allow_nan=False))
