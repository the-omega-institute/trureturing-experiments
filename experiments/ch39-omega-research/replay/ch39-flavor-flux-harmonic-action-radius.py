"""Replay the pinned five-link textures and the exact flavor action bounds."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from subprocess import check_output


PROJECT = Path("experiments/ch39-omega-research")
PIN = "bb6c5d446449bb68279389d222a9aa05e633716d"
WILSON = "ch39-local-wilson-observable-flavor-radius"
SUPPORT = "ch39-local-flavor-flux-radius-obstruction.py"
JOINTS = "ch39-two-joint-zeros-electroweak-anomalies.py"
PIN_HASHES = {
    "README.md": "3f586b84eeedc7c05cc7772a80ee2e52cb97557bfc4f25266710fa6d047752b2",
    f"replay/{WILSON}.md": "18002380f12fe497d4223471343815398940e2e2dd96c97e40ba3129e61e6688",
    f"replay/{WILSON}.py": "fae0e8f373fcb8254272143d961c7c600ac2b001c893235624262249a5454711",
}
FLAT_BASE = (8, 8, 7, 7)
TARGET = (0, 1)
FLAT_FACE = (2, 3)


def pinned_inputs(repo):
    path = PROJECT / "replay" / f"{WILSON}.py"
    contents = {}
    for name, expected in PIN_HASHES.items():
        blob = check_output(["git", "-C", str(repo), "show", f"{PIN}:{PROJECT / name}"])
        if sha256(blob).hexdigest() != expected:
            raise ValueError(f"Pinned SHA-256 mismatch for {name}")
        contents[PROJECT / name] = blob
    previous = {"__name__": "pinned_wilson", "__file__": str(path)}
    exec(compile(contents[path], str(path), "exec"), previous)
    model, joints = (previous["pinned"](repo, name) for name in (SUPPORT, JOINTS))
    return previous, model, joints


def pfaffian(m):
    m12, m13, m14, m23, m24, m34 = m
    return m12*m34 - m13*m24 + m14*m23


def check_flat_patch(model, edges):
    length = model["L"]
    axes = model["AXES"]
    patch = tuple({(FLAT_BASE[k] + step) % length for step in
                   range(-5, 6 + int(k in FLAT_FACE))} for k in axes)
    assert tuple(map(len, patch)) == (11, 11, 12, 12)
    patch_vertices = set(product(*patch))
    shift = model["shift"]
    internal_counts = []
    for direction in range(5):
        internal = [site for site in patch_vertices if shift(site, direction) in patch_vertices]
        assert all((site, direction) not in edges for site in internal)
        internal_counts.append(len(internal))
        if direction == 4:
            for site in internal:
                current = shift(site, direction)
                for axis in axes:
                    assert current in patch_vertices
                    current = shift(current, axis)
                assert current == site
    box = [set(range(size)) for size in (4, 4, 3, 3)]
    intersection = [sorted(vertices & original) for vertices, original in zip(patch, box)]
    assert intersection == [[0, 3], [0, 3], [0, 2], [0, 2]]
    for face in model["FACES"]:
        for axis in axes:
            assert len({step % length for step in range(-6, 7 + int(axis in face))}) == length
    return {
        "base": FLAT_BASE,
        "orientation": [i + 1 for i in FLAT_FACE],
        "vertices": len(patch_vertices),
        "internal_edges_including_fifth_in_direction_order": internal_counts,
        "nonzero_address_edges": 0,
        "intersection_with_source_box_by_axis": intersection,
        "radius_6_vertices_per_orientation": length**4,
    }


def check_textures(previous, model, joints, np, flint):
    edges, squares, alphabet = previous["square_addresses"](model, np)
    truth_tables, phase_evidence = previous["phase_certificate"](joints, alphabet, flint)
    classes = previous["patch_classes"](edges, squares, model, np)
    assert list(truth_tables) == [99596, 4194321]
    assert classes[FLAT_FACE]["flat_bases_in_fixed_representative"] == [FLAT_BASE]
    clearances = previous["verify_clear_planes"](model, edges)
    assert clearances == [5]*6
    zero = np.zeros_like(squares[TARGET], dtype=bool)
    vacuum = previous["read_curvature"]({TARGET: zero, FLAT_FACE: zero}, model, np)
    vacuum_check = previous["check_curvature"](vacuum, model, np, vacuum=True)
    assert vacuum_check["nonzero_plaquettes"] == 0
    old = {}
    for number, truth_table in truth_tables.items():
        measured = {face: np.asarray(truth_table, dtype=bool)[squares[face]]
                    for face in (TARGET, FLAT_FACE)}
        assert alphabet[int(squares[TARGET][(0, 0, 0, 0)])] == (2, 0)
        assert measured[TARGET][(0, 0, 0, 0)]
        previous["verify_anchor_onsets"](measured, np)
        field = previous["read_curvature"](measured, model, np)
        old[str(number)] = previous["check_curvature"](field, model, np)
        previous["verify_sheet"](field, model, np)
        numerators_squared = sum(int(np.square(values).sum()) for values in field.values())
        assert numerators_squared == old[str(number)]["nonzero_plaquettes"] == 36504
    return {
        "flat_patch": check_flat_patch(model, edges),
        "five_link_closure_paths_checked": len(model["SITES"]),
        "phase_evidence": phase_evidence,
        "radius_5_patch_classes": list(classes.values()),
        "clear_plane_vertex_distances": clearances,
        "global_detector_witness": {"orientation": [1, 2], "base": [0, 0, 0, 0],
                                    "address": [2, 0]},
        "previous_curvature": old,
        "vacuum_curvature": vacuum_check,
    }


def check_uniform_lifts(minimizers, model, np):
    length = model["L"]
    axes, faces = model["AXES"], model["FACES"]
    grid = np.indices((length,)*len(axes), dtype=np.int32)
    for m in minimizers:
        # Link exponent numerators in units of one turn divided by L^2.
        links = np.zeros_like(grid)
        for (i, j), flux in zip(faces, m):
            links[j] += flux * grid[i]
            links[i] -= flux * length * grid[j] * (grid[i] == length-1)
        for (i, j), flux in zip(faces, m):
            curl = links[i] + np.roll(links[j], -1, i) - np.roll(links[i], -1, j) - links[j]
            assert np.all((curl - flux) % length**2 == 0)
    return len(minimizers)*len(faces)*len(model["SITES"])


def check_projected_witness(previous, model, np, diagonal, sharp_gap):
    length = model["L"]
    plane_size = length**2
    axes, faces = model["AXES"], model["FACES"]
    a, b = FLAT_FACE
    grid = np.indices((length,)*len(axes), dtype=np.float64)
    symbol = np.expm1((2j*np.pi/length) * grid)
    norm_squared = np.sum(abs(symbol)**2, axis=0)
    norm_squared[(0,)*len(axes)] = 1  # The projector is zero at this mode.
    contraction = np.zeros_like(symbol)
    contraction[a] = -symbol[b].conj()
    contraction[b] = symbol[a].conj()
    field = {}
    for i, j in faces:
        projected_symbol = (symbol[i]*contraction[j] - symbol[j]*contraction[i]) / norm_squared
        kernel = np.fft.ifftn(projected_symbol, axes=axes)
        assert np.max(abs(kernel.imag)) < 1e-13
        delta = np.roll(kernel.real, FLAT_BASE, axis=axes)
        period = model["PERIODS"][i, j]
        correction = -model["PERIODS"][FLAT_FACE]*delta / (plane_size*float(diagonal))
        field[i, j] = period/plane_size + correction
    assert abs(field[FLAT_FACE][FLAT_BASE]) < 1e-13
    for cube in model["CUBES"]:
        assert np.max(abs(previous["bianchi"](field, cube, np))) < 1e-13
    for face, values in field.items():
        assert np.max(abs(values.sum(axis=face) - model["PERIODS"][face])) < 1e-13
    total = sum(float(np.square(values).sum()) for values in field.values())
    assert abs(total - float(6 + sharp_gap)) < 1e-13
    return {"cubes_checked": len(model["CUBES"])*len(model["SITES"]),
            "coordinate_tori_checked": len(faces)*plane_size, "tolerance": "1e-13"}


def action_results(previous, model, np, flint):
    length = model["L"]
    plane_size = length**2
    sites = len(model["SITES"])
    faces = model["FACES"]
    assert length == 13 and len(faces) == 6 and sites == length**4
    minimizers = []
    next_constant_action = None
    # Every vector of norm squared at most seven lies in this box.
    for m in product(range(-2, 3), repeat=6):
        norm_squared = sum(x*x for x in m)
        a, b, c, d, e, f = m
        assert norm_squared - 2*pfaffian(m) == (a-f)**2 + (b+e)**2 + (c-d)**2
        if pfaffian(m) != 3:
            continue
        if norm_squared == 6:
            minimizers.append(m)
        elif next_constant_action is None or norm_squared < next_constant_action:
            next_constant_action = norm_squared
    assert minimizers == sorted((a, b, c, c, -b, a) for a, b, c in product((-1, 1), repeat=3))
    assert next_constant_action == 7
    selected = tuple(model["PERIODS"][face] for face in faces)
    assert selected in minimizers and all(abs(m[-1]) == 1 for m in minimizers)

    # On all nontrivial Fourier modes, wedge with the nonzero d-symbol has rank three.
    exact_dimension = 3*sum(any(k) for k in model["SITES"])
    projector_diagonal = Fraction(exact_dimension, len(faces)*sites)
    plane_gap = Fraction(1, plane_size*(plane_size-1))
    sharp_gap = Fraction(1, plane_size**2) / projector_diagonal
    old_action = Fraction(6*model["WIDTH"]**2*plane_size, model["DENOMINATOR"]**2)
    assert plane_gap == Fraction(1, 28392)
    assert sharp_gap == Fraction(1, 14280) and plane_gap < sharp_gap < next_constant_action-6
    assert old_action == Fraction(169, 6)

    # Exact rational bounds for the Wilson inequalities in the companion proof.
    pi_upper = Fraction(22, 7)
    t_upper = pi_upper / plane_size
    h_upper = Fraction(3, plane_size)
    assert 12*pi_upper**2 < 128
    assert 2*pi_upper**2*h_upper**2 + 4*pi_upper**2*h_upper*(Fraction(1, 2)+h_upper) < 1
    assert 3 - 4*t_upper**2 > Fraction(5, 2) and Fraction(25, 4) > 6
    assert 1 - t_upper**2 > Fraction(6, 7)
    with flint.ctx.workprec(192):
        angle = flint.arb.pi() / plane_size
        unit_cost = 2*angle.sin()**2
        assert 6*sites*unit_cost < 128
        assert 2*(3*angle).sin()**2 > 6*unit_cost
        assert angle.cos()**2 > flint.arb(6)/7

    return {
        "lattice_period": length,
        "sites": sites,
        "orientation_order_1_based": [[i + 1, j + 1] for i, j in faces],
        "integral_flux_minimizers": minimizers,
        "uniform_lift_plaquettes_checked": check_uniform_lifts(minimizers, model, np),
        "curvature_denominator_in_turns": plane_size,
        "reader_selected_flux": selected,
        "quadratic_global_minimum": 6,
        "first_other_constant_action": next_constant_action,
        "quadratic_previous_action": str(old_action),
        "quadratic_previous_excess": str(old_action - 6),
        "single_plane_cauchy_gap": str(plane_gap),
        "exact_2_cochain_dimension": exact_dimension,
        "exact_projector_diagonal": str(projector_diagonal),
        "sharp_radius_5_gap": str(sharp_gap),
        "sharp_radius_5_action": str(6 + sharp_gap),
        "sharp_radius_5_fft_witness": check_projected_witness(
            previous, model, np, projector_diagonal, sharp_gap
        ),
        "minimum_radius_for_a_quadratic_minimizer": 6,
        "wilson_minimum": "6*13^4*(1-cos(2*pi/169))",
        "wilson_real_closed_principal_lift": [-0.5, 0.5],
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[3],
                        help="public experiment Git checkout containing the pinned objects")
    options = parser.parse_args()
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                     "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[variable] = "1"
    import flint
    import numpy as np

    previous, model, joints = pinned_inputs(options.repo)
    result = {
        "source_commits_and_sha256": {
            PIN: PIN_HASHES,
            previous["COMMIT"]: {f"replay/{name}": digest for name, digest in previous["SOURCES"].items()},
        },
        "textures": check_textures(previous, model, joints, np, flint),
        "action": action_results(previous, model, np, flint),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
