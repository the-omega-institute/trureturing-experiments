"""Certify a radius-five curvature reader on the two actual joint textures."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
from subprocess import check_output


REPLAY = Path("experiments/ch39-omega-research/replay")
COMMIT = "4b1b1a102fc71ac81676f2de4bc19a0cbce30aa9"
SUPPORT = "ch39-local-flavor-flux-radius-obstruction.py"
JOINTS = "ch39-two-joint-zeros-electroweak-anomalies.py"
SOURCES = {
    SUPPORT: "61bf987ad350ae7dcd9b7ae255a02cccbbdcad4bbc2d703937328f450b7a8e34",
    JOINTS: "a729f6d4d7c8b81142d0b8f15b0c2e5f70dfbd0a862fc7de459f49d6daf94ddf",
}
RADIUS = 5
ANCHOR_OFFSETS = range(-4, 2)
DENOMINATOR = len(ANCHOR_OFFSETS)**2
ZERO = (0, 0)


def pinned(repo, filename):
    path = REPLAY / filename
    content = check_output(["git", "-C", str(repo), "show", f"{COMMIT}:{path}"])
    if sha256(content).hexdigest() != SOURCES[filename]:
        raise ValueError(f"Pinned SHA-256 mismatch for {path}")
    namespace = {"__name__": "pinned_source", "__file__": str(path)}
    exec(compile(content, str(path), "exec"), namespace)
    return namespace


def square_addresses(model, np):
    sites, axes, faces, shift = (model[key] for key in ("SITES", "AXES", "FACES", "shift"))
    edges = model["original_edges"]()
    assert len(edges) == 425
    fields = {face: {} for face in faces}
    for site in sites:
        endpoint = site
        address = [0, 0]
        for axis in axes:
            link = edges.get((endpoint, axis), ZERO)
            address = [total + step for total, step in zip(address, link)]
            endpoint = shift(endpoint, axis)
        assert shift(endpoint, 4) == site
        assert tuple(-total for total in address) == edges.get((endpoint, 4), ZERO)
        for i, j in faces:
            first = edges.get((site, i), ZERO)
            second = edges.get((shift(site, i), j), ZERO)
            third = edges.get((shift(site, j), i), ZERO)
            fourth = edges.get((site, j), ZERO)
            fields[i, j][site] = tuple(a + b - c - d for a, b, c, d in
                                      zip(first, second, third, fourth))
    alphabet = sorted({value for field in fields.values() for value in field.values()})
    assert ZERO in alphabet and len(alphabet) == 11
    codes = {address: code for code, address in enumerate([ZERO] + [
        address for address in alphabet if address != ZERO
    ])}
    shape = (model["L"],)*len(axes)
    squares = {
        face: np.fromiter((codes[field[site]] for site in sites), dtype=np.uint8).reshape(shape)
        for face, field in fields.items()
    }
    return edges, squares, tuple(codes)


def phase_certificate(joints, alphabet, flint):
    arb, acb, ctx = flint.arb, flint.acb, flint.ctx
    ctx.threads = 1
    values = {(0, ZERO): acb(1)}
    height_cuts = {}
    nontrivial = {}
    with ctx.workprec(192):
        ref, a, b = [(1 - arb(chord)/1734).acos() for chord in (244, 724, 804)]
        certify_height = joints["certify_height"]
        for number, (denominator, numerators) in joints["HEIGHT_CUTS"].items():
            height, height_cuts[number] = certify_height(number, denominator, numerators, acb, arb)
            phases = [acb(0, (a-ref)*height*p + (b-ref)*height*q).exp()
                      for p, q in alphabet]
            for address, phase in zip(alphabet, phases):
                if address != ZERO:
                    values[number, address] = phase
            assert all(abs(phase-1) > arb(5)/4 for phase in phases[1:])
            nontrivial[number] = [bool(abs(phase-1) > 1) for phase in phases]
            assert nontrivial[number] == [False] + [True]*(len(alphabet)-1)
        pairs = list(combinations(values, 2))
        assert len(pairs) == 210
        assert all(abs(values[left]-values[right]) > arb(583)/10**6 for left, right in pairs)
    return nontrivial, {
        "height_cuts": height_cuts,
        "unit_and_nonzero_phase_labels": len(values),
        "phase_pairs_checked": len(pairs),
        "chord_separation_strict_lower": [583, 10**6],
        "nonzero_phase_distance_to_unit_strict_lower": [5, 4],
    }


def loop_offsets(face, loop, axis):
    return range(-RADIUS, RADIUS + 1 + int(axis in face) - int(axis in loop))


def anchor_visible(face, axis, measured, np):
    # measured is the result of testing |W-1| > 1 on the two oriented loop fields.
    # A positive-axis onset uses two loops whose bases differ by that axis.
    seen = np.zeros_like(next(iter(measured.values())))
    for loop, nontrivial in measured.items():
        onset = nontrivial & ~np.roll(nontrivial, 1, axis)
        allowed = loop_offsets(face, loop, axis)
        assert all(offset in allowed and offset-1 in allowed for offset in ANCHOR_OFFSETS)
        for other in range(onset.ndim):
            if other != axis:
                onset = np.logical_or.reduce([
                    np.roll(onset, -offset, other) for offset in loop_offsets(face, loop, other)
                ])
        for offset in ANCHOR_OFFSETS:
            seen |= np.roll(onset, -offset, axis)
    return seen


def read_curvature(measured, model, np):
    return {
        face: int(period) * (anchor_visible(face, face[0], measured, np) &
                             anchor_visible(face, face[1], measured, np))
        for face, period in model["PERIODS"].items()
    }


def verify_anchor_onsets(measured, np):
    for loop, marked in measured.items():
        for axis in range(marked.ndim):
            onsets = np.nonzero(marked & ~np.roll(marked, 1, axis))[axis]
            assert len(onsets) and np.all(onsets == 0), (loop, axis)


def patch_classes(edges, squares, model, np):
    # An unequal fingerprint proves unequal words. For every repeated
    # fingerprint, compare the full ordered words before counting any class.
    classes = {}
    L = model["L"]
    axes, sites = model["AXES"], model["SITES"]
    for face in model["FACES"]:
        fingerprint = np.zeros((L,)*len(axes), dtype=np.uint64)
        for loop, field in squares.items():
            word = field.astype(np.uint64)
            for axis, base in zip(axes, (131, 137, 139, 149)):
                rolled = np.zeros_like(word)
                for offset in loop_offsets(face, loop, axis):
                    rolled *= np.uint64(base)
                    rolled += np.roll(word, -offset, axis)
                word = rolled
            fingerprint *= np.uint64(151)
            fingerprint += word
        buckets = defaultdict(list)
        for site, value in zip(sites, fingerprint.flat):
            buckets[int(value)].append(site)
        flat = []
        square_classes = 0
        for value, bucket in buckets.items():
            if len(bucket) == 1 and value:
                square_classes += 1
                continue
            exact = defaultdict(list)
            for site in bucket:
                word = []
                for loop, field in squares.items():
                    indices = [[(site[axis] + offset) % L
                                for offset in loop_offsets(face, loop, axis)] for axis in axes]
                    word.append(field[np.ix_(*indices)].tobytes())
                exact[tuple(word)].append(site)
            for word, members in exact.items():
                assert len(members) == 1, (face, members)
                if any(any(part) for part in word):
                    square_classes += 1
                else:
                    flat.extend(members)
        assert square_classes + len(flat) == L**len(axes)
        for center in flat:
            vertices = [
                {(center[axis]+offset) % L for offset in
                 range(-RADIUS, RADIUS+1+int(axis in face))}
                for axis in axes
            ]
            for site, direction in edges:
                end = model["shift"](site, direction)
                assert not all(site[axis] in vertices[axis] and end[axis] in vertices[axis]
                               for axis in axes)
        classes[face] = {"nonflat_per_target": square_classes,
                         "flat_bases_in_fixed_representative": flat,
                         "classes_two_targets_and_vacuum": 2*square_classes + 1}
    assert [len(row["flat_bases_in_fixed_representative"]) for row in classes.values()] == [
        0, 0, 0, 0, 0, 1
    ]
    return classes


def bianchi(field, cube, np):
    coboundary = np.zeros_like(next(iter(field.values())))
    for omitted, axis in enumerate(cube):
        face = cube[:omitted] + cube[omitted+1:]
        coboundary += (-1)**omitted * (np.roll(field[face], -1, axis) - field[face])
    return coboundary


def verify_clear_planes(model, edges):
    # The fixed geometric witness is used only to exclude smaller radii.
    shift = model["shift"]
    L = model["L"]
    endpoints = {site for site, _ in edges}
    endpoints.update(shift(site, direction) for site, direction in edges)
    assert len(endpoints) == 259
    return [
        min(max(model["circle_distance"](site[axis], model["WITNESS"][axis], L)
                for axis in model["COMPLEMENT"][face]) for site in endpoints)
        for face in model["FACES"]
    ]


def check_curvature(field, model, np, vacuum=False):
    L = model["L"]
    for cube in model["CUBES"]:
        assert np.all(bianchi(field, cube, np) == 0)
    periods = []
    for face, values in field.items():
        expected = 0 if vacuum else model["PERIODS"][face]
        assert np.all(values.sum(axis=face) == DENOMINATOR*expected)
        periods.append(expected)
    p12, p13, p14, p23, p24, p34 = periods
    chern_square = 2*(p12*p34 - p13*p24 + p14*p23)
    assert chern_square == (0 if vacuum else 6)
    return {"periods": periods, "chern_square": chern_square,
            "cubes_checked": len(model["CUBES"])*L**4,
            "coordinate_tori_checked": len(field)*L**2,
            "nonzero_plaquettes": int(sum(np.count_nonzero(values) for values in field.values()))}


def verify_sheet(field, model, np):
    # Independent comparison uses the fixed representative in the proof only.
    shape = next(iter(field.values())).shape
    coordinates = np.indices(shape)
    width = len(ANCHOR_OFFSETS)
    representative_sites = (tuple((coordinate+1) % model["L"] for coordinate in site)
                            for site in model["SITES"])
    links = np.asarray([model["link_angles"](site) for site in representative_sites]).reshape(
        shape + (len(model["AXES"]),)
    )
    for (i, j), values in field.items():
        expected = model["PERIODS"][i, j] * (((coordinates[i] + 1) % model["L"] < width) &
                                               ((coordinates[j] + 1) % model["L"] < width))
        # x = u - 1 in this comparison, with u in the pinned width-six sheet.
        assert np.array_equal(values, expected)
        curl = (np.roll(links[..., j], -1, i) - links[..., j] -
                np.roll(links[..., i], -1, j) + links[..., i])
        principal = (curl + DENOMINATOR//2) % DENOMINATOR - DENOMINATOR//2
        assert np.array_equal(principal, values)


def check_off_orbit_example(model, np):
    # One first-direction link at the origin is -1. Its fifth-link
    # compensator can close the ordered five-step paths as in the targets.
    shape = (model["L"],)*len(model["AXES"])
    first_link = np.ones(shape, dtype=np.int8)
    first_link[0, 0, 0, 0] = -1
    square12 = first_link * np.roll(first_link, -1, 1)
    marked12 = abs(square12 - 1) > 1
    field = read_curvature({(0, 1): marked12, (2, 3): np.zeros_like(marked12)}, model, np)
    cube = (0, 1, 2)
    site = (0, 0, RADIUS, 0)
    numerator = int(bianchi(field, cube, np)[site])
    assert numerator == -1
    return {"cube_axes_1_based": [axis+1 for axis in cube], "cube_base": site,
            "bianchi_in_turns": [numerator, DENOMINATOR]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[2],
                        help="public experiment Git checkout containing the pinned object")
    options = parser.parse_args()
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                     "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[variable] = "1"
    import flint
    import numpy as np

    model, joints = (pinned(options.repo, source) for source in (SUPPORT, JOINTS))
    assert model["L"] == 13 and model["WIDTH"] == len(ANCHOR_OFFSETS)
    edges, squares, alphabet = square_addresses(model, np)
    phases, certificate = phase_certificate(joints, alphabet, flint)
    classes = patch_classes(edges, squares, model, np)
    clear = verify_clear_planes(model, edges)
    assert clear == [RADIUS]*len(model["FACES"])
    anchors = ((0, 1), (2, 3))
    outcomes = {}
    for name, truth_table in [("vacuum", [False]*len(alphabet)), *phases.items()]:
        measured = {loop: np.asarray(truth_table, dtype=bool)[squares[loop]] for loop in anchors}
        vacuum = name == "vacuum"
        if not vacuum:
            verify_anchor_onsets(measured, np)
        curvature = read_curvature(measured, model, np)
        outcomes[str(name)] = check_curvature(curvature, model, np, vacuum=vacuum)
        if vacuum:
            assert outcomes[str(name)]["nonzero_plaquettes"] == 0
        else:
            verify_sheet(curvature, model, np)
            assert outcomes[str(name)]["nonzero_plaquettes"] == (
                len(model["FACES"])*DENOMINATOR*model["L"]**2
            )
    result = {
        "source_commit": COMMIT,
        "source_sha256": SOURCES,
        "lattice_period": model["L"],
        "original_modified_edges_by_direction": [
            sum(direction == axis for _, direction in edges) for axis in range(5)
        ],
        "fifth_closure_paths_checked": len(model["SITES"]),
        "orientation_order_1_based": [[i+1, j+1] for i, j in model["FACES"]],
        "square_address_alphabet": alphabet,
        "arb": certificate,
        "radius": RADIUS,
        "smaller_radius_clear_plane_vertex_distances": clear,
        "anchor_offsets_relative_to_output_base": list(ANCHOR_OFFSETS),
        "patch_classes_in_orientation_order": list(classes.values()),
        "max_abs_flux_in_turns": [1, DENOMINATOR],
        "curvature": outcomes,
        "off_orbit_counterexample": check_off_orbit_example(model, np),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
