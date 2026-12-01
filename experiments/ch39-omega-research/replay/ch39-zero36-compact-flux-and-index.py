"""Replay compact U(1) flux and cube currents for the published zero #36 kernel."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
PERIOD = 13
HALF = Fraction(1, 2)
AXES = tuple(range(4))
PAIRS = tuple(combinations(range(5), 2))
TRIPLES = tuple(combinations(range(5), 3))
COORD_PAIRS = tuple(combinations(AXES, 2))
COORD_TRIPLES = tuple(combinations(AXES, 3))
MIXED_TRIPLES = tuple(triple for triple in TRIPLES if 4 in triple)
WINDINGS = (1, 2, 3, 4, 75, 150, 225, 300)
INDEX = dict(zip(WINDINGS, (0, 0, 0, 0, 3, 3, 0, 1), strict=True))
CROSSING_WINDOW = (Fraction("114.3204780"), Fraction("114.3204784"))
CROSSING_BRACKET = ("114.3204781910454568547174", "114.3204781910454568547175")
SOURCES = {
    "ch39-free-torus-magnetic-cover.py":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-zero36-first-certified-box-winding.py":
        "568aed3d356558f727a1d7f93e6b60077c4771246d78e76aee49cec93930d3e8",
}


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":")), flush=True)


def dyadic(pair):
    mantissa, exponent = pair
    return mantissa * Fraction(2)**exponent


def ball(value):
    return arb(value.numerator) / value.denominator


def wrapped(value):
    return value - int(value.floor().unique_fmpz())


def wrap_box(lift):
    result = []
    for lo, hi in lift:
        assert lo // 1 == hi // 1
        integer = lo // 1
        result.append((lo - integer, hi - integer))
    return tuple(result)


def contains(box, point):
    return all(ball(lo) < value < ball(hi)
               for (lo, hi), value in zip(box, point, strict=True))


def read_records(path):
    return [json.loads(line) for line in path.read_bytes().splitlines()]


def source_turns(phase, winding_rows):
    alpha = [(1 - arb(d)/1734).acos() for d in (244, 724, 804)]
    slopes = [(clock - alpha[0])/(2*arb.pi()) for clock in alpha[1:]]
    _, guard = phase["counted_phase"](36, slopes)
    assert guard["guard_ticks"][0] == 593584523926312616787206023655866898
    assert guard["guard_counts"] == [35, 36]
    x, y, scale = phase["GAUGE_RECTS"][36]
    source_box = tuple(tuple(Fraction(tick, scale) for tick in bounds) for bounds in (x, y))

    zero = acb.zeta_zero(36)
    actual = tuple(wrapped(zero.imag * slope) for slope in slopes)
    assert zero.real == arb(1)/2 and contains(source_box, actual)
    inputs, = (row for row in winding_rows if row["kind"] == "inputs")
    assert inputs["baseline"] == "fcb5c88f840f89138ca3ed7ab9a12858fc331fbd"
    assert inputs["magnetic_model"] == {"period": PERIOD, "mass": "139/40", "color": "identity"}
    target = inputs["target"]
    assert (target["zero"], target["counts"]) == (36, [35, 36])
    assert contains(tuple(tuple(map(dyadic, bounds)) for bounds in target["turns_dyadic"]),
                    actual)
    return slopes, actual, source_box, guard


def spectral_records(rows, actual, magnetic):
    zero_cells = magnetic["old_zero_cover"]()
    assert len(zero_cells) == 14400
    assert magnetic["digest"](sorted(zero_cells)) == (
        "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3"
    )
    summary, = (row for row in rows if row["kind"] == "summary")
    assert (summary["gap_scale"], summary["minimum_abs_winding"]) == (10**12, 75)
    spectra = {}
    for h in WINDINGS:
        turns = tuple(wrapped(h*value) for value in actual)
        if h <= 4:
            record, = (row for row in rows if row["kind"] == "exclusion"
                       and row["h"] == h and row["k"] == 1)
            cell = tuple(record["cell"])
            assert record["method"] == "closed_zero_cell_512" and cell in zero_cells
            assert contains(tuple((Fraction(i, 512), Fraction(i+1, 512)) for i in cell),
                            turns)
            spectra[h] = {"index": record["I"], "inertia": [518, 518],
                          "closed_zero_cell_512": cell}
        else:
            record, = (row for row in rows if row["kind"] == "witness"
                       and row["h"] == 75 and row["k"] == h//75)
            assert record["method"] == "arb_congruence" and record["status"] == "invertible"
            assert contains(tuple(tuple(map(dyadic, bounds)) for bounds in record["turns_dyadic"]),
                            turns)
            inertia = [record["negative"], record["positive"]]
            assert inertia == [518 + INDEX[h], 518 - INDEX[h]]
            assert record["schur_ticks"] > 0 and record["wilson_ticks"] > 0
            spectra[h] = {"index": record["I"], "inertia": inertia,
                          "schur_gap_lower_e12": record["schur_ticks"],
                          "wilson_gap_lower_e12": record["wilson_ticks"]}
        assert spectra[h]["index"] == INDEX[h]
    return spectra


def crossing_box(slopes, rows):
    crossing, = (row for row in rows if row["kind"] == "crossing")
    summary, = (row for row in rows if row["kind"] == "summary")
    assert tuple(crossing["bracket"]) == tuple(summary["first_singular_bracket"]) == CROSSING_BRACKET
    assert summary["first_singular_angle"] == 2
    assert summary["before"] == [3, 3, 0, 1] and summary["after"] == [3, 2, 0, 1]
    assert crossing["doubled_index"] == [3, 2]
    assert (crossing["kernel_dimension"], crossing["upward_spectral_flow"]) == (1, 1)
    lo, hi = CROSSING_WINDOW
    assert lo < Fraction(CROSSING_BRACKET[0]) < Fraction(CROSSING_BRACKET[1]) < hi
    scale = 10**12
    lifts = []
    for slope in slopes:
        assert slope > 0
        lower = int((ball(lo)*150*slope*scale).floor().unique_fmpz())
        upper = int((ball(hi)*150*slope*scale).ceil().unique_fmpz())
        lifts.append((Fraction(lower, scale), Fraction(upper, scale)))
    return wrap_box(lifts)


def moved(array, step):
    return np.roll(array, tuple(-v for v in step), axis=AXES)


def addresses(magnetic):
    model = magnetic["load_magnetic"]()
    edges, sites = model["closed"]["paths"]()
    steps = tuple(map(tuple, model["STEPS"]))
    assert model["N"] == PERIOD and len(edges) == 425 and len(sites) == 259
    address_rows = sorted([*x, i, p, q] for (x, i), (p, q) in edges.items())
    assert magnetic["digest"](address_rows) == magnetic["EDGE_SHA"]

    links = np.zeros((5,) + (PERIOD,)*4 + (2,), dtype=np.int64)
    for (x, i), pq in edges.items():
        links[i][x] = pq
    offset = (0,)*4
    ordered_loop = np.zeros_like(links[0])
    for link, step in zip(links, steps, strict=True):
        ordered_loop += moved(link, offset)
        offset = tuple(a+b for a, b in zip(offset, step, strict=True))
    assert offset == (0,)*4 and np.all(ordered_loop == 0)

    cells = {}
    for i, j in PAIRS:
        face = moved(links[j], steps[i]) - links[j] - moved(links[i], steps[j]) + links[i]
        values, codes = np.unique(face.reshape(-1, 2), axis=0, return_inverse=True)
        cells[i, j] = tuple(map(tuple, values.tolist())), codes.reshape((PERIOD,)*4)
    coordinate_addresses = set().union(*(cells[pair][0] for pair in COORD_PAIRS))
    assert coordinate_addresses == (
        {(p, 0) for p in range(-3, 4)} | {(0, q) for q in range(-2, 3)}
    )
    return cells, steps, sorted(coordinate_addresses)


def branch_windings(box, face_cells):
    corners = tuple(product(*box))
    sheets = {}
    margins = {}
    for address in sorted(set().union(*(values for values, _ in face_cells.values()))):
        p, q = address
        values = [p*x + q*y for x, y in corners]
        lo, hi = min(values), max(values)
        sheet = (lo + HALF) // 1
        margin = min(lo - sheet + HALF, sheet + HALF - hi)
        assert margin > 0, (box, address, lo, hi)
        sheets[address], margins[address] = sheet, margin
    assert all(sheets[-p, -q] == -sheets[p, q]
               for p, q in sheets if (-p, -q) in sheets)
    return sheets, margins


def integer_fields(face_cells, steps, sheets):
    faces = {pair: np.asarray([sheets[pq] for pq in values], dtype=np.int64)[codes]
             for pair, (values, codes) in face_cells.items()}
    fluxes = {pair: -faces[pair].sum(axis=pair) for pair in COORD_PAIRS}

    def delta(field, direction):
        return moved(field, steps[direction]) - field

    currents = {(i, j, k): -delta(faces[j, k], i) + delta(faces[i, k], j)
                - delta(faces[i, j], k) for i, j, k in TRIPLES}
    for triple in COORD_TRIPLES:
        for position, normal in enumerate(triple):
            pair = tuple(axis for axis in triple if axis != normal)
            flux = fluxes[pair]
            transverse = [axis for axis in AXES if axis not in pair]
            # Orient the current by the normal followed by the two plane axes.
            assert np.array_equal((-1)**position * currents[triple].sum(axis=pair),
                                  np.roll(flux, -1, axis=transverse.index(normal)) - flux)
    for i, j, k, l in combinations(range(5), 4):
        assert np.all(delta(currents[j, k, l], i) - delta(currents[i, k, l], j)
                      + delta(currents[i, j, l], k) - delta(currents[i, j, k], l) == 0)
    return faces, fluxes, currents


def label(axes):
    return "".join(str(axis+1) for axis in axes)


def sparse(field):
    return [[*point, int(field[point])]
            for point in map(tuple, np.argwhere(field).tolist())]


def differences(left, right):
    return {label(axes): int(np.count_nonzero(left[axes] != right[axes])) for axes in left}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("winding_certificate", type=Path)
    parser.add_argument("crossing_certificate", type=Path)
    args = parser.parse_args()

    for source, digest in SOURCES.items():
        assert sha256((ROOT / source).read_bytes()).hexdigest() == digest, source
    magnetic, phase = (run_path(str(ROOT / name)) for name in SOURCES)
    ctx.prec, ctx.threads = 256, 1
    winding_rows = read_records(args.winding_certificate)
    slopes, actual, source_box, guard = source_turns(phase, winding_rows)
    spectra = spectral_records(winding_rows, actual, magnetic)
    crossing = crossing_box(slopes, read_records(args.crossing_certificate))
    boxes = {h: wrap_box(tuple((h*lo, h*hi) for lo, hi in source_box)) for h in WINDINGS}
    boxes["crossing"] = crossing

    face_cells, steps, coordinate_addresses = addresses(magnetic)
    # Certify every distinct address on every complete box before using any branch.
    branches = {case: branch_windings(box, face_cells) for case, box in boxes.items()}
    fields = {case: integer_fields(face_cells, steps, sheets)
              for case, (sheets, _) in branches.items()}
    emit({"period": PERIOD, "zero_guard": guard, "edge_address_sha256": magnetic["EDGE_SHA"],
          "coordinate_addresses": coordinate_addresses,
          "plane_axes": [label(pair) for pair in COORD_PAIRS],
          "cube_axes": [label(triple) for triple in COORD_TRIPLES],
          "lattice_origin": 0, "flux_entries": len(COORD_PAIRS)*PERIOD**2,
          "coordinate_current_entries": len(COORD_TRIPLES)*PERIOD**4})
    support = list(product(range(3), repeat=2))
    flux_12 = {"crossing": 3, 1: -3, 2: 0, 3: -3, 4: 0,
               75: -3, 150: 3, 225: 0, 300: -3}
    for case, box in boxes.items():
        _, flux, currents = fields[case]
        sheets, margins = branches[case]
        flux_value = flux_12[case]
        expected = [[*point, flux_value] for point in support] if flux_value else []
        assert sparse(flux[0, 1]) == expected
        assert all(not np.any(flux[pair]) for pair in COORD_PAIRS[1:])
        emit({"case": case, "box": [list(map(str, interval)) for interval in box],
              "coordinate_cut_margin": str(min(margins[pq] for pq in coordinate_addresses)),
              "all_ten_face_cut_margin": str(min(margins.values())),
              "positive_axis_address_sheets": [sheets[pq] for pq in
                                                ((1, 0), (2, 0), (3, 0), (0, 1), (0, 2))],
              "flux_nonzero": {label(p): sparse(flux[p]) for p in COORD_PAIRS},
              "coordinate_current_nonzero": {label(t): sparse(currents[t]) for t in COORD_TRIPLES},
              "spectrum": spectra[case] if case in spectra else
              {"endpoint_heights": list(map(str, CROSSING_WINDOW)), "endpoint_indices": [3, 2],
               "endpoint_inertias": [[521, 515], [520, 516]], "root_bracket": CROSSING_BRACKET},
              **({"mixed_current_nonzero": {label(t): sparse(currents[t]) for t in MIXED_TRIPLES}}
                 if case == "crossing" else {})})

    for h, k in ((1, 75), (75, 300), (150, "crossing")):
        face_left, flux_left, current_left = fields[h]
        face_right, flux_right, current_right = fields[k]
        face_diff = differences(face_left, face_right)
        flux_diff = differences(flux_left, flux_right)
        current_diff = differences(current_left, current_right)
        assert not any(flux_diff.values())
        assert [current_diff[label(t)] for t in COORD_TRIPLES] == (
            [0, 0, 16, 16] if h == 1 else [0]*4
        )
        if h == 75:
            assert all(face_diff[label(pair)] == 0 for pair in COORD_PAIRS)
            assert [current_diff[label(t)] for t in MIXED_TRIPLES] == [10, 14, 14, 26, 26, 6]
        if k == "crossing":
            assert not any(face_diff.values()) and not any(current_diff.values())
        emit({"comparison": [h, k], "flux_differences": flux_diff,
              "all_face_sheet_differences": face_diff, "all_cube_current_differences": current_diff})
    # Both crossing endpoints belong to one box and therefore share each face sheet.
    assert min(branches["crossing"][1].values()) > Fraction(2, 1000)
    emit({"different_index_same_full_coordinate_flux_and_current": [75, 300],
          "different_index_same_all_ten_cube_currents_at_crossing_endpoints": [3, 2]})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain the certificate checks.")
    main()
