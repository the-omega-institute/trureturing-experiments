"""Certify equal local magnetic data on the two sides of the zero-36 crossing."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
from runpy import run_path
import sys

sys.dont_write_bytecode = True

from flint import arb, ctx


SOURCE_SHA = "22c47237eeba176d8f1f54cc6af7747a39394322079161df4597ba65f278a76f"
BRACKET = ("114.3204781910454568547174", "114.3204781910454568547175")
WINDING, HARMONIC = 75, 2
MASS = Fraction(139, 40)
SIZE = 13
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,) * 4,)
PAIRS = tuple(combinations(range(5), 2))
PHYSICAL_PAIRS = tuple(combinations(range(4), 2))
CUT_SCALE = 10**9


def ball(value):
    return arb(value.numerator) / value.denominator


def digest(rows):
    return sha256(json.dumps(rows, separators=(",", ":")).encode("ascii")).hexdigest()


def emit(kind, **fields):
    print(json.dumps({"kind": kind, **fields}, allow_nan=False, sort_keys=True), flush=True)


def lattice(magnetic, edge_digest):
    sites = list(product(range(SIZE), repeat=4))
    indices = {x: n for n, x in enumerate(sites)}
    shifts = [
        [indices[tuple((a + b) % SIZE for a, b in zip(x, direction, strict=True))]
         for x in sites]
        for direction in STEPS
    ]
    addresses, support = magnetic["closed"]["paths"]()
    assert magnetic["N"] == SIZE and tuple(map(tuple, magnetic["STEPS"])) == STEPS
    assert len(addresses) == 425 and len(support) == 259
    assert digest(sorted([*x, j, p, q] for (x, j), (p, q) in addresses.items())) == edge_digest
    links = [[tuple(map(int, addresses.get((x, j), (0, 0)))) for x in sites]
             for j in range(5)]
    return sites, shifts, links


def plaquette_labels(links, shifts):
    result = {}
    for i, j in PAIRS:
        faces = []
        for x, (xi, xj) in enumerate(zip(shifts[i], shifts[j], strict=True)):
            assert shifts[j][xi] == shifts[i][xj]
            a, b, c, d = links[i][x], links[j][xi], links[i][xj], links[j][x]
            faces.append((a[0] + b[0] - c[0] - d[0], a[1] + b[1] - c[1] - d[1]))
        result[i, j] = faces
    return result


def certify_branches(labels, speeds, heights):
    """Determine a branch at each endpoint and certify it on the closed interval."""
    branches = {}
    cut_ticks = CUT_SCALE // 2
    left, right = heights
    window = left.union(right)
    for p, q in sorted(labels):
        speed = p * speeds[0] + q * speeds[1]
        if p or q:
            assert abs(speed) > 0, (p, q)
        lifted = [height * speed for height in (left, right, window)]
        winding = (lifted[0] + arb(1) / 2).floor().unique_fmpz()
        assert winding is not None
        assert (lifted[1] + arb(1) / 2).floor().unique_fmpz() == winding
        margin = arb(1) / 2 - abs(lifted[2] - winding)
        ticks = int((CUT_SCALE * margin).lower().floor().unique_fmpz())
        assert ticks > 0 and arb(ticks) / CUT_SCALE <= margin
        # This also makes every nonconstant phase or holonomy injective in height.
        assert abs(speed * (right - left)) < 1
        cut_ticks = min(cut_ticks, ticks)
        branches[p, q] = int(winding)
    return branches, Fraction(cut_ticks, CUT_SCALE)


def principal_link_faces(raw_faces, link_integers, shifts):
    return {
        (i, j): [
            n - (link_integers[i][x] + link_integers[j][xi]
                 - link_integers[i][xj] - link_integers[j][x])
            for x, (n, xi, xj) in enumerate(zip(
                raw_faces[i, j], shifts[i], shifts[j], strict=True
            ))
        ]
        for i, j in PAIRS
    }


def delta(field, translation, x):
    return field[translation[x]] - field[x]


def currents(branch, shifts):
    result = []
    for mu in range(4):
        i, j, k = [direction for direction in range(4) if direction != mu]
        # The index x identifies the primal 3-cube pierced by the dual link.
        sign = (-1) ** (mu + 1)
        result.append([
            sign * (delta(branch[j, k], shifts[i], x)
                    - delta(branch[i, k], shifts[j], x)
                    + delta(branch[i, j], shifts[k], x))
            for x in range(SIZE**4)
        ])
    for x in range(SIZE**4):
        assert sum(delta(result[mu], shifts[mu], x) for mu in range(4)) == 0
    return result


def slice_fluxes(branch, sites):
    result = {}
    for i, j in PHYSICAL_PAIRS:
        a, b = [direction for direction in range(4) if direction not in (i, j)]
        flux = [0] * SIZE**2
        for x, n in zip(sites, branch[i, j], strict=True):
            flux[SIZE * x[a] + x[b]] -= n
        result[i, j] = flux
    return result


def five_step_histogram(links, shifts):
    visits = Counter()
    size = SIZE**4
    for order in permutations(range(5)):
        for origin in range(size):
            x, p, q = origin, 0, 0
            for j in order:
                a, b = links[j][x]
                p, q = p + a, q + b
                x = shifts[j][x]
            assert x == origin
            if order == (0, 1, 2, 3, 4):
                assert (p, q) == (0, 0)
            visits[p, q] += 1
    assert sum(visits.values()) == 120 * size and visits[0, 0] < 120 * size
    return visits


def certify_magnetic(magnetic, edge_digest, speeds, window):
    sites, shifts, links = lattice(magnetic, edge_digest)
    labels = plaquette_labels(links, shifts)
    heights = tuple(map(ball, window))
    link_labels = set().union(*links)
    link_branches, link_cut = certify_branches(link_labels, speeds, heights)
    face_branches, face_cut = certify_branches(set().union(*labels.values()), speeds, heights)
    raw = {pair: [face_branches[label] for label in faces] for pair, faces in labels.items()}
    link_integers = [[link_branches[label] for label in axis] for axis in links]
    faces = principal_link_faces(raw, link_integers, shifts)
    current = currents(faces, shifts)
    flux = slice_fluxes(faces, sites)
    assert current == currents(raw, shifts)
    assert flux == slice_fluxes(raw, sites)

    loops = five_step_histogram(links, shifts)
    _, loop_cut = certify_branches(loops, speeds, heights)
    emit("magnetic", height_window=[str(height) for height in window],
         sites=len(sites), plaquettes=len(PAIRS) * len(sites),
         current_cells=len(current) * len(sites), coordinate_slices=len(flux) * SIZE**2,
         direction_pairs=PAIRS, physical_pairs=PHYSICAL_PAIRS,
         plaquette_sha256=digest(list(faces.values())), current_sha256=digest(current),
         flux_sha256=digest(list(flux.values())),
         plaquette_histograms=[sorted(Counter(row).items()) for row in faces.values()],
         current_histograms=[sorted(Counter(row).items()) for row in current],
         nonzero_current_by_direction=[sum(value != 0 for value in row) for row in current],
         flux_histograms=[sorted(Counter(row).items()) for row in flux.values()],
         nonzero_slices=[[i, j, *divmod(n, SIZE), value]
                         for (i, j), row in flux.items() for n, value in enumerate(row) if value],
         varying_links=sum(label != (0, 0) for axis in links for label in axis),
         varying_plaquettes=sum(label != (0, 0) for row in labels.values() for label in row),
         five_step_loops=sum(loops.values()), varying_five_step_loops=sum(loops.values()) - loops[0, 0],
         link_cut_turns_lower=str(link_cut), plaquette_cut_turns_lower=str(face_cut),
         five_step_cut_turns_lower=str(loop_cut))

    # The off-diagonal block for this coordinate link is unique and has norm
    # equal to the link chord (the corresponding spin coefficient has norm 1).
    witness = next((x, j, label) for j in range(4) for x, label in zip(sites, links[j], strict=True)
                   if label == (1, 0))
    return witness


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Source directory of the fixed fcb5c88f ZIP")
    args = parser.parse_args()
    baseline = args.baseline.resolve()
    source = Path(__file__).with_name("ch39-zero36-simple-index-crossing.py")
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    crossing = run_path(str(source))
    assert crossing["BRACKET"] == BRACKET and crossing["K"] == HARMONIC
    ctx.prec, ctx.threads = crossing["PRECISION"], 1
    parent, slopes = crossing["load_inputs"](baseline)
    left, right = map(Fraction, BRACKET)
    window = parent["SUCCESS_END"], parent["FAIL_LEFT"]
    assert window[0] < left < right < window[1]
    width = right - left
    assert width == Fraction(1, 10**22)
    assert MASS == 5 - Fraction(61, 40)

    cover = run_path(str(baseline / "ch39-free-torus-magnetic-cover.py"))
    speeds = tuple(WINDING * HARMONIC * s for s in slopes)
    witness = certify_magnetic(cover["load_magnetic"](), cover["EDGE_SHA"], speeds, window)
    kernel = crossing["height_kernel"](parent, baseline, slopes)
    v, gap, derivative, _, inertia = crossing["fixed_projection"](parent, kernel)
    assert gap > arb("0.01244") and 1 < derivative < arb("1.30")
    assert crossing["NARROW_INVERSE_ERROR"] == 100 * parent["INVERSE_ERROR"]**3
    endpoint_values = [crossing["schur_at"](kernel, v, gap, height) for height in (left, right)]
    assert endpoint_values[0] < 0 < endpoint_values[1], endpoint_values
    index = [inertia[0] + 1 - 518, inertia[0] - 518]
    assert index == [3, 2] and inertia == (520, 515)
    distance_upper = 1172 * width
    assert HARMONIC * kernel.first < 1172
    chord = 2 * (arb.pi() * speeds[0] * ball(width)).sin()
    distance_lower = Fraction("6.18e-21")
    assert chord > ball(distance_lower)
    emit("crossing", height_endpoints=BRACKET, height_distance=str(width), mass=str(MASS),
         winding=WINDING, harmonic=HARMONIC, complement_inertia=inertia,
         schur_at_endpoints=[value.str(16) for value in endpoint_values],
         schur_derivative_open=["1", "1.30"], kernel_dimension=1, upward_spectral_flow=1,
         net_index=index, norm_distance_open=[str(distance_lower), str(distance_upper)],
         norm_lower_witness=witness, witness_link_chord=chord.str(16))


if __name__ == "__main__":
    main()
