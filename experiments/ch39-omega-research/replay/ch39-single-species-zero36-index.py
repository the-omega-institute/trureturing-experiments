"""Certify the same zero-36 magnetic links at Wilson masses 139/40 and 1/4."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import acb, acb_mat, arb, ctx


ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-free-torus-magnetic-cover.py": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-zero36-first-certified-box-winding.py": "568aed3d356558f727a1d7f93e6b60077c4771246d78e76aee49cec93930d3e8",
    "ch39-winding75-actual-density.py": "cb3e239ec35b8a6243c73c70b257c05d9f0b59b108a1cbfae8f79f3b5885381d",
    "ch39-all-strength-gauge-root-neighborhood.py": "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
    "ch39-all-strength-gauge-root-continuation.py": "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
}
WINDINGS = (75, 344, 1)
SCALE = 10**12


def emit(row):
    print(json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def lower_ticks(x, scale=SCALE):
    return int((scale * x).lower().floor().unique_fmpz())


def upper_ticks(x, scale=SCALE):
    return int((scale * x).upper().ceil().unique_fmpz())


def green_kernel(mass, sites, roots, g5, hops):
    # H_0(p) = scalar*g5 + sum_j sin(p_j)*i*(A_j - A_j^*).
    period = len(roots)
    momenta = range(period)
    diagonal = arb(5) - arb(mass.numerator) / mass.denominator
    spin = [g5] + [(hop - hop.conjugate().transpose()) * acb(0, 1) for hop in hops]
    entries, squares = [], []
    for k in product(momenta, repeat=4):
        phases = [roots[j % period] for j in (*k, -sum(k))]
        scalar = diagonal - sum(z.real for z in phases)
        sines = [z.imag for z in phases]
        square = scalar * scalar + sum(s * s for s in sines) - sum(sines)**2 / 5
        assert square > 0, (mass, k, square)
        squares.append(square.lower())
        entries.extend(u / square for u in (scalar, *sines))
    # Transform the six scalar coefficient arrays along each axis.
    transform = acb_mat([[roots[i * j % period] / period for j in momenta]
                        for i in momenta])
    for _ in range(4):
        data = transform * acb_mat(period, period**3 * 6, entries)
        entries = [data[a, 6 * ((b * period + c) * period + d) + f]
                   for b, c, d, a in product(momenta, repeat=4) for f in range(6)]

    size = 4 * len(sites)
    green = acb_mat(size, size)
    blocks = {}
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            delta = tuple((a - b) % period for a, b in zip(x, y, strict=True))
            if delta not in blocks:
                a, b, c, d = delta
                index = 6 * (((a * period + b) * period + c) * period + d)
                blocks[delta] = sum((matrix * entries[index + f]
                                     for f, matrix in enumerate(spin)), acb_mat(4, 4))
            block = blocks[delta]
            for a, b in product(range(4), repeat=2):
                green[4 * i + a, 4 * j + b] = block[a, b]
    return green, min(squares).sqrt()


def magnetic_schur(base, hops, links, turns):
    angles = [2 * arb.pi() * turn for turn in turns]
    matrix = base * 1
    blocks = {}
    for i, j, direction, p, q in links:
        key = direction, p, q
        if key not in blocks:
            phase = acb(0, p * angles[0] + q * angles[1]).exp()
            blocks[key] = hops[direction] * (phase - 1)
        block = blocks[key]
        for a, b in product(range(4), repeat=2):
            matrix[i + a, j + b] += block[a, b]
            matrix[j + b, i + a] += block[a, b].conjugate()
    return matrix


def certify_mass(magnetic, mass, sites, links, target, phase_replay):
    g5, hops = magnetic["spin_coefficients"]()
    roots = magnetic["powers"](magnetic["primitive13"](), 13)
    green, free_gap = green_kernel(mass, sites, roots, g5, hops)
    # Use the residual routine on this mass's G, with its own X and error.
    base, error = magnetic["inverse_certificate"](green)
    del green
    inertia_gap = magnetic["prior"]["inertia_gap"]
    free_inertia, gap_x = inertia_gap(base)
    assert gap_x > error
    free_gap = arb(lower_ticks(free_gap)) / SCALE
    assert free_gap > 0
    emit({"kind": "free", "mass": str(mass), "fourier_fibers": 13**4,
          "full_inertia": [2 * 13**4] * 2, "schur_inertia": free_inertia,
          "wilson_gap_lower_e12": lower_ticks(free_gap),
          "schur_gap_lower_e12": lower_ticks(gap_x - error),
          "inverse_error_upper_e18": upper_ticks(error, 10**18)})

    indices = {}
    for h in WINDINGS:
        indices[h] = []
        for k in range(1, 5):
            lifted = [h * k * turn for turn in target]
            turns = [x - x.floor().unique_fmpz() for x in lifted]
            matrix = magnetic_schur(base, hops, links, turns)
            inertia, gap_x = inertia_gap(matrix)
            schur_gap = gap_x - error
            assert schur_gap > 0, (mass, h, k, schur_gap)
            # Woodbury, using ||V|| <= 20 and the freshly certified free gap.
            full_gap = 1 / (1 / free_gap + (20 + 400 / schur_gap) / free_gap**2)
            index = inertia[0] - free_inertia[0]
            gaps = lower_ticks(schur_gap), lower_ticks(full_gap)
            assert min(gaps) > 0
            indices[h].append(index)
            emit({"kind": "point", "mass": str(mass), "h": h, "k": k, "index": index,
                  "turns_e24": list(map(phase_replay["outward"], turns)),
                  "schur_inertia": inertia,
                  "full_inertia": [2 * 13**4 + index, 2 * 13**4 - index],
                  "schur_gap_lower_e12": gaps[0], "wilson_gap_lower_e12": gaps[1]})
    return indices


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, help="parent for transient gauge replay input")
    args = parser.parse_args()
    for name, expected in SOURCES.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, name

    phase_replay = runpy.run_path(str(ROOT / "ch39-zero36-first-certified-box-winding.py"))
    ctx.prec, ctx.threads = 256, 1
    base, a, b = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    slopes = [(v - base) / (2 * arb.pi()) for v in (a, b)]
    target, target_record = phase_replay["counted_phase"](36, slopes)
    reference, reference_record = phase_replay["counted_phase"](35, slopes)
    emit({"kind": "inputs", "target": target_record, "reference": reference_record,
          "guard_denominator": phase_replay["GUARD_SCALE"], "sources_sha256": SOURCES})
    gauge_replay = runpy.run_path(str(ROOT / "ch39-winding75-actual-density.py"))
    with TemporaryDirectory(prefix="ch39-single-species-", dir=args.scratch) as directory:
        gauge_replay["gauge_bounds"](ROOT, Path(directory), target, reference)

    ctx.prec = 128
    cover = runpy.run_path(str(ROOT / "ch39-free-torus-magnetic-cover.py"))
    magnetic = cover["load_magnetic"]()
    addresses, sites = magnetic["closed"]["paths"]()
    edge_digest = cover["digest"](sorted([*x, j, p, q] for (x, j), (p, q) in addresses.items()))
    assert magnetic["N"] == 13 and edge_digest == cover["EDGE_SHA"]
    assert (len(addresses), len(sites)) == (425, 259)
    offset = {site: 4 * i for i, site in enumerate(sites)}
    links = [(offset[x], offset[magnetic["shift"](x, magnetic["STEPS"][j])], j, p, q)
             for (x, j), (p, q) in addresses.items()]
    emit({"kind": "geometry", "period": 13, "closed_fifth_link": True, "color": "identity",
          "edge_sha256": edge_digest, "edges": len(links), "sites": len(sites),
          "schur_dimension": 4 * len(sites)})
    results = {}
    for mass in (Fraction(139, 40), Fraction(1, 4)):
        results[str(mass)] = certify_mass(magnetic, mass, sites, links, target, phase_replay)
    assert results["139/40"][75] == [3, 3, 0, 1]
    assert results["139/40"][344] == [3, 3, 0, 0]
    emit({"kind": "summary", "indices": results})


if __name__ == "__main__":
    main()
