"""Certify the free-gap mass choice and replay the fixed zero-36 coordinate index."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

from flint import acb, arb, ctx, fmpz_poly

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
PERIOD = 13
REFERENCE = "ch39-single-species-zero36-index.py"
REFERENCE_SHA256 = "a0602df26b5d6990e6fa53cf6ad4d4b51a1887c45fe607fea0e307f1ef0a48c6"
ENVELOPE = (
    (0, 0, 0, 0, 0),
    (0, 0, 0, 1, 12),
    (0, 0, 1, 1, 11),
    (0, 0, 0, 2, 11),
    (0, 1, 1, 1, 10),
    (1, 1, 1, 1, 9),
    (1, 1, 1, 2, 8),
    (1, 1, 2, 2, 7),
    (2, 2, 2, 2, 5),
)
ANCHOR = Fraction("1.4893436921451482")


def negative(q):
    return tuple(sorted(-j % PERIOD for j in q))


def orbit_size(q):
    permutations = factorial(5) // prod(factorial(q.count(j)) for j in set(q))
    return permutations if q == negative(q) else 2 * permutations


def affine_profiles():
    # In Z[z]/Phi_13, return the exact coefficients of 20*(D_q(m)-m^2).
    phi = fmpz_poly([1] * PERIOD)
    powers = [fmpz_poly([0] * j + [1]) for j in range(PERIOD)]
    even = [powers[j] + powers[-j] for j in range(PERIOD)]
    odd = [powers[j] - powers[-j] for j in range(PERIOD)]
    profiles = defaultdict(list)
    for q in combinations_with_replacement(range(PERIOD), 5):
        if sum(q) % PERIOD or q > negative(q):
            continue
        twice_w = 10 - sum(even[j] for j in q)
        odd_sum = sum(odd[j] for j in q)
        slope = (-20 * twice_w) % phi
        intercept = (5 * twice_w**2 - 5 * sum(odd[j]**2 for j in q) + odd_sum**2) % phi
        key = tuple(slope.coeffs()), tuple(intercept.coeffs())
        profiles[key].append(q)
    return profiles


def evaluate(coeffs, root):
    value = acb(0)
    for coeff in reversed(coeffs):
        value = value * root + coeff
    assert not value.imag > 0 and not value.imag < 0
    return value.real / 20


def interval_ticks(value, digits=24):
    scaled = value * 10**digits
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def certify_free(emit):
    groups = affine_profiles()
    by_momentum = {q: key for key, group in groups.items() for q in group}
    assert len(by_momentum) == 252
    assert sum(map(orbit_size, by_momentum)) == PERIOD**4
    root = acb(0, 2 * arb.pi() / PERIOD).exp()
    lines = {key: tuple(evaluate(coeffs, root) for coeffs in key) for key in groups}
    keys = [by_momentum[q] for q in ENVELOPE]
    window_end = (25 - 5 * arb(5).sqrt()) / 4

    cuts = [arb(0)]
    for left, right in zip(keys, keys[1:]):
        a, b = lines[left]
        c, d = lines[right]
        assert a > c
        cuts.append((d - b) / (a - c))
    cuts.append(window_end)
    assert all(x < y for x, y in zip(cuts, cuts[1:]))

    squares, separations = [], []
    for i, mass in enumerate(cuts):
        active = keys[max(0, i - 1):i + 1]
        a, b = lines[active[0]]
        at_cut = [((c - a) * mass + (d - b)).lower()
                  for key, (c, d) in lines.items() if key not in active]
        separation = min(at_cut)
        assert separation > 0, i
        separations.append(separation)
        squares.append(mass**2 + a * mass + b)

    # Every segment is strictly convex after m^2 is restored.
    winner = 5
    assert max(squares[i].upper() for i in range(len(cuts)) if i != winner) < squares[winner]
    mass, square = cuts[winner], squares[winner]
    active = [q for key in keys[winner - 1:winner + 1] for q in groups[key]]
    assert active == list(ENVELOPE[winner - 1:winner + 1])
    multiplicities = list(map(orbit_size, active))
    assert multiplicities == [40, 10]
    emit({
        "kind": "free_optimum", "period": PERIOD, "fibers": PERIOD**4,
        "permutation_sign_orbits": len(by_momentum), "distinct_affines": len(groups),
        "same_affine_orbit_group_sizes": {
            size: sum(len(group) == size for group in groups.values())
            for size in sorted({len(group) for group in groups.values()})
        },
        "mass_e24": interval_ticks(mass), "gap_squared_e24": interval_ticks(square),
        "gap_e24": interval_ticks(square.sqrt()), "active_representatives": active,
        "active_fiber_counts": multiplicities, "active_eigenvalues_per_sign": 2 * sum(multiplicities),
        "inactive_excess_squared_lower_e24": interval_ticks(separations[winner])[0],
    })
    for i, (cut, value) in enumerate(zip(cuts, squares, strict=True)):
        representatives = [q for key in keys[max(0, i - 1):i + 1] for q in groups[key]]
        emit({"kind": "free_cut", "mass_e24": interval_ticks(cut),
              "gap_squared_e24": interval_ticks(value), "active_representatives": representatives})
    return mass


def certify_coordinate(reference, mass, scratch):
    emit = reference["emit"]
    anchor = arb(ANCHOR.numerator) / ANCHOR.denominator
    perturbation = abs(mass - anchor)
    assert perturbation < arb(1) / 10**15
    perturbation_ticks = interval_ticks(perturbation)[1]
    emit({"kind": "mass_transfer", "anchor": str(ANCHOR),
          "mass_displacement_upper_e24": perturbation_ticks})

    phase_path = ROOT / "ch39-zero36-first-certified-box-winding.py"
    phase_replay = runpy.run_path(str(phase_path))
    base, a, b = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    slopes = [(v - base) / (2 * arb.pi()) for v in (a, b)]
    target, target_record = phase_replay["counted_phase"](36, slopes)
    control, control_record = phase_replay["counted_phase"](35, slopes)
    emit({"kind": "inputs", "target": target_record, "reference": control_record,
          "source_sha256": {REFERENCE: REFERENCE_SHA256, **reference["SOURCES"]}})
    gauge = runpy.run_path(str(ROOT / "ch39-winding75-actual-density.py"))
    with TemporaryDirectory(prefix="ch39-free-gap-selected-", dir=scratch) as directory:
        gauge["gauge_bounds"](ROOT, Path(directory), target, control)

    ctx.prec = 128
    cover = runpy.run_path(str(ROOT / "ch39-free-torus-magnetic-cover.py"))
    magnetic = cover["load_magnetic"]()
    addresses, sites = magnetic["closed"]["paths"]()
    digest = cover["digest"](sorted([*x, j, p, q] for (x, j), (p, q) in addresses.items()))
    assert magnetic["N"] == PERIOD and digest == cover["EDGE_SHA"]
    assert (len(addresses), len(sites)) == (425, 259)
    offset = {site: 4 * i for i, site in enumerate(sites)}
    links = [(offset[x], offset[magnetic["shift"](x, magnetic["STEPS"][j])], j, p, q)
             for (x, j), (p, q) in addresses.items()]
    g5, hops = magnetic["spin_coefficients"]()
    roots = magnetic["powers"](magnetic["primitive13"](), PERIOD)
    green, free_gap = reference["green_kernel"](ANCHOR, sites, roots, g5, hops)
    inverse, error = magnetic["inverse_certificate"](green)
    del green
    inertia_gap = magnetic["prior"]["inertia_gap"]
    free_inertia, trial_gap = inertia_gap(inverse)
    free_schur_gap = trial_gap - error
    assert free_schur_gap > 0
    lower_ticks, upper_ticks = reference["lower_ticks"], reference["upper_ticks"]
    emit({"kind": "coordinate_geometry", "period": PERIOD, "edge_sha256": digest,
          "edges": len(links), "sites": len(sites), "schur_dimension": 4 * len(sites),
          "anchor_free_schur_inertia": free_inertia,
          "anchor_free_schur_gap_lower_e12": lower_ticks(free_schur_gap),
          "inverse_error_upper_e18": upper_ticks(error, 10**18)})

    free_bound = arb(lower_ticks(free_gap)) / 10**12
    assert free_bound > 0
    half_dimension = 2 * PERIOD**4
    indices = {}
    for h in (1, 75, 344):
        indices[h] = []
        for k in range(1, 5):
            lifted = [h * k * turn for turn in target]
            turns = [x - x.floor().unique_fmpz() for x in lifted]
            matrix = reference["magnetic_schur"](inverse, hops, links, turns)
            inertia, trial_gap = inertia_gap(matrix)
            schur_gap = trial_gap - error
            assert schur_gap > 0, (h, k, schur_gap)
            anchor_gap = 1 / (1 / free_bound + (20 + 400 / schur_gap) / free_bound**2)
            selected_gap = anchor_gap - arb(perturbation_ticks) / 10**24
            gap_ticks = lower_ticks(selected_gap)
            assert gap_ticks > 0, (h, k)
            index = inertia[0] - free_inertia[0]
            indices[h].append(index)
            emit({"kind": "coordinate_point", "h": h, "k": k, "index": index,
                  "turns_e24": list(map(phase_replay["outward"], turns)),
                  "anchor_schur_inertia": inertia, "anchor_schur_gap_lower_e12": lower_ticks(schur_gap),
                  "selected_full_inertia_neg_zero_pos": [half_dimension + index, 0, half_dimension - index],
                  "selected_wilson_gap_lower_e12": gap_ticks})
    emit({"kind": "summary", "free_momentum_degree_per_line": 1, "indices": indices})


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--free-only", action="store_true", help="verify the free mass rule alone")
    parser.add_argument("--scratch", type=Path, help="existing directory for the transient gauge witness")
    args = parser.parse_args()
    if not args.free_only and (args.scratch is None or not args.scratch.is_dir()):
        parser.error("the coordinate replay requires an existing --scratch directory")
    path = ROOT / REFERENCE
    assert sha256(path.read_bytes()).hexdigest() == REFERENCE_SHA256, path
    reference = runpy.run_path(str(path))
    ctx.prec, ctx.threads = 256, 1
    mass = certify_free(reference["emit"])
    if not args.free_only:
        for name, digest in reference["SOURCES"].items():
            assert sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
        certify_coordinate(reference, mass, args.scratch)


if __name__ == "__main__":
    main()
