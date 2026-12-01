"""Replay the zero-36 finite Wilson index at two masses in one free-species window."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
REFERENCE = "ch39-single-species-zero36-index.py"
REFERENCE_SHA256 = "a0602df26b5d6990e6fa53cf6ad4d4b51a1887c45fe607fea0e307f1ef0a48c6"
LOW, HIGH = Fraction(1, 4), Fraction(13, 4)
WINDINGS = (1, 75, 344)
POWERS = (1, 2, 3)
PERIOD = 13
SCALE = 10**12


def in_single_flavor_window(mass):
    # Compare exactly with (25 - 5 sqrt(5))/4, even near the endpoint.
    difference = 25 - 4 * mass
    return mass > 0 and difference > 0 and difference**2 > 125


def certify_mass(reference, kernel, mass, sites, links, target, outward):
    emit = reference["emit"]
    lower_ticks = reference["lower_ticks"]
    g5, hops = kernel["spin_coefficients"]()
    roots = kernel["powers"](kernel["primitive13"](), PERIOD)
    green, free_gap = reference["green_kernel"](mass, sites, roots, g5, hops)
    inverse, error = kernel["inverse_certificate"](green)
    del green
    inertia_gap = kernel["prior"]["inertia_gap"]
    free_schur, free_schur_gap = inertia_gap(inverse)
    free_gap = arb(lower_ticks(free_gap)) / SCALE
    free_schur_ticks = lower_ticks(free_schur_gap - error)
    assert free_gap > 0 and free_schur_ticks > 0

    n_free = 2 * PERIOD**4
    emit({"kind": "free", "mass": str(mass), "fibers": PERIOD**4,
          "inertia_neg_zero_pos": [n_free, 0, n_free],
          "schur_inertia_neg_pos": free_schur,
          "gap_lower_e12": lower_ticks(free_gap),
          "schur_gap_lower_e12": free_schur_ticks,
          "inverse_error_upper_e18": reference["upper_ticks"](error, 10**18)})
    points = {}
    for h in WINDINGS:
        for k in POWERS:
            lifted = [h * k * turn for turn in target]
            turns = [turn - turn.floor().unique_fmpz() for turn in lifted]
            trial = reference["magnetic_schur"](inverse, hops, links, turns)
            schur, trial_gap = inertia_gap(trial)
            schur_gap = trial_gap - error
            assert schur_gap > 0, (mass, h, k, schur_gap)
            # Woodbury with ||V|| <= 20 and the certified free and Schur gaps.
            full_gap = 1 / (1 / free_gap + (20 + 400 / schur_gap) / free_gap**2)
            index = schur[0] - free_schur[0]
            row = {"kind": "point", "mass": str(mass), "h": h, "k": k,
                   "turns_e24": list(map(outward, turns)), "index": index,
                   "inertia_neg_zero_pos": [n_free + index, 0, n_free - index],
                   "schur_inertia_neg_pos": schur,
                   "schur_gap_lower_e12": lower_ticks(schur_gap),
                   "gap_lower_e12": lower_ticks(full_gap)}
            assert min(row["schur_gap_lower_e12"], row["gap_lower_e12"]) > 0
            points[h, k] = row
            emit(row)
    return points


def summarize(emit, lower, upper):
    def indices(points, h):
        return [points[h, k]["index"] for k in POWERS]

    interval_radius = Fraction(min(row["gap_lower_e12"] for row in upper.values()), 2 * SCALE)
    interval = (HIGH - interval_radius, HIGH + interval_radius)
    assert all(map(in_single_flavor_window, interval))
    flow = []
    for h in WINDINGS:
        for k in POWERS:
            # Index = negative inertia minus half-dimension. Orient flow downward.
            change = upper[h, k]["index"] - lower[h, k]["index"]
            flow.append({"h": h, "k": k, "net_downward": change,
                         "sign_changing_multiplicity_at_least": abs(change)})
    ratio_three_windings = [h for h in WINDINGS if indices(upper, h)[:2] == [3, 3]]
    five_indices = {}
    for h in WINDINGS:
        first, second, third = indices(upper, h)
        five_indices[h] = [3 * first, first + second, 3 * second, 3 * first, third]
    emit({"kind": "summary", "masses": list(map(str, (LOW, HIGH))),
          "free_momentum_degree_per_line": 1, "magnetic_powers": POWERS,
          "index_at_1_over_4": {h: indices(lower, h) for h in WINDINGS},
          "index_at_13_over_4": {h: indices(upper, h) for h in WINDINGS},
          "signed_spectral_flow": flow, "h_with_k1_and_k2_index_three": ratio_three_windings,
          "common_open_mass_interval": list(map(str, interval)),
          "five_representation_order": ["Q", "L", "u^c", "d^c", "e^c"],
          "five_representation_indices_at_13_over_4": five_indices})


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True,
                        help="existing project cache directory for the transient gauge witness")
    args = parser.parse_args()
    assert args.scratch.is_dir(), args.scratch
    assert LOW < HIGH and all(map(in_single_flavor_window, (LOW, HIGH)))

    path = ROOT / REFERENCE
    assert sha256(path.read_bytes()).hexdigest() == REFERENCE_SHA256, path
    reference = runpy.run_path(str(path))
    for name, expected in reference["SOURCES"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, name
    emit = reference["emit"]
    phase_replay = runpy.run_path(str(ROOT / "ch39-zero36-first-certified-box-winding.py"))
    ctx.prec, ctx.threads = 256, 1
    base, a, b = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    slopes = [(v - base) / (2 * arb.pi()) for v in (a, b)]
    target, target_record = phase_replay["counted_phase"](36, slopes)
    control, control_record = phase_replay["counted_phase"](35, slopes)
    emit({"kind": "inputs", "target": target_record, "reference": control_record,
          "guard_denominator": phase_replay["GUARD_SCALE"], "chord_squares": [244, 724, 804],
          "gauge_h": 1, "gauge_feedback": 1,
          "magnetic_h": WINDINGS, "magnetic_powers": POWERS,
          "sources_sha256": {REFERENCE: REFERENCE_SHA256, **reference["SOURCES"]}})
    gauge_replay = runpy.run_path(str(ROOT / "ch39-winding75-actual-density.py"))
    with TemporaryDirectory(prefix="ch39-single-flavor-window-", dir=args.scratch) as directory:
        gauge_replay["gauge_bounds"](ROOT, Path(directory), target, control)

    ctx.prec = 128
    cover = runpy.run_path(str(ROOT / "ch39-free-torus-magnetic-cover.py"))
    kernel = cover["load_magnetic"]()
    addresses, sites = kernel["closed"]["paths"]()
    edge_digest = cover["digest"](sorted([*x, j, p, q] for (x, j), (p, q) in addresses.items()))
    assert kernel["N"] == PERIOD and edge_digest == cover["EDGE_SHA"]
    assert (len(addresses), len(sites)) == (425, 259)
    offsets = {site: 4 * i for i, site in enumerate(sites)}
    links = []
    for (site, j), (p, q) in addresses.items():
        neighbor = kernel["shift"](site, kernel["STEPS"][j])
        links.append((offsets[site], offsets[neighbor], j, p, q))
    emit({"kind": "geometry", "period": PERIOD, "closed_fifth_link": True,
          "color": "identity", "edge_sha256": edge_digest, "edges": len(links),
          "sites": len(sites), "schur_dimension": 4 * len(sites)})

    args = reference, kernel
    geometry = sites, links, target, phase_replay["outward"]
    lower = certify_mass(*args, LOW, *geometry)
    upper = certify_mass(*args, HIGH, *geometry)
    summarize(emit, lower, upper)


if __name__ == "__main__":
    main()
