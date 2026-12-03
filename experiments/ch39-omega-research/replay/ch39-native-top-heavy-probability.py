"""Replay the original 19-site unit onsite top-Yukawa leakage bounds with Arb."""
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
PIN = "48c626c1936aeedaf0fb8e5e67ac56f4d18789ed"
DEPENDENCIES = {
    "ch39-native-local-top-overlap.py":
        "4df735861e49197403db04f0f6a52c785a52c5b61bbdafbfffd8541b00e57a07",
    "ch39-uniform-local-top-vertex.py":
        "c67281c44e0342664a2edba9236739529f69f9b7f6169cb6a9c683367a4afb56",
    "ch39-outer-actual-zero-exact-gauge.json":
        "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    "ch39-prime-two-top-uniqueness.json":
        "b3e597caaf1efcf614a11f17d8a8a9fa1f7d33f10c49478781375b80ebeb55f8",
}
SCALE = 10**14
GRID = 64
CHARGES = (1, -4)


def ticks(value):
    scaled = value * SCALE
    return [
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
    ]


def load_source(name):
    path = ROOT / name
    assert sha256(path.read_bytes()).hexdigest() == DEPENDENCIES[name]
    return run_path(str(path))


def minimum_leakage(amplitude, diagonal):
    assert 0 < diagonal < amplitude**2 < 1
    return (amplitude * (1 - diagonal).sqrt()
            - diagonal.sqrt() * (1 - amplitude**2).sqrt())**2


def probability_cap(diagonal, budget):
    if budget >= 1 - diagonal:
        return arb(1)
    assert 0 <= budget < 1 - diagonal
    return ((diagonal * (1 - budget)).sqrt()
            + ((1 - diagonal) * budget).sqrt())**2


def common_site_cap(left, right):
    assert left > arb(1)/2 and right > arb(1)/2
    return left * right + (1 - left) * (1 - right)


def bracket_monotone(function, target, low, high):
    assert function(low) < target < function(high)
    for _ in range(38):
        middle = (low + high) / 2
        value = function(middle)
        if value < target:
            low = middle
        elif value > target:
            high = middle
        else:
            raise ArithmeticError("Ambiguous bisection point")
    return low.union(high)


def matrix_projection(matrix, source, algorithm):
    spectrum, vectors = matrix.eig(right=True, algorithm=algorithm)
    order = sorted(range(len(spectrum)), key=lambda k: spectrum[k].real.mid())
    levels = [spectrum[k].real for k in order]
    assert all(value.imag.contains(0) for value in spectrum)
    assert all(a < b for a, b in zip(levels, levels[1:]))
    assert levels[2] < 9 < levels[3]
    basis = source["basis"]([
        source["normalize"]([vectors[i, k] for i in range(19)]) for k in order[:3]
    ])
    return basis * source["adjoint"](basis), levels


def mixing_state(projector, site, leakage):
    diagonal = projector[site, site].real
    light = [projector[j, site]/diagonal.sqrt() for j in range(19)]
    heavy = [(int(j == site) - projector[j, site])/(1 - diagonal).sqrt()
             for j in range(19)]
    state = [(1 - leakage).sqrt() * a + leakage.sqrt() * b
             for a, b in zip(light, heavy)]
    norm = sum(abs(v)**2 for v in state)
    light_image = projector * acb_mat([[v] for v in state])
    measured = sum(abs(v - light_image[j, 0])**2 for j, v in enumerate(state))
    assert norm.contains(1) and measured.overlaps(leakage)
    return state, light, heavy


def rayleigh(matrix, vector):
    v = acb_mat([[z] for z in vector])
    return (v.conjugate().transpose() * matrix * v)[0, 0].real


def named_zero(source, torus_source, height, target, algorithm):
    sites, edges = source["graph"](height)
    delta = (arb(23)/25) * arb(2)**-20/(height**2 + arb(1)/4 + 30 + arb(2)/15)
    assert 0 < delta < arb(3)/10**8
    prior_sites, rotation, _, _ = torus_source["graph"]()
    assert prior_sites == sites
    site = sites.index((1, 29, 5))
    orbit = sorted((site, rotation[site], rotation[rotation[site]]))
    matrices = [source["laplacian"](edges, charge, delta) for charge in CHARGES]
    projectors, levels = zip(*(matrix_projection(m, source, algorithm) for m in matrices))
    diagonals = [[p[i, i].real for i in range(19)] for p in projectors]
    maxima = [diag[site] for diag in diagonals]
    for diag, peak in zip(diagonals, maxima):
        assert all(0 < value < 1 for value in diag)
        assert all(diag[j].overlaps(peak) if j in orbit else diag[j] < peak
                   for j in range(19))
    left, right = maxima
    assert right < left
    lower, upper = target
    midpoint = (lower + upper) / 2
    gaps = [spectrum[3] - spectrum[2] for spectrum in levels]
    floors = [[minimum_leakage(goal, p) for goal in target] for p in maxima]

    def pair_probabilities(budget):
        return [probability_cap(p, budget) for p in maxima]

    def necessary(budget):
        return common_site_cap(*pair_probabilities(budget))

    def sufficient(budget):
        a, b = pair_probabilities(budget)
        return a * b

    def equal_budget_band(function, low, high):
        thresholds = [
            bracket_monotone(function, goal**2, arb(low)/100, arb(high)/100)
            for goal in target
        ]
        return ticks(thresholds[0].union(thresholds[1]))

    # The individual optima force the other fermion and Higgs onto the chosen site.
    vectors = []
    energy = []
    for projector, matrix, p in zip(projectors, matrices, maxima):
        t = minimum_leakage(midpoint, p)
        state, light, heavy = mixing_state(projector, site, t)
        assert abs(state[site]).overlaps(midpoint)
        vectors.append([[ticks(z.real), ticks(z.imag)] for z in state])
        energy.append(ticks(t * (rayleigh(matrix, heavy) - rayleigh(matrix, light))))
        assert (rayleigh(matrix, state) - rayleigh(matrix, light)).overlaps(
            t * (rayleigh(matrix, heavy) - rayleigh(matrix, light))
        )

    symmetric_amplitude = ((1 + (2*lower**2 - 1).sqrt()) / 2).sqrt()
    sum_floor = 2 * minimum_leakage(symmetric_amplitude, left)
    assert gaps[1] < gaps[0]
    pair_slices = []
    for percent in (17, 20, 25, 30, 35, 40, 50, 60):
        budget = arb(percent)/100
        a = probability_cap(left, budget)
        assert a > arb(1)/2
        required = (lower**2 + a - 1)/(2*a - 1)
        if required > 1:
            pair_slices.append([percent, None])
        else:
            assert arb(1)/2 < required < 1
            pair_slices.append([percent, ticks(minimum_leakage(required.sqrt(), right))[0]])

    return {
        "sites": sites,
        "all_diagonal_probability_ticks_by_charge": [list(map(ticks, d)) for d in diagonals],
        "max_diagonal_probability_ticks_by_charge": list(map(ticks, maxima)),
        "max_sites": [sites[j] for j in orbit],
        "lambda1_through_lambda4_ticks_by_charge": [list(map(ticks, s[:4])) for s in levels],
        "gap_ticks_by_charge": list(map(ticks, gaps)),
        "individual_minimum_probability_over_target_ticks_by_charge": [
            ticks(a.union(b)) for a, b in floors
        ],
        "other_leg_probability_at_individual_minimum_ticks_by_charge": [
            ticks(1 - right), ticks(1 - left)
        ],
        "individual_minimizer_at_target_midpoint_complex_ticks_by_charge": vectors,
        "minimum_spectral_penalty_lower_tick_by_charge": [
            ticks(gap * floor[0])[0] for gap, floor in zip(gaps, floors)
        ],
        "midpoint_individual_minimizer_spectral_penalty_ticks_by_charge": energy,
        "right_necessary_lower_tick_for_left_budget_percent": pair_slices,
        "common_budget_necessary_bound_crossing_ticks": equal_budget_band(necessary, 20, 40),
        "common_budget_reachable_with_higgs_at_site_ticks": equal_budget_band(sufficient, 20, 40),
        "joint_sum_probability_lower_tick": ticks(sum_floor)[0],
        "joint_sum_spectral_penalty_lower_tick": ticks(sum_floor * gaps[1])[0],
    }


def charge_clock_pencil(source, torus_source, charge, sites, edges):
    base = source["laplacian"](edges, charge, arb(0))
    links = {d: acb_mat(19, 19) for d in (724, 804)}
    clock_edges = {d: [] for d in links}
    for i, j in combinations(range(19), 2):
        chord = 2 * (source["R"] - source["dot"](sites[i], sites[j]))
        if chord in links:
            assert abs(base[i, j]).contains(1)
            links[chord][i, j] = base[i, j]
            base[i, j], base[j, i] = acb(0), acb(0)
            clock_edges[chord].append((i, j))
    for edges_of_clock in clock_edges.values():
        rows, cols = zip(*edges_of_clock)
        assert len(rows) == len(set(rows)) == 6 and set(rows).isdisjoint(cols)
        assert len(set(cols)) == 3 and all(cols.count(col) == 2 for col in cols)
    _, rotation, _, _ = torus_source["graph"]()
    for term in (base, *links.values()):
        assert all(term[i, j].overlaps(term[rotation[i], rotation[j]])
                   for i, j in product(range(19), repeat=2))
    return base, links.values()


def cover_torus(source, torus_source, target):
    ctx.prec = 192
    sites, edges = source["graph"](arb(0))
    assert all(a.abs_lower() > 0 for _, _, a, _ in edges)
    prior_sites, rotation, _, _ = torus_source["graph"]()
    assert prior_sites == sites
    bases = list(torus_source["character_bases"](rotation))
    assert [basis.ncols() for basis in bases] == [7, 6, 6]
    delta_max = arb(3)/10**8
    assert (arb(23)/25)*arb(2)**-20/(30+arb(1)/4+arb(2)/15) < delta_max
    radius = 4*arb(2).sqrt()*(arb.pi()/(2*GRID)).sin() + 6*delta_max
    roots = [acb(0, 2*arb.pi()*j/GRID).exp() for j in range(GRID)]
    results = []
    for charge in CHARGES:
        base, links = charge_clock_pencil(source, torus_source, charge, sites, edges)
        sectors = []
        for basis in bases:
            adjoint = source["adjoint"](basis)
            clocks = [torus_source["clock_terms"](adjoint * link * basis, roots) for link in links]
            sectors.append((basis, adjoint * base * basis, *clocks))

        torus_cap = center_cap = arb(0)
        band_gap = arb(9)
        for i, j in product(range(GRID), repeat=2):
            ground = [torus_source["ground"](fixed + a[i] + b[j], basis)
                      for basis, fixed, a, b in sectors]
            assert all(low + radius < 9 < high - radius for low, high, _ in ground)
            highest_light = max(low.upper() for low, _, _ in ground)
            lowest_heavy = min(high.lower() for _, high, _ in ground)
            band_gap = min(band_gap, (lowest_heavy - highest_light - 2*radius).lower())
            drift = max((radius/(high - low - radius)).upper() for low, high, _ in ground)
            diagonal = max(sum(values).upper() for values in zip(*(p for _, _, p in ground)))
            assert 0 < drift < 1 and diagonal < 1 - drift**2
            center_cap = max(center_cap, diagonal)
            torus_cap = max(torus_cap, probability_cap(diagonal, drift**2).upper())
        assert band_gap > 0 and torus_cap < target[0]**2
        results.append({
            "charge": charge,
            "cells_verified": GRID**2,
            "center_max_diagonal_probability_upper_tick": ticks(center_cap)[1],
            "uniform_diagonal_probability_upper_tick": ticks(torus_cap)[1],
            "minimum_individual_probability_lower_tick":
                ticks(minimum_leakage(target[0], torus_cap))[0],
            "uniform_gap_lower_tick": ticks(band_gap)[0],
        })

    cap = max(arb(row["uniform_diagonal_probability_upper_tick"])/SCALE for row in results)
    threshold = ((1 + (2*target[0]**2 - 1).sqrt())/2).sqrt()
    sum_floor = 2 * minimum_leakage(threshold, cap)
    return {
        "effective_phase_grid_per_circle": GRID,
        "delta_max": "0.00000003",
        "radius_upper_tick": ticks(radius)[1],
        "results_by_charge": results,
        "joint_sum_probability_lower_tick": ticks(sum_floor)[0],
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate assertions.")
    if sys.argv[1:] not in ([], ["--cross-check-named"]):
        raise SystemExit("Usage: python3 -B ch39-native-top-heavy-probability.py [--cross-check-named]")
    ctx.prec = 512
    source = load_source("ch39-native-local-top-overlap.py")
    torus = load_source("ch39-uniform-local-top-vertex.py")
    height, _, _, arithmetic = source["arithmetic"]()
    target = source["target_band"]()
    for name in DEPENDENCIES:
        assert sha256((ROOT / name).read_bytes()).hexdigest() == DEPENDENCIES[name]
    if sys.argv[1:]:
        reference = named_zero(source, torus, height, target, "rump")
        alternative = named_zero(source, torus, height, target, "vdhoeven_mourrain")
        assert reference["max_sites"] == alternative["max_sites"]
        paired_keys = (
            "max_diagonal_probability_ticks_by_charge",
            "gap_ticks_by_charge",
            "individual_minimum_probability_over_target_ticks_by_charge",
        )
        single_keys = (
            "common_budget_necessary_bound_crossing_ticks",
            "common_budget_reachable_with_higgs_at_site_ticks",
        )
        pairs = [pair for key in paired_keys
                 for pair in zip(reference[key], alternative[key])]
        pairs.extend((reference[key], alternative[key]) for key in single_keys)
        for (lo, hi), (other_lo, other_hi) in pairs:
            assert max(lo, other_lo) <= min(hi, other_hi)
            assert max(hi, other_hi) - min(lo, other_lo) < 1000
        print(json.dumps(alternative, indent=2))
        return
    output = {
        "source_commit": PIN,
        "source_sha256": DEPENDENCIES,
        "ordinal": source["ORDINAL"],
        "height_dyadics": arithmetic["height_dyadics"],
        "reference_top_interval": ["0.862106278470", "0.862106278474"],
        "cutoff": 9,
        "charge_order": CHARGES,
        "tick_denominator": SCALE,
        "named_zero": named_zero(source, torus, height, target, "rump"),
        "whole_phase_torus": cover_torus(source, torus, target),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
