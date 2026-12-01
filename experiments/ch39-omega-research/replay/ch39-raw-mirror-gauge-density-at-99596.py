"""Certify a dyadic original-clock rectangle for raw mirror gauge crossings."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "raw-mirror-amplitude-gauge-meetings": "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4",
    "uniform-square-gauge-native-magnetic": "3be16598d768c29fed97f591e68dbcba4c00dae2e76366ea58dbbea218ec3f39",
    "squared-tower-five-representations": "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397",
}
CHORDS = (724, 804)
DIVISOR = 2**24
TICKS = 10**12
TARGET, REFERENCE = 99596, 35
BOXES = {
    TARGET: [[4243904, 4243907], [12523108, 12523111]],
    REFERENCE: [[5666498, 5666501], [5521284, 5521287]],
}
ZERO_GUARDS = {
    TARGET: ([1252427438599, 1252427438600], [99595, 99596], [1, -1]),
    REFERENCE: ([1876945321, 1876945322], [34, 35], [-1, 1]),
}


def load(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return run_path(str(path))


def frequency_inputs(model, arb):
    # The three quadratic characters are distinct, and the three rational
    # traces are nonintegral. See the Galois-character argument in the note.
    numerators = [867-d//2 for d in (244, *CHORDS)]
    radicands = [867**2-a*a for a in numerators]
    products = [a*b for i, a in enumerate(radicands) for b in radicands[i+1:]]
    assert all(n > 0 and isqrt(n)**2 < n for n in (*radicands, *products))
    assert all(Fraction(2*a, 867).denominator > 1 for a in numerators)
    assert all((arb(a)/867).acos().overlaps(model["theta"](d))
               for d, a in zip((244, *CHORDS), numerators, strict=True))
    return {"phase_real_numerators_over_867": numerators,
            "imaginary_square_numerators_over_867_squared": radicands,
            "pairwise_radicand_product_isqrt": [isqrt(n) for n in products]}


def raw_spectrum(raw, arcs, height, distances, angle_box):
    arb, acb, bounds = (raw[k] for k in ("arb", "acb", "bounds"))
    thickness = {d: (13*arcs.weights[d]).sqrt() for d in CHORDS}
    assert all(0 < u < arb.pi() for u in thickness.values())
    angular_factors = {d: acb(0, 2*angle).exp()
                       for d, angle in zip(CHORDS, angle_box, strict=True)}
    thresholds, records = [], []
    for q in raw["CHARGES"]:
        center_links = arcs.links(height, q, raw=True)
        links = []
        row_sums = [arb(0) for _ in range(arcs.n)]
        for i, j, d, g in arcs.edges:
            if d in CHORDS:
                c = arcs.coefficients[d][q]
                links.append(c*(g*angular_factors[d])**q)
                u = thickness[d]
                motion = (u/u.sin())*abs(g**q)*c*2*abs(q)*distances[d]
                row_sums[i] += motion
                row_sums[j] += motion
            else:
                links.append(g**q)
        center = arcs.certify_levels(center_links, arcs.float_levels(center_links))
        assert all(0 < energy < 13 for energy in center)
        radius = max(value.upper() for value in row_sums)
        energies = [value+arb(0, radius) for value in center]
        assert all(0 < energy < 13 for energy in energies)
        assert all(a < b for a, b in zip(energies, energies[1:]))
        inertia = [arcs.count(arb(0), links), arcs.count(arb(raw["HEAVY_TEST"]), links)]
        assert inertia == [0, 9]
        log_mass = [energy.log()/2-arb(32).log() for energy in energies]
        thresholds.append(log_mass)
        records.append({"charge": q, "negative_inertia_at_0_and_20000": inertia,
                        "energy_motion_upper_e12": bounds([radius])[0][1],
                        "center_energies_e12": bounds(center),
                        "angle_box_energies_e12": bounds(energies),
                        "angle_box_log_mass_e12": bounds(log_mass)})
    return thresholds, records


def magnetic_box(square, reps, angles, distances):
    scanner = square["load"]("free-reference-candidate-magnetic-index")
    arb, ctx, bounds = (square[k] for k in ("arb", "ctx", "bounds"))
    with ctx.workprec(128):
        data = scanner["prepare"]()
        degrees = Counter()
        for i, j, _, p, q in data[3]:
            degrees[i] += abs(p)+abs(q)
            degrees[j] += abs(p)+abs(q)
        degree = max(degrees.values())
        assert degree == 18
        free_negative = reps["FREE_SCHUR_NEGATIVE"]
        half_dimension = reps["HALF_DIMENSION"]
        records = {}
        for h, expected in enumerate(reps["EXPECTED"][TARGET][:3], start=1):
            point = scanner["certify"](data, tuple(h*a for a in angles))
            assert point["status"] == "invertible" and point["I"] == expected
            assert point["negative"]-free_negative == expected == free_negative-point["positive"]
            motion = h*degree*max(distances.values())
            gap = arb(point["schur_ticks"])/TICKS-motion
            assert gap > 0
            full_gap = 1/(10+100*(20+400/gap))
            schur_ticks, full_ticks = [lo for lo, _ in bounds([gap, full_gap])]
            assert full_ticks > 0 and schur_ticks > 0
            records[h] = {
                "index": point["I"], "center_schur_inertia_negative_positive": [
                    point["negative"], point["positive"]],
                "center_schur_gap_lower_e12": point["schur_ticks"],
                "angle_box_schur_motion_upper_e12": bounds([motion])[0][1],
                "angle_box_schur_gap_lower_e12": schur_ticks,
                "angle_box_wilson_gap_lower_e12": full_ticks,
                "angle_box_wilson_inertia_zero_negative_positive": [
                    0, half_dimension+expected, half_dimension-expected],
            }
    return records


def replay():
    raw = load("raw-mirror-amplitude-gauge-meetings")
    square = load("uniform-square-gauge-native-magnetic")
    reps = load("squared-tower-five-representations")
    arb, ctx, bounds, emit = (raw[k] for k in ("arb", "ctx", "bounds", "emit"))
    ctx.prec, ctx.threads = 160, 1
    replica = reps["load"]("one-doubled-replica-full-feedback")
    free = reps["load"]("free-reference-chiral-gauge")
    refined = reps["load"]("refined-340-gauge")
    feedback = reps["load"]("light-yukawa-full-magnetic-rectangles")
    point = reps["load"]("light-yukawa-magnetic-targets")
    hardy_z = reps["load"]("four-high-magnetic-targets")["hardy_z"]
    gauge = replica["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, reps["load"]("flavour-symmetry-gap")["ckm"])
    model = free["same"]["load_model"]()
    assert tuple(gauge.charged["charges"]) == raw["CHARGES"] == reps["CHARGES"]
    assert gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())
    native = gauge.charged["equal"]["native"]
    inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
    arcs = raw["ArcSpectrum"](model, inertia)
    clocks, codes = square["load"]("complete-height-magnetic-box-census")["shell_clocks"]()
    emit({"stage": "sources", "source_sha256": SOURCES, "charge_order": raw["CHARGES"],
          "raw_coefficients_e12": {d: bounds(c.values()) for d, c in arcs.coefficients.items()},
          "first_dirichlet_pole_e9": bounds([arcs.first_pole], 10**9)[0],
          "frequency_inputs": frequency_inputs(model, arb), "clock_codes": codes})

    levels, original = {}, {}
    for number, ends in BOXES.items():
        height, zero = reps["height_certificate"](number, hardy_z)
        assert (zero["cut_ticks"], zero["counts"], zero["hardy_z_signs"]) == ZERO_GUARDS[number]
        _, angles, distances, box = square["clock_box"](height, model, clocks)
        assert box["ends"] == ends and box["denominator"] == DIVISOR
        angle_box = tuple(2*arb.pi()*(arb(a)/DIVISOR).union(arb(b)/DIVISOR) for a, b in ends)
        assert all(wide.contains_interior(center) for wide, center in zip(angle_box, angles, strict=True))
        original[number] = (angles, distances)
        levels[number], spectra = raw_spectrum(raw, arcs, height, distances, angle_box)
        emit({"stage": "raw_spectra", "index": number, "zero": zero, "box_turns": box,
              "center_to_box_radians_upper_e12": [bounds([distances[d]])[0][1] for d in CHORDS],
              "spectra": spectra})

    table, thresholds = raw["threshold_table"](gauge, levels[REFERENCE], levels[TARGET])
    strength = arb(0).union(1)
    continuation = raw["load"]("all-strength-gauge-root-continuation")

    def image_for(box, t):
        return feedback["parameter_image"](gauge, refined, point, table, None, None, box, t)

    outer, coverage = raw["constrain_roots"](gauge.window, image_for, strength, rounds=5)
    assert outer is not None
    outer, localization = raw["localize"](outer, image_for, strength)
    local = raw["local_certificate"](gauge, refined, point, continuation, table, image_for)
    endpoint, refinement = raw["constrain_roots"](outer, image_for, arb(1), rounds=4)
    assert endpoint is not None
    energy = 1000*endpoint[1].exp()
    emit({"stage": "raw_gauge", "angle_domain": "X times Y", "feedback_strength": [0, 1],
          "count_per_angle_pair_and_strength_in_original_window": 1,
          "thresholds": thresholds, "original_window_e12": bounds(gauge.window),
          "original_window": coverage, "localization": localization, "local_certificate": local,
          "t1_refinement": refinement, "t1_energy_GeV": bounds([energy], 1)[0],
          "t1_coupling": raw["coupling"](gauge, feedback, point, table, endpoint, arb(1))})
    emit({"stage": "native_magnetic", "angle_domain": "X",
          "lines": magnetic_box(square, reps, *original[TARGET])})

    areas = {n: Fraction((a[1]-a[0])*(b[1]-b[0]), DIVISOR**2) for n, (a, b) in BOXES.items()}
    emit({"stage": "density", "fixed_reference_index": REFERENCE,
          "target_Haar_and_numbered_density_lower": str(areas[TARGET]),
          "reference_box_Haar_measure": str(areas[REFERENCE]),
          "ordered_pair_Haar_and_cartesian_numbered_density_lower": str(areas[TARGET]*areas[REFERENCE])})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    replay()
