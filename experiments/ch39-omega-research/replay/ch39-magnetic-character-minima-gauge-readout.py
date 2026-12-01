"""Certify the thirteen-tower gauge readout on two independent phase boxes."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import os

for variable in (
    "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
PINNED_COMMIT = "a66055c45cee76b8dbe739495aab5101c0750b02"
RAW_SOURCE = "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4"
CHORDS = (724, 804)
CENTER = tuple(Fraction(n, 10**13) for n in (3326776276600, 6823183639882))
REQUESTED = Fraction(1, 2**21)
ENLARGED = Fraction(1, 2**16)
CONTRACTED = (("-.414", "-.401"), ("28.16", "28.52"))
LIGHT_CEILING = 16


def phase_links(arcs, turns, charge, *, raw):
    doubled = {chord: acb(0, 4 * arb.pi() * x).exp()
               for chord, x in zip(CHORDS, turns, strict=True)}
    return [(geometric * doubled.get(chord, 1))**charge
            * (arcs.coefficients[chord][charge] if raw and chord in doubled else 1)
            for _, _, chord, geometric in arcs.edges]


def rational(value):
    return arb(value.numerator) / value.denominator


def certify_spectrum(raw, arcs, links_at, *, raw_model, center=None, half_width=Fraction(0)):
    bounds = raw["bounds"]
    heavy = raw["HEAVY_TEST"]
    assert LIGHT_CEILING < heavy < arcs.first_pole
    rows, records = [], []
    for charge in raw["CHARGES"]:
        center_links = links_at(charge)
        levels = arcs.certify_levels(center_links, arcs.float_levels(center_links))

        # For E <= LIGHT_CEILING, u/sin(u) increases with E. The derivative
        # of exp(4*pi*i*q*x) gives the phase Lipschitz bound in turns.
        slope = [arb(0) for _ in range(arcs.n)]
        for i, j, chord, geometric in arcs.edges:
            if center is None or chord not in CHORDS:
                continue
            u = (LIGHT_CEILING * arcs.weights[chord]).sqrt()
            assert 0 < u < arb.pi()
            coefficient = arcs.coefficients[chord][charge] if raw_model else 1
            edge = (u / u.sin()) * abs(geometric**charge) * coefficient * (4 * arb.pi() * abs(charge))
            slope[i] += edge
            slope[j] += edge
        lipschitz = max(value.upper() for value in slope)
        # Each ordered eigenvalue of the Schur pencil decreases with energy
        # at rate at least 1. A strictly larger energy pad absorbs all motion.
        motion = (lipschitz * rational(half_width)).upper()
        pad = (motion + arb("1e-11")).upper()
        assert pad > motion
        enclosing = [value + arb(0, pad) for value in levels]
        assert all(0 < value < LIGHT_CEILING for value in enclosing), (charge, bounds(enclosing))
        adjacent_gaps = [b.lower() - a.upper() for a, b in zip(enclosing, enclosing[1:])]

        if center is None:
            wide_links = center_links
        else:
            offset = (-rational(half_width)).union(rational(half_width))
            wide_links = phase_links(arcs, [x + offset for x in center], charge, raw=raw_model)
        endpoints = [arcs.count(arb(energy), wide_links) for energy in (0, heavy)]
        assert endpoints == [0, 9]
        logs = [value.log() / 2 - arb(32).log() for value in enclosing]
        rows.append(logs)
        records.append({
            "charge": charge,
            "negative_inertia_at_0_and_20000": endpoints,
            "center_rank_bracket_negative_inertias": [[rank, rank + 1] for rank in range(9)],
            "center_squared_levels_e12": bounds(levels),
            "pencil_phase_lipschitz_upper_e12": bounds([lipschitz])[0][1],
            "pencil_energy_decrease_lower": 1,
            "pencil_phase_motion_upper_e12": bounds([motion])[0][1],
            "energy_pad_margin_lower_e12": bounds([pad - motion])[0][0],
            "squared_level_lower_e12": min(lo for lo, _ in bounds(enclosing)),
            "squared_level_ceiling_margin_lower_e12": bounds([arb(LIGHT_CEILING) - enclosing[-1]])[0][0],
            "adjacent_band_gap_lowers_e12": [lo for lo, _ in bounds(adjacent_gaps)],
            "box_squared_levels_e12": bounds(enclosing),
            "box_log_masses_e12": bounds(logs),
        })
    return rows, records


def exclude(raw, gauge, refined, feedback, point, table, window):
    strength = arb(0).union(1)
    image, witness = feedback["parameter_image"](
        gauge, refined, point, table, None, None, window, strength,
    )
    gaps = {}
    for axis, current, mapped in zip(("w", "L"), window, image, strict=True):
        left = (current.lower() - mapped.upper()).lower()
        right = (mapped.lower() - current.upper()).lower()
        gap = max(left, right)
        assert gap > 0, (axis, witness)
        gaps[axis] = {"image_side": "left" if left > 0 else "right",
                      "gap_lower_e12": raw["bounds"]([gap])[0][0]}
        assert gaps[axis]["gap_lower_e12"] > 0
    return {"strength_interval": [0, 1], "axis_separation": gaps, **witness}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    source = ROOT / "ch39-raw-mirror-amplitude-gauge-meetings.py"
    assert sha256(source.read_bytes()).hexdigest() == RAW_SOURCE
    ctx.prec, ctx.threads = 160, 1
    raw = run_path(str(source))
    control = raw["load"]("uniform-square-three-meeting-energies")
    check = control["checked"]
    free = check("free-reference-chiral-gauge")
    refined = check("refined-340-gauge")
    feedback = check("light-yukawa-full-magnetic-rectangles")
    point = check("light-yukawa-magnetic-targets")
    gauge = check("one-doubled-replica-full-feedback")["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, check("flavour-symmetry-gap")["ckm"])
    model = free["same"]["load_model"]()
    native = gauge.charged["equal"]["native"]
    inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
    arcs = raw["ArcSpectrum"](model, inertia)

    heights = raw["load"]("squared-tower-five-representations")
    height, zero = heights["height_certificate"](35, check("four-high-magnetic-targets")["hardy_z"])
    assert (zero["cut_ticks"], zero["counts"], zero["hardy_z_signs"]) == (
        [1876945321, 1876945322], [34, 35], [-1, 1],
    )
    assert gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log() / 2 - arb(32).log())
    assert CONTRACTED == raw["LOCAL_LIMITS"]
    contracted = tuple(arb(lo).union(arb(hi)) for lo, hi in CONTRACTED)
    assert all(outer.contains_interior(inner)
               for outer, inner in zip(gauge.window, contracted, strict=True))

    bounds, emit = raw["bounds"], raw["emit"]
    emit({
        "stage": "inputs", "public_sources_commit": PINNED_COMMIT, "raw_source_sha256": RAW_SOURCE,
        "reference_index": 35, "height_guard_denominator": 2**24, "reference": zero,
        "reference_height_e12": bounds([height])[0], "target_copies": 12,
        "charge_order": raw["CHARGES"], "chord_order": CHORDS,
        "requested_half_width_turns": str(REQUESTED), "enlarged_half_width_turns": str(ENLARGED),
        "requested_box_gauge_distance_lower_turns": str(ENLARGED - REQUESTED),
        "contracted_wL_window": CONTRACTED,
        "original_wL_window": ("[-9/20,-2/5]", "[12*log(10),13*log(10)]"),
        "first_dirichlet_pole_e9": bounds([arcs.first_pole], 10**9)[0],
        "raw_coefficients_e12": {d: bounds(arcs.coefficients[d].values()) for d in CHORDS},
        "feedback_steps_per_segment": feedback["STEPS"],
    })

    for label, raw_model in (("raw", True), ("modulus_normalized", False)):
        reference, ref_proof = certify_spectrum(
            raw, arcs, lambda q: arcs.links(height, q, raw=raw_model), raw_model=raw_model,
        )
        emit({"stage": "reference", "model": label, "spectra": ref_proof})
        for sign in (1, -1):
            center = tuple(rational((sign * x) % 1) for x in CENTER)
            target, target_proof = certify_spectrum(
                raw, arcs, lambda q: phase_links(arcs, center, q, raw=raw_model),
                raw_model=raw_model, center=center, half_width=ENLARGED,
            )
            table, threshold_proof = raw["threshold_table"](gauge, reference, target)
            emit({
                "stage": "target", "model": label, "sign": sign,
                "center_turns_e13": [int((sign * x % 1) * 10**13) for x in CENTER],
                "half_width_turns": str(ENLARGED), "spectra": target_proof,
                "thresholds": threshold_proof,
            })
            for window_name, window in (("contracted", contracted), ("original", gauge.window)):
                certificate = exclude(raw, gauge, refined, feedback, point, table, window)
                emit({"stage": "gauge", "model": label, "sign": sign, "window": window_name,
                      "root_count": 0, **certificate})


if __name__ == "__main__":
    main()
