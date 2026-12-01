"""Certify the uniform square of the gauge clocks with the native Wilson kernel."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
INDEX = 99596
REFERENCE = 35
CLOCK_CHORDS = (724, 804)
DENOMINATOR = 2**24
TICKS = 10**12
CHARGES = (1, -4, 6, 2, -3)
SOURCES = {
    "all-strength-gauge-root-continuation": "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
    "complete-height-magnetic-box-census": "fed56d1e9fa5340e0cd680fff4939d8827736d1abf91797c07ad994009a1c0f9",
    "four-high-magnetic-targets": "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "free-reference-candidate-magnetic-index": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
    "flavour-symmetry-gap": "bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990",
    "free-reference-chiral-gauge": "8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "light-yukawa-magnetic-targets": "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc",
    "refined-340-gauge": "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc",
}


def load(name):
    filename = ROOT / f"ch39-{name}.py"
    assert sha256(filename.read_bytes()).hexdigest() == SOURCES[name], filename.name
    return run_path(str(filename))


def bounds(values):
    return [[int((value*TICKS).lower().floor().unique_fmpz()),
             int((value*TICKS).upper().ceil().unique_fmpz())] for value in values]


def reference_height(hardy_z):
    zero = acb.zeta_zero(REFERENCE)
    assert zero.real == arb(1)/2
    height = zero.imag
    tick = int((height*DENOMINATOR).floor().unique_fmpz())
    left, right = arb(tick)/DENOMINATOR, arb(tick+1)/DENOMINATOR
    assert left < height < right
    counts = [int(h.zeta_nzeros().unique_fmpz()) for h in (left, right)]
    assert counts == [REFERENCE-1, REFERENCE]
    signs = [hardy_z(h) for h in (left, right)]
    assert signs[0]*signs[1] < 0
    return height, {"index": REFERENCE, "guard_ticks_over_2_to_24": [tick, tick+1],
                    "counts": counts, "hardy_z": [z.str(18, more=True) for z in signs]}


def clock_box(height, model, clocks):
    phases = model["phases"](height)
    assert set(phases) == set(CLOCK_CHORDS)
    rectangle, distances, angles = [], {}, []
    for chord, slope in zip(CLOCK_CHORDS, clocks, strict=True):
        lifted = height*slope
        turn = lifted-lifted.floor().unique_fmpz()
        cell = int((turn*DENOMINATOR).floor().unique_fmpz())
        a, b = cell-1, cell+2
        lo, hi = arb(a)/DENOMINATOR, arb(b)/DENOMINATOR
        assert 0 < lo < turn < hi < 1
        angle = 2*arb.pi()*turn
        assert acb(0, angle).exp().overlaps(phases[chord])
        rectangle.append([a, b])
        angles.append(angle)
        distances[chord] = 2*arb.pi()*max((turn-lo).upper(), (hi-turn).upper())
    return phases, angles, distances, {
        "ends": rectangle, "denominator": DENOMINATOR, "center_angles_e12": bounds(angles),
    }


def gauge_spectrum(gauge, model, phases, distances):
    squared = {d: z**2 for d, z in phases.items()}
    thresholds, motion_bounds = [], []
    for q in CHARGES:
        # g_e remains on the original edge. Only the two holonomy factors are squared.
        levels = gauge.charged["arc"]["light_levels"](
            model, squared, charge=q, scan=(0, 16), heavy_bound=arb(20000),
            radius_text="1e-12")
        rows = [arb(0) for _ in model["sites"]]
        for i, j, chord, geometric_phase in model["edges"]:
            if chord in distances:
                u = (13*model["rho"]*model["theta"](chord)).sqrt()
                assert 0 < u < arb.pi()
                motion = u/u.sin()*abs(geometric_phase**q)*2*abs(q)*distances[chord]
                rows[i] += motion
                rows[j] += motion
        radius = max(row.upper() for row in rows)
        enclosed = [v+arb(0, radius) for v in levels]
        assert len(enclosed) == 9 and all(0 < v < 13 for v in enclosed)
        thresholds.append([v.log()/2-arb(32).log() for v in enclosed])
        motion_bounds.append(bounds([radius])[0][1])
    return thresholds, motion_bounds


def verify_charge_change(model, phase_pairs):
    # In tr(M_q(0;x)^3), the diagonal and two-site terms cancel in the difference.
    edges = {(i, j): (d, g) for i, j, d, g in model["edges"]}
    coefficients = {q: defaultdict(acb) for q in CHARGES}
    for i, j, k in combinations(range(len(model["sites"])), 3):
        cycle = ((i, j), (j, k), (i, k))
        if not all(edge in edges for edge in cycle):
            continue
        (d, g), (e, h), (f, v) = (edges[edge] for edge in cycle)
        frequency = tuple(int(d == c)+int(e == c)-int(f == c) for c in CLOCK_CHORDS)
        geometric = g*h*v.conjugate()
        for q, coeff in coefficients.items():
            coeff[frequency] -= 3*geometric**q
            coeff[tuple(-n for n in frequency)] -= 3*geometric.conjugate()**q

    result = {}
    for index, phases in phase_pairs.items():
        deltas = []
        for q, coeff in coefficients.items():
            assert not coeff[1, 0].real.contains(0)
            # All frequencies in the squared family are even in both coordinates.
            delta = acb(0)
            for (a, b), value in coeff.items():
                native = phases[724]**(q*a)*phases[804]**(q*b)
                delta += value*(native**2-native)
            assert delta.imag.contains(0) and not delta.real.contains(0), (index, q, delta)
            deltas.append(delta.real)
        result[index] = bounds(deltas)
    return result


def magnetic_index(angles, distances):
    scanner = load("free-reference-candidate-magnetic-index")
    with ctx.workprec(128):
        data = scanner["prepare"]()
        proof = scanner["certify"](data, angles)
        assert proof["status"] == "invertible" and proof["I"] == 3
        assert [proof["negative"], proof["positive"]] == [521, 515]
        degree = Counter()
        for i, j, _, p, q in data[3]:
            degree[i] += abs(p)+abs(q)
            degree[j] += abs(p)+abs(q)
        assert max(degree.values()) == 18
        variation = max(degree.values())*max(distances.values())
        schur_lower = arb(proof["schur_ticks"])/TICKS-variation
        assert schur_lower > 0
        # Use the public full-kernel Woodbury bound with the remaining Schur gap.
        gap = 1/(10+100*(20+400/schur_lower))
        floored = bounds([gap])[0][0]
        assert floored > 0 and gap > arb(floored)/TICKS
    return {**proof, "angle_box_schur_motion_upper_e12": bounds([variation])[0][1],
            "angle_box_schur_lower_e12": bounds([schur_lower])[0][0],
            "angle_box_wilson_lower_e12": floored}


def certify_gauge(gauge, refined, feedback, light, continuation, target, reference):
    strength = arb(0).union(1)
    limits = [(arb("-.436"), arb("-.430")), (arb("28.58"), arb("28.77"))]
    local = tuple(lo.union(hi) for lo, hi in limits)
    assert -arb(9)/20 < local[0] < -arb(2)/5
    assert 12*gauge.log10 < local[1] < 13*gauge.log10

    image, witness = feedback["parameter_image"](
        gauge, refined, light, target, reference, None, local, strength)
    margins = [[bounds([v.lower()-lo.upper()])[0][0],
                bounds([hi.lower()-v.upper()])[0][0]]
               for (lo, hi), v in zip(limits, image, strict=True)]
    assert min(min(pair) for pair in margins) > 0, witness

    jac = gauge.enclosure(target, reference, *local, 64)
    inverse = refined["preconditioner"](jac)
    assert inverse is not None
    rows = [tuple(refined["dot"](row, col) for col in zip(*gauge.rows, strict=True))
            for row in inverse]
    profile = continuation["make_profile"](gauge, light, target, reference, *local)
    full_jac, strength_slopes = zip(*(continuation["adjoint_row"](gauge, row, local[0], profile)
                                      for row in rows), strict=True)
    a, b = full_jac[0]
    c, d = full_jac[1]
    weight = 16
    contraction = max((abs(1-a)+weight*abs(b)).upper(),
                      (abs(1-d)+abs(c)/weight).upper())
    assert contraction < 1
    determinant = a*d-b*c
    assert determinant > 0
    u, v = strength_slopes
    secants = ((b*v-d*u)/determinant, (c*u-a*v)/determinant)
    assert secants[0] > 0 and secants[1] < 0

    # At a root the preconditioned map fixes the point. Intersection and
    # closed bisection preserve every possible root for the same t interval.
    widths = tuple(hi-lo for lo, hi in limits)
    pending = [(gauge.window, 0)]
    visited = excluded = retained = 0
    while pending:
        box, depth = pending.pop()
        visited += 1
        if all(lo < value < hi for (lo, hi), value in zip(limits, box, strict=True)):
            retained += 1
            continue
        candidate, _ = feedback["parameter_image"](
            gauge, refined, light, target, reference, None, box, strength)
        if any(not a.overlaps(b) for a, b in zip(box, candidate, strict=True)):
            excluded += 1
            continue
        narrowed = tuple(a.intersection(b) for a, b in zip(box, candidate, strict=True))
        if all(lo < value < hi for (lo, hi), value in zip(limits, narrowed, strict=True)):
            retained += 1
            continue
        if depth >= 14:
            raise ArithmeticError(f"Unresolved outer parameter box: {bounds(narrowed)}")
        axis = max(range(2), key=lambda i: narrowed[i].rad()/widths[i])
        value = narrowed[axis]
        for side in (value.lower().union(value.mid()), value.mid().union(value.upper())):
            child = list(narrowed)
            child[axis] = side
            pending.append((tuple(child), depth+1))

    assert retained > 0 and visited == 2*(excluded+retained)-1

    endpoint = local
    for _ in range(4):
        mapped, endpoint_record = feedback["parameter_image"](
            gauge, refined, light, target, reference, None, endpoint, arb(1))
        endpoint = tuple(a.intersection(b) for a, b in zip(endpoint, mapped, strict=True))
    scale = 1000*endpoint[1].exp()
    return {"strength": [0, 1], "strict_inward_margins_e12": margins,
            "witness": witness, "original_window_root_count_each_t": 1,
            "original_window_localization": {"visited": visited, "excluded": excluded,
                                             "retained_strictly_inside_local_box": retained},
            "preconditioned_jacobian_e12": [bounds(row) for row in full_jac],
            "strength_slopes_e12": bounds(strength_slopes),
            "strength_secants_e12": bounds(secants), "L_weight_over_w_weight": weight,
            "contraction_upper_e12": bounds([contraction])[0][1],
            "t1_record": endpoint_record, "t1_root_box_e12": bounds(endpoint),
            "t1_scale_GeV": [int(scale.lower().floor().unique_fmpz()),
                              int(scale.upper().ceil().unique_fmpz())]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 192, 1
    high = load("four-high-magnetic-targets")
    refined, free = load("refined-340-gauge"), load("free-reference-chiral-gauge")
    feedback = load("light-yukawa-full-magnetic-rectangles")
    continuation = load("all-strength-gauge-root-continuation")
    light = load("light-yukawa-magnetic-targets")
    model = free["same"]["load_model"]()
    gauge = refined["GaugeFlow"](free)
    feedback["check_inputs"](gauge, light, load("flavour-symmetry-gap")["ckm"])
    clocks, _ = load("complete-height-magnetic-box-census")["shell_clocks"]()
    height, target_zero = high["certify_height"](INDEX, model["theta"])
    reference, reference_zero = reference_height(high["hardy_z"])
    x, x_angles, x_dist, x_box = clock_box(height, model, clocks)
    y, _, y_dist, y_box = clock_box(reference, model, clocks)
    trace_deltas = verify_charge_change(model, {INDEX: x, REFERENCE: y})
    for index, phases in ((INDEX, x), (REFERENCE, y)):
        original = model["matrix"](0, phases)
        square = model["matrix"](0, {d: z**2 for d, z in phases.items()})
        difference = (square*square*square).trace() - (original*original*original).trace()
        lo, hi = trace_deltas[index][0]
        assert difference.imag.contains(0)
        assert arb(lo)/TICKS < difference.real < arb(hi)/TICKS
    target, x_box["gauge_energy_motion_upper_e12"] = gauge_spectrum(
        gauge, model, x, x_dist)
    ref, y_box["gauge_energy_motion_upper_e12"] = gauge_spectrum(
        gauge, model, y, y_dist)
    assert tuple(gauge.charged["charges"]) == CHARGES
    gauge_proof = certify_gauge(gauge, refined, feedback, light, continuation, target, ref)
    magnetic_proof = magnetic_index(x_angles, x_dist)
    widths = [right-left for left, right in x_box["ends"]]
    density = Fraction(widths[0]*widths[1], DENOMINATOR**2)
    print(json.dumps({
        "target_zero": target_zero, "reference_zero": reference_zero,
        "target_original_clock_box": x_box, "reference_original_clock_box": y_box,
        "charges": CHARGES, "gauge_copy_counts": [12, 1], "gauge_clock_power": 2,
        "magnetic_clock_power": 1, "magnetic_mass": "139/40", "magnetic_color": "identity",
        "charge_cubic_trace_square_minus_original_e12": trace_deltas,
        "gauge": gauge_proof, "magnetic": magnetic_proof,
        "fixed_reference_lower_density": str(density), "source_sha256": SOURCES,
    }, ensure_ascii=False, separators=(",", ":"), sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
