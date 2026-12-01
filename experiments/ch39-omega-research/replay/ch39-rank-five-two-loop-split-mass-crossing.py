#!/usr/bin/env python3
"""Validate the split-threshold crossing with 192-bit Arb intervals."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Run without -O so every certificate assertion executes.")

HERE = Path(__file__).resolve().parent
INPUT_BOX = "ch39-rank-five-input-box-two-doublets"
INPUT_HASHES = {
    INPUT_BOX + ".md": "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
    INPUT_BOX + ".py": "a6740e7dbf88897d21442e00e5025972bf1b53f5708dffa24fed1756c91c85b6",
}
MU0 = 1000
GLOBAL_TIME = 28
GLOBAL_STATE = ((34, 58), (30, 46), (11, 45))


def check_hashes(hashes):
    for name, expected in hashes.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name


def hull(lower, upper):
    return arb(lower).union(arb(upper))


def inside(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def coefficients(source):
    pi = source["PI"]
    to_arb = source["as_arb"]
    projections = (source["T_COEFF"], source["M_COEFF"])
    b_l = source["L_B"]
    for vector, sm_drift, light_drift in zip(
        projections, (2, 2), (0, -1), strict=True
    ):
        assert dot(vector, (1, 1, 1)) == 0
        assert dot(vector, source["SM_B"]) == sm_drift
        assert dot(vector, b_l) == light_drift
    assert projections[0][0] * projections[1][1] != projections[0][1] * projections[1][0]
    assert source["L_B2"] == (
        (Fraction(9, 50), Fraction(9, 10), 0),
        (Fraction(3, 10), Fraction(49, 6), 0),
        (0, 0, 0),
    )
    stages = []
    for one_loop, matrix in source["two_loop_coefficients"]():
        drift = tuple(-to_arb(value) / (2 * pi) for value in one_loop)
        rows = tuple(tuple(-to_arb(value) / (8 * pi**2) for value in row)
                     for row in matrix)
        projected_rows = tuple(
            tuple(-to_arb(dot(vector, column)) / (8 * pi) for column in zip(*matrix))
            for vector in projections
        )
        stages.append((drift, rows + projected_rows))
    return tuple(stages)


def spectral_bounds(source):
    base = run_path(str(HERE / (source["EXTENSION"] + ".py")))
    check_hashes(base["SOURCE_HASHES"])
    base["check_flux_and_phases"]()
    lower, upper = base["DX_LOW"], base["DX_HIGH"]
    assert Fraction(10, 3) * lower > 49 * (upper - lower)
    relative_offset = (upper - lower) / (upper + lower)
    ratio_squared = (Fraction(5, 6) + Fraction(49, 2) * relative_offset**2) / (
        Fraction(5, 6) + Fraction(25, 2) * relative_offset**2
    )
    convert = source["as_arb"]
    factor = convert(Fraction(10, 3)).sqrt()
    c_min, c_max = factor * convert(lower), factor * convert(upper)
    d_max = convert(ratio_squared).log() / 2
    inside(d_max.exp(), "1.00002879", "1.00002881")
    # Both log mass factors share these coordinate derivative bounds.
    smallest_gradient = convert(Fraction(10, 3) * lower - 49 * (upper - lower)) / (2 * c_max**2)
    largest_gradient = convert(Fraction(10, 3) * upper + 49 * (upper - lower)) / (2 * c_min**2)
    assert arb("0.091") * (largest_gradient - smallest_gradient) < smallest_gradient
    assert (arb(3).sqrt() / source["PI"]) > arb(1) / 2
    assert arb(10**16) * c_min > MU0
    assert arb(10**16) / 10 >= 10**15
    assert arb(GLOBAL_TIME) > arb(10**12).log() > 25
    return c_min, c_max, d_max


def input_box(source, signs=None):
    if signs is not None:
        g = source["box_couplings"](signs)
        state = source["inverse_couplings"](g)
        projected = tuple(source["affine"](source[name], source["PI"], g)
                          for name in ("T_COEFF", "M_COEFF"))
        return state, projected
    low = source["inverse_couplings"](source["box_couplings"]((1, 1, 1)))
    high = source["inverse_couplings"](source["box_couplings"]((-1, -1, -1)))
    projected = tuple(hull(*source["extrema"](source[name], source["PI"]))
                      for name in ("T_COEFF", "M_COEFF"))
    return tuple(hull(a, b) for a, b in zip(low, high, strict=True)), projected


def evaluate(drift, rows, state):
    inverse = tuple(1 / value for value in state[:3])
    return tuple(constant + dot(row, inverse)
                 for constant, row in zip((*drift, 0, 0), rows, strict=True))


def validate_global(stages, initial):
    """Prove the enclosing box, then bound the switch sensitivities."""
    state = tuple(hull(*interval) for interval in GLOBAL_STATE)
    for drift, rows in stages:
        values = evaluate(drift, rows, state)
        assert all(abs(value) < 2 for value in values[:3])
        for a, value, limits in zip(initial, values[:3], GLOBAL_STATE, strict=True):
            lower = hull(0, GLOBAL_TIME * value.lower()).lower()
            upper = hull(0, GLOBAL_TIME * value.upper()).upper()
            assert a + lower > limits[0] and a + upper < limits[1], (a, value, limits)
        inside(values[3], "-0.014", "0.004")
        assert abs(values[4]) < arb("0.22")
        inverse_squared = tuple(1 / a.lower()**2 for a in state)
        for row, cap in zip(rows, ("0.003",) * 3 + ("0.0011", "0.017"), strict=True):
            assert dot(tuple(map(abs, row)), inverse_squared) < arb(cap)

    for (drift0, rows0), (drift1, rows1) in zip(stages[:-1], stages[1:], strict=True):
        differences = evaluate(
            tuple(b - a for a, b in zip(drift0, drift1, strict=True)),
            tuple(tuple(b - a for a, b in zip(row0, row1, strict=True))
                  for row0, row1 in zip(rows0, rows1, strict=True)),
            state,
        )
        for difference, cap in zip(
            differences, ("0.11",) * 3 + ("0.0013", "0.022"), strict=True
        ):
            assert abs(difference) < arb(cap)

    amplification = (arb("0.003") * GLOBAL_TIME).exp()
    assert amplification < arb("1.09")
    assert arb("0.11") * amplification < arb("0.12")
    assert arb("0.0013") + 25 * arb("0.0011") * arb("0.12") < arb("0.005")
    assert arb("0.022") + 25 * arb("0.017") * arb("0.12") < arb("0.075")
    assert (arb("0.01") / (1 - arb("0.004"))) < arb("0.011")
    assert -1 + arb("0.15") + arb("0.22") * arb("0.011") < arb("-0.84")
    assert arb("0.005") / (1 - arb("0.004")) < arb("0.0051")
    assert (arb("0.075") + arb("0.22") * arb("0.0051")) / arb("0.84") < arb("0.091")
    assert 25 * arb("0.0011") * amplification < arb("0.03")
    assert 25 * arb("0.017") * amplification < arb("0.47")


def evolve(initial, duration, stage, steps):
    """Propagate a second-order inclusion for a closed duration interval."""
    drift, rows = stage
    h = duration / steps
    state = initial
    for _ in range(steps):
        tube = tuple(value + arb(0, 2 * h.abs_upper()) for value in state[:3])
        assert all(value > 0 for value in tube)
        speed = evaluate(drift, rows, tube)
        assert all(abs(value) < 2 for value in speed[:3])
        derivative_of_inverse = tuple(-v / a**2 for v, a in zip(speed[:3], tube, strict=True))
        state = tuple(
            value + h * slope + h**2 / 2 * dot(row, derivative_of_inverse)
            for value, slope, row in zip(state, evaluate(drift, rows, state), rows, strict=True)
        )
    return state


def terminal(stages, initial, time, ell, split):
    left = ell - split / 2
    right = time - (ell + split / 2)
    assert left > 0 and right > 0
    state = (*initial, arb(0), arb(0))
    for duration, stage, steps in zip(
        (left, split, right), stages, (256, 1, 512), strict=True
    ):
        state = evolve(state, duration, stage, steps)
    return state


def input_monotonicity(source):
    t_coeff, l_coeff = (source[name] for name in ("T_COEFF", "M_COEFF"))
    pi = source["PI"]
    for t, ell in zip(t_coeff, l_coeff, strict=True):
        t_abs = abs(source["as_arb"](t)) * pi
        l_abs = abs(source["as_arb"](ell)) * pi
        assert arb("0.03") < t_abs < arb("0.72")
        assert arb("0.47") + arb("0.22") * (t_abs + arb("0.03")) / arb("0.996") < l_abs
    return tuple(tuple(1 if coefficient > 0 else -1 for coefficient in row)
                 for row in (t_coeff, l_coeff))


def decimal_bounds(value, digits=10):
    scale = 10**digits
    lower = (value.lower() * scale).floor().unique_fmpz()
    upper = (value.upper() * scale).ceil().unique_fmpz()
    assert lower is not None and upper is not None
    return str(lower), str(upper)


def face_value(stages, boundary, time, ell, split, projection):
    initial, projected = boundary
    time_mid, ell_mid, split_mid = (v.mid() for v in (time, ell, split))
    # Varying both threshold times costs at most 2|delta ell| + |delta split|.
    distance = 2 * (ell - ell_mid).abs_upper() + (split - split_mid).abs_upper()
    time_radius = (time - time_mid).abs_upper()
    if projection == 0:
        sensitivity = arb("0.005") * distance + arb("0.014") * time_radius
        return projected[0] - time + terminal(stages, initial, time_mid, ell_mid, split_mid)[3] + arb(
            0, sensitivity.abs_upper()
        )
    sensitivity = arb("0.075") * distance + arb("0.22") * time_radius
    return projected[1] - ell + terminal(stages, initial, time_mid, ell_mid, split_mid)[4] + arb(
        0, sensitivity.abs_upper()
    )


def check_rectangle(label, stages, corners, spectrum, times, masses, margins):
    c_min, c_max, d_max = spectrum
    split = hull(0, d_max)
    log_mass = tuple(hull((arb(mass) * c_min / MU0).log(), (arb(mass) * c_max / MU0).log())
                     for mass in masses)
    ell_range = hull(*log_mass)
    t_lo, t_hi = map(arb, times)
    t_range = hull(t_lo, t_hi)
    assert ell_range - split / 2 > 0 and t_range > ell_range + split / 2
    assert t_range > 24 and t_range < 25 and ell_range < 23
    faces = [
        hull(*(face_value(stages, boundary, time, ell, split, projection) for boundary in limits))
        for projection, time, ell, limits in (
            (0, t_lo, ell_range, corners[0]),
            (0, t_hi, ell_range, corners[0]),
            (1, t_range, log_mass[0], corners[1]),
            (1, t_range, log_mass[1], corners[1]),
        )
    ]
    for face, sign, margin in zip(faces, (1, -1, 1, -1), margins, strict=True):
        assert sign * face > arb(margin), (label, [decimal_bounds(v) for v in faces])
    return faces, t_range, ell_range, split


def report_rectangle(label, stages, boundary, corners, spectrum, times, masses, margins):
    c_min, c_max, _ = spectrum
    faces, t_range, ell_range, split = check_rectangle(
        label, stages, corners, spectrum, times, masses, margins
    )
    initial = boundary[0]
    mid_initial = tuple(v.mid() for v in initial)
    error = max((a - b).abs_upper() for a, b in zip(initial, mid_initial, strict=True))
    distance = 2 * (ell_range - ell_range.mid()).abs_upper() + (split - split.mid()).abs_upper()
    error = (arb("1.09") * error + arb("0.12") * distance
             + 2 * (t_range - t_range.mid()).abs_upper())
    fields = terminal(stages, mid_initial, t_range.mid(), ell_range.mid(), split.mid())
    coupling = fields[2] + arb(0, error.abs_upper())
    assert coupling > 0
    light = hull(arb(masses[0]) * c_min, arb(masses[1]) * c_max)
    energy = MU0 * t_range.exp()
    assert 490 * energy < arb(masses[0]) / 10
    assert light < energy and light > MU0
    print(label, "face intervals (values times 10^10):", [decimal_bounds(v) for v in faces])
    print(label, "energy (GeV):", decimal_bounds(energy, 0),
          "common inverse coupling (values times 10^10):", decimal_bounds(coupling))


def check_extremum(label, stages, boundary, c, times, masses):
    corners = ((boundary,) * 2,) * 2
    check_rectangle(label, stages, corners, (c, c, arb(0)), times, masses,
                    ("0.00001",) * 2 + ("0.00005",) * 2)
    print(label, "KK endpoint bracket (GeV):", *masses)


def main():
    ctx.prec, ctx.threads = 192, 1
    check_hashes(INPUT_HASHES)
    source = run_path(str(HERE / (INPUT_BOX + ".py")))
    check_hashes(source["HASHES"])
    boundary = run_path(str(HERE / (source["BOUNDARY"] + ".py")))
    assert (boundary["G"], boundary["WIDTHS"]) == (source["GC"], source["WIDTH"])
    spectrum = spectral_bounds(source)
    full = input_box(source)
    central = input_box(source, (0, 0, 0))
    stages = coefficients(source)
    validate_global(stages, full[0])
    corners = tuple((input_box(source, signs), input_box(source, tuple(-s for s in signs)))
                    for signs in input_monotonicity(source))
    t0, l0 = full[1]
    assert t0 - 24 - 24 * arb("0.014") > 0
    assert t0 - 25 + 25 * arb("0.004") < 0
    assert 23 + spectrum[2] / 2 < 24
    assert l0 - (23 - spectrum[2] / 2) + 25 * arb("0.22") < 0
    print("all KK scales >= 10^16 GeV: positive flow, unique projected zero in (24,25)")
    print("reduced L slope < -0.84 for ell < 23; negative at projected zero for ell >= 23")
    report_rectangle("full", stages, full, corners, spectrum, ("24.52", "24.60"),
                     (240 * 10**15, 420 * 10**15), ("0.004", "0.004", "0.01", "0.01"))
    report_rectangle("central", stages, central, ((central,) * 2,) * 2, spectrum,
                     ("24.555", "24.558"), (315 * 10**15, 319 * 10**15), ("0.0004",) * 4)
    c_min, c_max, _ = spectrum
    equal_mass_references = (
        ("full minimum", corners[1][0], c_max, ("24.56866", "24.56872"), (24690, 24695)),
        ("full maximum", corners[1][1], c_min, ("24.54390", "24.54396"), (40726, 40734)),
        ("central minimum", central, c_max, ("24.55636", "24.55641"), (31617, 31623)),
        ("central maximum", central, c_min, ("24.55636", "24.55641"), (31744, 31750)),
    )
    light_at_equal_mass = []
    for label, boundary, c, times, units in equal_mass_references:
        masses = tuple(m * 10**13 for m in units)
        check_extremum(label, stages, boundary, c, times, masses)
        light_at_equal_mass.append(hull(masses[0] * c, masses[1] * c))
    shift = arb("0.591") * spectrum[2]
    for label, minimum, maximum in (
        ("full", *light_at_equal_mass[:2]),
        ("central", *light_at_equal_mass[2:]),
    ):
        light = hull(minimum * (-shift).exp(), maximum * shift.exp())
        print(label, "refined light mass range (GeV):", decimal_bounds(light, 0))


if __name__ == "__main__":
    main()
