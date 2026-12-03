"""Certify the finite three-component gauge minimax at unit mean bare response."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import ModuleType
from urllib.request import urlopen

from flint import acb, arb, arb_mat, ctx

SOURCE_COMMIT = "de55a9686a50625afd4bd8f6bf9575b09f3d7bc6"
SOURCE_DIR = "experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates"
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
SOURCE_HASHES = {
    "zeros": "aa3a04f88e0d4fe3212be35898480a8f5e8283f8643ec038e92104faaac6546f",
    "replay": "067d7ea025d15ca8307b6987367032dd4fbd1178ebe4b2911a5480d2b7e1e6af",
}
ROSTER_HASH = "31d24576fafc1c4c891dd296b34c94d2c987f46520e2a2a616c294eaa1ec9000"
SUPPORT = (4847, 18139, 43771)
# Bounds in ticks of 1e-7 for the second and third eigenvalues in X, E, C order.
SUPPORT_BRACKETS = {
    4847: (
        ((12777106, 12777109), (60315012, 60315015)),
        ((16054741, 16054744), (129418034, 129418037)),
        ((202800, 202803), (30141836, 30141839)),
    ),
    18139: (
        ((25028464, 25028467), (415310999, 415311002)),
        ((11104, 11107), (93990, 93993)),
        ((122182278, 122182281), (136580689, 136580692)),
    ),
    43771: (
        ((57033717, 57033720), (284606432, 284606435)),
        ((8407696, 8407699), (44107451, 44107454)),
        ((1437452, 1437455), (374534141, 374534144)),
    ),
}
COUNT = 49_395
TICKS = 2**44
MP = 12_208_900_000_000_000_000
INDICES = ((Fraction(4, 5), 0, Fraction(1, 2)),
           (Fraction(3, 5), 0, 0),
           (Fraction(1, 10), Fraction(3, 2), 1))


def source_code(name, directory):
    file = f"{name}.py"
    if directory is None:
        with urlopen(f"{RAW}/{SOURCE_COMMIT}/{SOURCE_DIR}/{file}", timeout=45) as response:
            data = response.read()
    else:
        data = (directory / file).read_bytes()
    if sha256(data).hexdigest() != SOURCE_HASHES[name]:
        raise ValueError(f"Source digest mismatch: {SOURCE_COMMIT}:{file}")
    return data


def read_source(directory):
    zeros = ModuleType("zeros")
    zeros.__file__ = f"{SOURCE_DIR}/zeros.py"
    exec(compile(source_code("zeros", directory), zeros.__file__, "exec"), zeros.__dict__)
    pinned = ModuleType("_pinned_signed_gauge")
    pinned.__file__ = f"{SOURCE_DIR}/replay.py"
    previous = sys.modules.get("zeros")
    sys.modules["zeros"] = zeros
    try:
        exec(compile(source_code("replay", directory), pinned.__file__, "exec"), pinned.__dict__)
    finally:
        if previous is None:
            del sys.modules["zeros"]
        else:
            sys.modules["zeros"] = previous
    return pinned


def read_inputs(pinned, pins):
    anchor = pinned.load(pinned.ANCHOR, pins)
    joint = pinned.load(anchor["JOINT"], pins)
    sources = {key: pinned.load(value, pins) for key, value in joint["PINS"].items()}
    selector = pinned.load(anchor["SELECTOR"], pins)
    shell = joint["Cubic"](sources).shell
    operators, quadratic, linear = anchor["fixed_cubic"](selector, sources["graph"], shell)
    assert tuple(operators) == pinned.CHARGES
    gauge = joint["Gauge"](sources)
    regge = pinned.load(pinned.REGGE, pins)
    heat = json.loads(pinned.read_pin(pinned.WINDOW, pins))
    assert arb(regge["MP"]) == MP
    assert pinned.SHIFT == 30 + Fraction(1, 4) + Fraction(2, 15)
    assert sources["light"]["GAUGE_INPUTS"] == tuple(map(Fraction, ("0.467453", "0.63811", "1.0583")))
    heat_cap = Fraction(heat["model"]["absolute_induced_Newton_cap_enclosure"][1], 10**15)
    assert heat_cap < pinned.NEWTON_TOL
    chord = sources["chords"]
    response = chord["response"](3)
    # Horner in the original variable, with exact polynomial coefficients.
    response_poly = [
        tuple(map(lambda k: pinned.ball(Fraction(str(k))), part.as_poly(chord["U"]).all_coeffs()))
        for part in response.as_numer_denom()
    ]
    for at in (Fraction(0), Fraction(3, 4), Fraction(1)):
        assert epsilon_at(pinned.ball(at), response_poly).overlaps(gauge.epsilon_at(at))
    angles = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    frequencies = [angle - angles[0] for angle in angles[1:]]
    data = (pinned, anchor, joint, sources, selector, operators, (quadratic, linear),
            gauge, response_poly, frequencies)
    return data, pinned.ball(pinned.NEWTON_TOL)


def epsilon_at(u, polynomials):
    values = []
    for coefficients in polynomials:
        value = coefficients[0]
        for coefficient in coefficients[1:]:
            value = value*u + coefficient
        values.append(value)
    return values[0] / values[1]


def ordinate_rows(pinned):
    pairs = []
    digest = sha256()
    for start, block in pinned.ordinate_blocks():
        assert start == len(pairs) + 1
        pairs.extend(block)
        line = json.dumps([start, block], separators=(",", ":")) + "\n"
        digest.update(line.encode("ascii"))
    assert pinned.HEIGHT == 40_000 and pinned.COUNT == COUNT == len(pairs)
    assert all(14*TICKS < lo < hi < pinned.HEIGHT*TICKS for lo, hi in pairs)
    assert all(hi < lo for (_, hi), (lo, _) in zip(pairs, pairs[1:]))
    assert digest.hexdigest() == ROSTER_HASH
    return pairs


def light_enclosure(gauge, polynomials):
    eps_first = epsilon_at(1 - arb(2)/(4*14**2 + 1), polynomials)
    time_box = gauge.high_side(eps_first.union(gauge.epsilon[1]))[2]
    start = time_box.lower()
    state = gauge.flow.initial
    for _ in range(2048):
        state = gauge.flow.advance(state, start/2048)
    span = arb(0).union(time_box.upper() - start)
    padding = (".02", ".02", ".02", ".02", ".00002", ".00002")
    trial = [value + arb(0, pad) for value, pad in zip(state, padding, strict=True)]
    assert all(value > 0 for value in trial)
    rates = gauge.flow.jets(trial, 1)[1]
    assert all(abs(span*rate) < arb(pad) for rate, pad in zip(rates, padding, strict=True))
    tube = [value + span*rate for value, rate in zip(state, rates, strict=True)]
    assert all(value > 0 for value in tube)
    linear = [gauge.factor*(sum(c/x for c, x in zip(g, tube[:3], strict=True)) +
                            sum(c*x for c, x in zip(y, tube[3:], strict=True)))
              for g, y in zip(gauge.flow.gauge, gauge.flow.yukawa, strict=True)]
    constant = [gauge.factor*(x-y-start*s)
                for x, y, s in zip(state[:3], gauge.flow.initial[:3], gauge.flow.slope, strict=True)]
    direct = gauge.light_displacement(time_box)
    assert all((a + (time_box-start)*d).overlaps(ref)
               for a, d, ref in zip(constant, linear, direct, strict=True))
    return time_box, start, constant, linear


def high_inputs(gamma, gauge, polynomials, light):
    eps = epsilon_at(1 - 2/(4*gamma**2 + 1), polynomials)
    g, vectors, t = gauge.high_side(eps)
    v = 1000*t.exp()
    bare = 4*arb.pi()/(3*arb(5).sqrt())*(v/(MP*g))**2*(gamma**2 + arb(1823)/60)
    time_box, start, constant, linear = light
    assert time_box.contains(t), (gamma, time_box, t)
    delta = [a + (t-start)*d for a, d in zip(constant, linear, strict=True)]
    offset = [gauge.factor/g**2 + sc + vt - a + be*t - de
              for sc, vt, a, be, de in zip(gauge.scalar, vectors, gauge.initial, gauge.beta, delta,
                                          strict=True)]
    return bare, v, offset


def height_box(pair):
    return (arb(pair[0])/TICKS).union(arb(pair[1])/TICKS)


def components_at(gamma, data, light, determinants):
    pinned, _, _, _, _, operators, _, gauge, polynomials, frequencies = data
    b, v, offsets = high_inputs(gamma, gauge, polynomials, light)
    clocks, products = {}, {}
    for q in operators:
        z, w = (acb(0, q*gamma*frequency).exp() for frequency in frequencies)
        value = abs(determinants[q].evaluate(z, w))
        assert value > 0, (gamma, q, value)
        clocks[q] = z, w
        products[q] = value
    logs = [value.log()/3 for value in products.values()]
    intercept = [o + 6*v.log() - 4*sum(pinned.ball(x)*y for x, y in zip(row, logs, strict=True))
                 for o, row in zip(offsets, zip(*INDICES), strict=True)]
    return gamma, b, v, clocks, products, intercept


def shifted_matrix(selector, terms, clocks, coefficients):
    a, b = selector["matrices"](terms, *clocks)
    for i in range(6):
        a[i, i] -= 15
        b[i, i] -= 15
    quad, linear = coefficients
    return (a**3-b**3) + (45+quad)*(a**2-b**2) + (675+30*quad+linear)*(a-b)


def row_sum_cap(matrix):
    return max(sum(abs(matrix[i, j]) for j in range(6)).upper() for i in range(6))


def norm_cap(operators, coefficients):
    # At unit clock moduli the absolute term sums bound each row of A-15I.
    row_bounds = []
    for terms in operators.values():
        for row in range(6):
            diagonal = (row, row, 0, 0)
            center = abs(terms.get(diagonal, 0) - 15)
            side = sum(abs(coef) for key, coef in terms.items()
                       if key[0] == row and key != diagonal)
            row_bounds.append((center + side).upper())
    scale = max(row_bounds)
    quad, linear = coefficients
    return (2*(scale**3 + abs(45+quad)*scale**2 + abs(675+30*quad+linear)*scale)).upper()


def control_spectra(data, row, brackets):
    pinned, _, _, sources, selector, operators, coefficients, _, _, _ = data
    _, _, v, clocks, products, _ = row
    eigenvalues, direct_products = [], []
    for (q, terms), sector_brackets in zip(operators.items(), brackets, strict=True):
        direct_product = abs(pinned.full_det(selector, terms, *clocks[q]))
        assert products[q].overlaps(direct_product)
        assert direct_product > 0
        direct_products.append(direct_product)
        matrix = shifted_matrix(selector, terms, clocks[q], coefficients)
        larger = []
        for rank, (lower, upper) in zip((2, 1), sector_brackets, strict=True):
            lo, hi = arb(lower)/10**7, arb(upper)/10**7
            assert 0 < lo < hi
            assert sources["shell"]["inertia_shift"](matrix, lo) == rank
            assert sources["shell"]["inertia_shift"](matrix, hi) == rank-1
            larger.append(lo.union(hi))
        smallest = direct_product/(larger[0]*larger[1])
        assert 0 < smallest < larger[0] < larger[1]
        eigenvalues.append([smallest, *larger])
    lo = extrema([(arb(1000)/row[0]).log() for row in eigenvalues], max)
    hi = extrema([((4*arb.pi()).sqrt()*v/row[2]).log() for row in eigenvalues], min)
    return lo, hi, eigenvalues, direct_products


def extrema(values, select):
    return select(x.lower() for x in values).union(select(x.upper() for x in values))


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def column(values):
    return arb_mat([[x] for x in values])


def interval_strings(values, digits=12):
    scale = 10**digits
    bounds = (
        (int((x.lower()*scale).floor().unique_fmpz()),
         int((x.upper()*scale).ceil().unique_fmpz()))
        for x in values
    )
    def decimal(ticks):
        whole, remainder = divmod(abs(ticks), scale)
        return f"{'-' if ticks < 0 else ''}{whole}.{remainder:0{digits}d}"
    return [[decimal(lo), decimal(hi)] for lo, hi in bounds]


def refine_support(ids, data, pairs, light, determinants):
    rows = []
    for n in ids:
        # Independently refine the support heights and match each to its assigned box.
        zero, = acb.zeta_zeros(n, 1)
        assert zero.real == arb(1)/2 and height_box(pairs[n-1]).contains(zero.imag)
        rows.append(components_at(zero.imag, data, light, determinants))
    return rows


def verify_directed(ids, rows, data, pairs, light, determinants, heat_tolerance):
    _, anchor, joint, _, selector, operators, coefficients, gauge, polynomials, _ = data
    bare = [row[1] for row in rows]
    intercepts = [row[-1] for row in rows]

    # A dual y=(-a, a-1/2, 1/2) cancels the common mass unit exactly.
    diff12 = [h[1]-h[0] for h in intercepts]
    diff32 = [(h[2]-h[1])/2 for h in intercepts]
    dual_system = arb_mat([[d, -1, -b] for d, b in zip(diff12, bare, strict=True)])
    assert not dual_system.det().contains(0)
    a, const, slope = dual_system.solve(column([-d for d in diff32])).entries()
    assert 0 < a < arb(1)/2
    y = [-a, a-arb(1)/2, arb(1)/2]
    dual_value = const+slope
    assert slope > 0
    measured_floor = dual_value - slope*heat_tolerance
    assert measured_floor > arb("2.633795682693")

    # Use the exact height-dependent quantities in the defined inverse problem.
    primal_system = arb_mat([[1]*3, bare, diff12])
    assert not primal_system.det().contains(0)
    weights = primal_system.solve(column([1, 1, 0])).entries()
    assert all(w > 0 for w in weights)
    last_units = [arb(28), arb(24)]
    unshifted_mid = dot(weights, [(h[1]+h[2])/2 for h in intercepts])
    first_unit = (unshifted_mid/6 - dot(weights[1:], last_units))/weights[0]
    units = [first_unit, *last_units]

    controls, independent_bare = [], []
    for n, row, unit in zip(ids, rows, units, strict=True):
        lo, hi, spectra, direct_products = control_spectra(data, row, SUPPORT_BRACKETS[n])
        assert lo < unit < hi, (n, lo, unit, hi)
        gamma, _, _, _, products, _ = row
        eps = epsilon_at(1 - 2/(4*gamma**2+1), polynomials)
        v, g, delta, ref, _, target, split = anchor["matching_inputs"](
            gauge, eps, joint["L"], joint["W"])
        b_independent = (v/g*(
            2*arb.pi()*(gamma**2 + arb(1)/4 + 30 + arb(2)/15)/(3*arb(5).sqrt()/2)
        ).sqrt()/MP)**2
        assert b_independent.overlaps(row[1])
        independent_bare.append(b_independent)
        values = [-value for value in direct_products]
        _, _, independent = anchor["matched_increments"](gauge, v, unit.exp(), values, ref, delta)
        computed = [h-6*unit for h in row[-1]]
        assert all(x.overlaps(y) for x, y in zip(computed, independent, strict=True))
        x, e, c = [value.log()/3 for value in products.values()]
        l_projection = target - x - (23*e-90*c)/67
        pair = target + 3*split/4 - x + (109*e+159*c)/268
        assert (dot(joint["L"], independent)/804).overlaps(l_projection)
        pair_vector = [arb(l)/804-arb(w)/16 for l, w in zip(joint["L"], joint["W"], strict=True)]
        assert dot(pair_vector, independent).overlaps(pair)
        masses = [unit.exp()*val for sector in spectra for val in sector]
        assert all(1000 < mass < (4*arb.pi()).sqrt()*v for mass in masses)
        controls.append((independent, lo, hi, extrema(masses, min), extrema(masses, max),
                         masses, (4*arb.pi()).sqrt()*v))

    mean = [dot(weights, col) for col in zip(*(control[0] for control in controls), strict=True)]
    discrepancies = [sum(weights)-1, dot(weights, independent_bare)-1,
                     mean[1]-mean[0], mean[2]+mean[1], mean[2]-dual_value]
    assert all(residual.contains(0) and abs(residual) < arb("1e-12")
               for residual in discrepancies), (discrepancies, dual_value, mean)

    cap = norm_cap(operators, coefficients)
    margin, log_room, matrix_checks = None, None, 0
    for ordinal, pair in enumerate(pairs, 1):
        _, b, v, clocks, products, h = components_at(height_box(pair), data, light, determinants)
        # For all sectors, lambda_max <= cap and lambda_min >= |F| / cap**2.
        # Only resort to individual comparison matrices if the global cap is insufficient.
        candidates = [value.log() for value in products.values()]
        worst_product = min(x.lower() for x in candidates)
        window = ((4*arb.pi()).sqrt()*v/1000).log()
        room = window - 3*cap.log() + worst_product
        if not room > 0:
            upper = {q: row_sum_cap(shifted_matrix(selector, terms, clocks[q], coefficients))
                     for q, terms in operators.items()}
            assert all(x > 0 for x in upper.values())
            min_eigenvalue = min((value/upper[q]**2).lower() for q, value in products.items())
            assert min_eigenvalue > 0
            room = window - (max(upper.values())/min_eigenvalue).log()
            matrix_checks += 1
        assert room > 0, (ordinal, room)
        bound = room.lower()
        log_room = bound if log_room is None else min(log_room, bound)
        slack = (h[2]-h[1])/2 + a*(h[1]-h[0]) - const - slope*b
        if ordinal in ids:
            assert slack.contains(0)
        else:
            assert slack > 0, (ordinal, slack)
            bound = slack.lower()
            if margin is None or bound < margin[1]:
                margin = ordinal, bound

    return {
        "evidence": "conditional written finite LP proof with directed Arb certificates",
        "source_commit": SOURCE_COMMIT,
        "roster": {"upper_height_exclusive": 40000, "count": len(pairs),
                   "full_strip_count_checked": True, "dyadic_box_denominator": TICKS,
                   "box_jsonl_sha256": ROSTER_HASH, "all_strict_intervals_nonempty": True,
                   "uniform_sufficient_log_unit_width_lower": interval_strings([log_room])[0][0],
                   "individual_matrix_bounds_needed": matrix_checks},
        "precision_bits": ctx.prec,
        "distance_enclosure": interval_strings([dual_value])[0],
        "primal": [
            {"ordinal": n, "height": interval_strings([row[0]])[0],
             "weight": interval_strings([weight])[0],
             "b": interval_strings([row[1]])[0],
             "log_unit_GeV": interval_strings([unit])[0],
             "log_unit_lower_endpoint_enclosure": interval_strings([control[1]])[0],
             "log_unit_upper_endpoint_enclosure": interval_strings([control[2]])[0],
             "mass_min_max_GeV": interval_strings(control[3:5], 4),
             "mass_ceiling_GeV": interval_strings([control[6]], 4)[0],
             "masses_GeV_by_sector_X_E_C": [
                 interval_strings(control[5][i:i+3], 4) for i in range(0, 9, 3)
             ]}
            for n, weight, unit, row, control in zip(ids, weights, units, rows, controls, strict=True)
        ],
        "dual": {"y": interval_strings(y), "constant": interval_strings([const])[0],
                 "b": interval_strings([slope])[0], "exact_l1_norm": 1, "exact_y_dot_ones": 0,
                 "tight_ordinals": list(ids),
                 "least_nonsupport_slack_lower_ordinal": margin[0],
                 "least_nonsupport_slack_lower": interval_strings([margin[1]])[0][0]},
        "local_heat_at_measured_Newton": {
            "assumptions": "Pinned parity-even local proper-time prescription, zero bare volume and "
                           "tree vacuum energy, fixed heat census, nonnegative vacuum curvature",
            "absolute_induced_normalized_coefficient_strict_cap": "0.00000044",
            "strict_distance_lower_bound": "2.633795682693",
        },
        "independent_primal_mean_H": interval_strings(mean),
        "independent_residuals": dict(zip(
            ("sum_w_minus_1", "mean_b_minus_1", "mean_SU2_minus_U1",
             "mean_SU3_plus_SU2", "mean_SU3_minus_dual_objective"),
            interval_strings(discrepancies), strict=True)),
    }


def main():
    if not __debug__:
        raise RuntimeError("The interval checks require Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="directory containing the two immutable reference scripts")
    parser.add_argument("--pins", type=Path, help="directory of immutable inputs under commit IDs")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 192, 1
    pinned = read_source(args.source)
    data, heat_tolerance = read_inputs(pinned, args.pins)
    pairs = ordinate_rows(pinned)
    light = light_enclosure(data[7], data[8])
    determinants = {q: pinned.KrylovDeterminant(terms) for q, terms in data[5].items()}
    rows = refine_support(SUPPORT, data, pairs, light, determinants)
    certificate = verify_directed(SUPPORT, rows, data, pairs, light, determinants, heat_tolerance)
    print(json.dumps(certificate, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
