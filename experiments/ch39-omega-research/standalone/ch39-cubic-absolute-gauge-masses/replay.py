"""Directed gauge and mass certificate for the independent monic cubic."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

from flint import acb, arb, arb_mat, ctx

BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
JOINT = (
    "8a755b4f6286576ebefb19c9dafa68983c4b4001",
    "standalone/ch39-cubic-joint-gauge-root/replay.py",
    "b88aa3ef7e3655cf38c30b57a9a93a7a9a3456886eb7ac6d32bdf320b7a71cac",
)
SELECTOR = (
    "dd7587830b7c503ea0de44bab3559ddb54503f08",
    "standalone/ch39-finite-cubic-selector/replay.py",
    "c98f5130af303d884ed2f388a338352468ef6af589f3e6b1831eb814a7571ad0",
)
CHARGES = (-4, 6, 1)
CENTER = ("2.4518431564591534616914", "-0.2594291257594691488139")
ROOT_RADIUS = "1e-21"
TOLERANCE_RADIUS = "4e-19"
TOLERANCE = "1e-6"
HEIGHT_FLOOR = 100_000
FIXED_UNIT = 74_360_441_291_582
SELECTED_BRACKETS = (
    (("12.698990", "12.698991"), ("24.421716", "24.421718")),
    (("1.340227", "1.340229"), ("34.903710", "34.903713")),
    (("1.404865", "1.404868"), ("17.272872", "17.272876")),
)
MONOMIAL_BRACKETS = (
    (("12.97764", "12.97767"), ("1134.079", "1134.083")),
    (("0.98277", "0.98279"), ("2464.471", "2464.476")),
    (("1.69591", "1.69594"), ("1313.693", "1313.697")),
)


def load(pin, directory):
    oid, path, digest = pin
    if directory is None:
        with urlopen(f"{BASE}/{oid}/{RESEARCH}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (directory / oid / path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch: {oid}:{path}")
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(raw, path, "exec"), namespace)
    return namespace


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def fixed_cubic(selector, graph, shell):
    geometry = selector["shell"]()
    orbits, degrees, transport = geometry
    sites, edges, _ = graph["build"]()
    assert [[list(site) for site in orbit] for orbit in orbits] == shell.orbits
    assert degrees == {sites[i]: count for i, count in Counter(i for i, _ in edges).items()}
    assert len(transport) == len(edges)
    for (start, end), (a, b, (re, im)) in edges.items():
        real, imag, m, n = transport[sites[end], sites[start]]
        assert (m, n) == (a, b) and graph["primitive"](real, imag) == (re, im)
    operators = {charge: selector["orbit_terms"](geometry, charge) for charge in CHARGES}
    _, quadratic, linear = selector["selector"](operators)
    return operators, quadratic, linear


def matching_inputs(gauge, epsilon, L, W):
    g, vectors, time = gauge.high_side(epsilon)
    v = 1000*time.exp()
    delta = gauge.light_displacement(time)
    offset = [gauge.factor/g**2 + scalar + vector - initial + beta*time
              for scalar, vector, initial, beta in
              zip(gauge.scalar, vectors, gauge.initial, gauge.beta, strict=True)]
    target = -epsilon.log() - dot(L, delta)/804
    split = dot(W, delta)/12
    log_c_over_x = -target-gauge.real("23/67")*split
    ratios = [((log_c_over_x-split)*3).exp(), (log_c_over_x*3).exp()]
    k_y = -offset[1]/6
    reference = (k_y+epsilon.log(), k_y, k_y)
    for value, row in zip(offset, zip(*gauge.indices), strict=True):
        assert (value+4*dot(row, reference)).contains(0)
    return v, g, delta, reference, ratios, target, split


def root_box(joint, cubic, ratios):
    center = [cubic.real(x).mid() for x in CENTER]
    region = joint["box"](center, ROOT_RADIUS)
    derivative, difference = joint["derivative"], joint["difference"]
    inverse = derivative(cubic.rates(*center), [x.mid() for x in ratios]).inv()
    preconditioner = arb_mat([[inverse[i, j].mid() for j in range(2)] for i in range(2)])
    assert not preconditioner.det().contains(0)
    jacobian = derivative(cubic.rates(*region), ratios)
    variation = arb_mat([[1, 0], [0, 1]])-preconditioner*jacobian
    correction = preconditioner*difference(cubic.values(*center), ratios)
    bounds = [sum(abs(variation[i, j]) for j in range(2)) for i in range(2)]
    rho = cubic.real(ROOT_RADIUS)
    for i in range(2):
        assert bounds[i] < 1
        assert abs(correction[i, 0])+rho*bounds[i] < rho
    det_jacobian = jacobian.det()
    assert not det_jacobian.contains(0)
    first = joint["centered_values"](cubic, center, region)[0]
    values = [first, *(r*first for r in ratios)]
    assert all(value < 0 for value in values)
    return center, region, values, det_jacobian, bounds, correction


def check_spectra(cubic, shell_source, region, values, quadratic, linear, brackets):
    spectra, pfaffians = [], []
    frame = cubic.shell.t_real_frame()
    for q, value, pairs in zip(CHARGES, values, brackets, strict=True):
        _, a, b = cubic.shell.determinant(q, *region)
        matrix = (a**3-b**3) + quadratic*(a*a-b*b) + linear*(a-b)
        # Uniform shifted Schur congruence counts eigenvalues above each endpoint.
        larger = []
        for above, pair in zip((2, 1), pairs, strict=True):
            lo, hi = map(cubic.real, pair)
            assert shell_source["inertia_shift"](matrix, lo) == above
            assert shell_source["inertia_shift"](matrix, hi) == above-1
            larger.append(lo.union(hi))
        assert value < 0
        smallest = -value/(larger[0]*larger[1])
        assert 0 < smallest < larger[0] < larger[1]
        real_skew = frame.conjugate().transpose()*matrix*frame*acb(0, -1)
        pf = shell_source["pfaffian"](real_skew, list(range(6)))
        assert pf > 0 and (pf+value).contains(0)
        spectra.append([smallest, *larger])
        pfaffians.append(pf)
    return spectra, pfaffians


def matched_increments(gauge, v, unit, values, reference, delta):
    k = [(v/unit).log()-(-value).log()/3 for value in values]
    increments = [4*dot(row, [a-b for a, b in zip(k, reference, strict=True)])
                  for row in zip(*gauge.indices)]
    residual = [x-y for x, y in zip(increments, delta, strict=True)]
    return k, increments, residual


def test_mass_window(v, unit, spectra):
    masses = [[unit*value for value in row] for row in spectra]
    ratios = [[unit/v*value for value in row] for row in spectra]
    assert all(m > 1000 and r < (4*arb.pi()).sqrt()
               for mr, rr in zip(masses, ratios, strict=True)
               for m, r in zip(mr, rr, strict=True))
    return masses, ratios


def certify(joint, selector, sources):
    gauge, cubic = joint["Gauge"](sources), joint["Cubic"](sources)
    real, describe = gauge.real, sources["shell"]["describe"]
    L, W = joint["L"], joint["W"]
    operators, quadratic, linear = fixed_cubic(selector, sources["graph"], cubic.shell)
    v, g, delta, reference, ratios, target, split = matching_inputs(gauge, gauge.epsilon[1], L, W)
    center, region, values, jacobian, contraction, correction = root_box(joint, cubic, ratios)
    jacobian_log = 1072*jacobian/(values[1]*values[2])
    log_unit_over_v = (-reference[2]-delta[1]/6-(-values[2]).log()/3)
    unit = v*log_unit_over_v.exp()
    k, increments, residual = matched_increments(gauge, v, unit, values, reference, delta)
    assert all(value.contains(0) and abs(value) < real("1e-12") for value in residual)
    spectra, pfaffians = check_spectra(
        cubic, sources["shell"], region, values, quadratic, linear, SELECTED_BRACKETS
    )
    masses, relative = test_mass_window(v, unit, spectra)

    assert masses[2][0] < masses[1][0] < masses[0][0]
    assert masses[1][2] > masses[0][2] > masses[2][2]

    monomial, _ = check_spectra(
        cubic, sources["shell"], region, values, arb(0), arb(0), MONOMIAL_BRACKETS
    )
    p3_masses = [[unit*value for value in row] for row in monomial]
    assert p3_masses[2][0] < 1000
    assert all(row[-1] > (4*arb.pi()).sqrt()*v for row in p3_masses)

    hit_box = joint["box"](center, TOLERANCE_RADIUS)
    hit_values = joint["centered_values"](cubic, center, hit_box)
    hit_spectra, _ = check_spectra(
        cubic, sources["shell"], hit_box, hit_values, quadratic, linear, SELECTED_BRACKETS
    )
    # Monotonicity of E_3 on [0,1] is verified by the pinned Gauge constructor.
    u_floor = 1-Fraction(2, 4*HEIGHT_FLOOR**2+1)
    epsilon = gauge.epsilon_at(u_floor).union(gauge.epsilon[1])
    av, _, ad, ar, _, _, _ = matching_inputs(gauge, epsilon, L, W)
    _, _, actual = matched_increments(gauge, av, arb(FIXED_UNIT), hit_values, ar, ad)
    projections = [dot(L, actual), dot(W, actual)]
    common = sum(actual)/3
    tolerance = real(TOLERANCE)
    assert all(abs(x) < tolerance for x in [*actual, *projections, common])
    actual_masses, actual_relative = test_mass_window(av, arb(FIXED_UNIT), hit_spectra)
    density = real(TOLERANCE_RADIUS)**2/arb.pi()**2
    assert density > real("1.6e-38")

    # The first actual ordinate fixes an orientation and provides a control.
    gamma, first_zero = selector["actual_zero"](*selector["HEIGHT_CELLS"][0])
    theta_244, theta_724, theta_804 = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    a, b = (theta_724-theta_244)*gamma, (theta_804-theta_244)*gamma
    first_values = cubic.values(a, b)
    first_ratio = sources["shell"]["ratio"](first_values)
    assert 42 < first_ratio < 43
    for q in CHARGES:
        p, n = selector["matrices"](operators[q], acb(0, q*a).exp(), acb(0, q*b).exp())
        _, a_graph, b_graph = cubic.shell.determinant(q, a, b)
        zero = p*0
        assert (p-a_graph).contains(zero) and (n-b_graph).contains(zero)

    def enc(value, places):
        return [str(x) for x in describe(value, 10**places)]

    def vector(values, places):
        return [enc(x, places) for x in values]

    def table(rows, places):
        return [vector(row, places) for row in rows]

    return {
        "precision_bits": ctx.prec,
        "light_taylor_steps": 2048,
        "charge_order_X_E_C": list(CHARGES),
        "gauge_order": ["GUT_U1", "SU2", "SU3"],
        "selector_quadratic_linear_ticks_1e-25": vector([quadratic, linear], 25),
        "u_limit": 1,
        "g_low_ticks_1e-15": enc(g, 15),
        "locking_scale_GeV_ticks_1e-2": enc(v, 2),
        "gauge_target_effective_ratio_ticks_1e-7": enc(target.exp(), 7),
        "gauge_target_log_mC_over_mE_ticks_1e-9": enc(split, 9),
        "root_center_decimal": list(CENTER),
        "root_half_width_radian": ROOT_RADIUS,
        "root_radian_outward_ticks_1e-23": vector(region, 23),
        "signed_krylov_determinant_ticks_1e-26": vector(values, 26),
        "positive_pfaffian_ticks_1e-15": vector(pfaffians, 15),
        "contraction_upper_bounds_ticks_1e-17": vector(contraction, 17),
        "preconditioned_center_correction_ticks_1e-26": vector(correction.entries(), 26),
        "signed_equations_jacobian_det_ticks_1e-9": enc(jacobian, 9),
        "log_projections_jacobian_det_outward": enc(jacobian_log, 0),
        "matched_unit_GeV_ticks_1e-2": enc(unit, 2),
        "k0_ticks_1e-12": vector(reference, 12),
        "k_ticks_1e-12": vector(k, 12),
        "light_displacement_2pi_A_ticks_1e-12": vector(delta, 12),
        "4I_k_minus_k0_2pi_A_ticks_1e-12": vector(increments, 12),
        "exact_root_residual_enclosure_2pi_A_ticks_1e-18": vector(residual, 18),
        "selected_positive_eigenvalues_ticks_1e-16": table(spectra, 16),
        "selected_masses_GeV": table(masses, 0),
        "minimum_mass_GeV_ticks_1e-3": enc(masses[2][0], 3),
        "selected_mass_over_v_ticks_1e-6": table(relative, 6),
        "monomial_masses_same_unit_GeV": table(p3_masses, 0),
        "first_actual_zero_control": first_zero,
        "first_zero_effective_ratio_ticks_1e-7": enc(first_ratio, 7),
        "actual_height_floor": HEIGHT_FLOOR,
        "actual_fixed_unit_GeV": FIXED_UNIT,
        "actual_clock_square_half_width_radian": TOLERANCE_RADIUS,
        "actual_tolerance_2pi_A": TOLERANCE,
        "actual_component_residuals_2pi_A_ticks_1e-12": vector(actual, 12),
        "actual_L_W_residuals_2pi_A_ticks_1e-12": vector(projections, 12),
        "actual_common_residual_2pi_A_ticks_1e-12": enc(common, 12),
        "actual_masses_GeV": table(actual_masses, 0),
        "actual_mass_over_v_ticks_1e-6": table(actual_relative, 6),
        "actual_lower_natural_density_strict_bound": "1.6e-38",
        "evidence": "conditional written proof and directed numerical interval certificate",
        "original_unification_questions_solved": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs at <commit>/<research-relative path>")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 256, 1
    joint = load(JOINT, args.pins)
    selector = load(SELECTOR, args.pins)
    sources = {key: load(pin, args.pins) for key, pin in joint["PINS"].items()}
    print(json.dumps(certify(joint, selector, sources), indent=2))


if __name__ == "__main__":
    main()
