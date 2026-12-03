"""Verify the absolute weak mass cap for all common monic cubics."""

from argparse import ArgumentParser
from copy import copy
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import arb, arb_mat, ctx

PINS = (
    ("92e141aff5941111555f8fe5cd93dcdc6185bedf",
     "standalone/ch39-cubic-gauge-torus-range/replay.py",
     "5e3cd927f796938a55abe4db770f59945b3440d9db63bdf8780a66f04e92df94"),
    ("fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
     "replay/ch39-shell-clock-holonomy.py",
     "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"),
    ("987b6b67a8148502f80564f6b235b60e1e407d8a",
     "replay/ch39-cubic-bridge-coupled-light-flow.py",
     "6369704b75761eadfeb01025ed2b4069232e0bfccdf930209287baa4da54a2fe"),
    ("987b6b67a8148502f80564f6b235b60e1e407d8a",
     "replay/ch39-cubic-bridge-light-two-loop.py",
     "dff78b4df132dc546a05939a5ef43f2155a0c78a26c8e3e55dcc985b00c877b6"),
    ("595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed",
     "replay/ch39-shell-zero-mass-hierarchy.py",
     "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4"),
    ("595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed",
     "replay/ch39-locking-scalar-spectrum.py",
     "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
    ("595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed",
     "replay/ch39-locking-coupling-match.py",
     "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1"),
    ("595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed",
     "replay/ch39-weighted-arc-zero-phase.py",
     "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b"),
    ("dd7587830b7c503ea0de44bab3559ddb54503f08",
     "standalone/ch39-finite-cubic-selector/certificate.json",
     "a721543a4413b51b38c8255d6646ac1116f61ec8d57cb09503ce65cbeb5704cd"),
)

CENTER = ("0.3829148918222601554463827330", "-0.3414544857978294058408432059")
RADIUS = "1.001e-9"
CHARGES = (-4, 1, 6)
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH_PATH = "experiments/ch39-omega-research"


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def rational(value):
    f = Fraction(value)
    return arb(f.numerator) / f.denominator


def ticks(ball, places):
    scaled = ball * 10**places
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def matching(flow_source, coefficients, hierarchy, spectrum, weighted):
    phase = weighted["U"]
    numerator, denominator = weighted["response"](3).as_numer_denom()
    positive = weighted["positive_on_unit_interval"]
    positive(denominator**2)
    positive(numerator.diff(phase)*denominator - numerator*denominator.diff(phase))
    eps0, eps1 = (rational(str(numerator.subs(phase, p)/denominator.subs(phase, p)))
                  for p in (0, 1))
    require(0 < eps0 < eps1, "positive increasing reference mass ratio")
    epsilon = eps0.union(eps1)
    _, initial, fit = hierarchy["parameters"]()
    g, v, log_x, g5, g10 = fit(epsilon, arb(1))
    require(rational("7.59e14") < v < rational("7.63e14"), "reference locking window")
    t = (v/1000).log()
    flow = flow_source["LightFlow"](coefficients)
    state = flow.initial
    steps = 512
    for _ in range(steps):
        state = flow.advance(state, t/steps)
    pi = arb.pi()
    measured = [8*pi**2*x for x in state[:3]]
    baseline = [8*pi**2*(x+t*s) for x, s in zip(flow.initial[:3], flow.slope)]
    delta = [current-one_loop for current, one_loop in zip(measured, baseline)]

    idx = spectrum["spectrum"]()[1]
    scalar = [-sum(rational(weight[i])*arb(abs(kind[-1])).log()
                   for kind, weight in idx.items() if kind[-1])/12 for i in range(3)]
    z = (arb(2).sqrt()*g).log()
    heavy = g5*g10/g
    common_vector = rational("7/2")*(5*heavy.log()+5*z+25*g10.log()) - rational("35/6")
    vectors = [common_vector+h*(-rational("7/2")*z+rational("1/6")) for h in (0, 2, 3)]
    boson_and_high = [8*pi**2/g**2+s+v_i for s, v_i in zip(scalar, vectors)]
    weak_budget = measured[1] - boson_and_high[1]
    # Check the absolute weak component against the source's solved one-loop reference.
    weak_budget_reference = -6*(log_x+epsilon.log()) + delta[1]
    require((weak_budget-weak_budget_reference).contains(0), "absolute weak sign cross-check")

    # Check both target equations against the source, including the finite vector terms.
    l_vec = (115, -333, 218)
    w_vec = (5, 3, -8)
    beta, _, _ = coefficients["coefficients"]()
    require(dot(l_vec, beta) == 0 and dot(w_vec, beta) == 67, "light slopes")
    require(sum(l_vec) == sum(w_vec) == 0, "universal vector cancellation")
    indices = [(Fraction(4, 5), 0, Fraction(1, 2)),
               (Fraction(1, 10), Fraction(3, 2), 1),
               (Fraction(3, 5), 0, 0)]
    for row, expected in ((l_vec, (201, -270, 69)), (w_vec, (0, -3, 3))):
        require(tuple(dot(row, col) for col in indices) == expected,
                "representation weights")
    residual = [x-y for x, y in zip(measured, boson_and_high)]
    log_r = -epsilon.log()-dot(l_vec, delta)/804
    d = dot(w_vec, delta)/12
    require((dot(l_vec, residual)+804*log_r).contains(0)
            and (dot(w_vec, residual)-12*d).contains(0), "projected targets")
    require(all((4*pi*x-y).contains(0) for x, y in zip(flow.initial[:3], initial)),
            "common SM input")

    c_over_x = (-3*log_r-69*d/67).exp()
    e_over_x = (-3*log_r-270*d/67).exp()
    return (c_over_x, e_over_x), weak_budget, {
        "reference_locking_v_GeV": ticks(v, 0),
        "g_low_1e-9": ticks(g, 9),
        "target_ratio_1e-6": ticks(log_r.exp(), 6),
        "target_log_mC_over_mE_1e-9": ticks(d, 9),
        "upward_weak_displacement_in_2pi_inverse_alpha_1e-9": ticks(delta[1], 9),
        "absolute_weak_fermion_budget_in_2pi_inverse_alpha_1e-9": ticks(weak_budget, 9),
    }


def joint_root(shell, ratios, center, radius, angles):
    # Differentiate in b by using the same pinned multilinear routine with swapped clock labels.
    swapped = copy(shell)
    swapped.edges = [(i, j, v, u, berry) for i, j, u, v, berry in shell.edges]

    def values(ab):
        return [shell.determinant(q, *ab)[0] for q in CHARGES]

    def jacobian(ab):
        a, b = ab
        da = [shell.determinant(q, a, b, True)[3] for q in CHARGES]
        db = [swapped.determinant(q, b, a, True)[3] for q in CHARGES]
        return arb_mat([[da[j]-k*da[0], db[j]-k*db[0]] for j, k in enumerate(ratios, 1)])

    center_values = values(center)
    residual = arb_mat([[center_values[i]-k*center_values[0]] for i, k in enumerate(ratios, 1)])
    jac_center = jacobian(center)
    preconditioner = arb_mat([[jac_center[i, j].mid() for j in range(2)] for i in range(2)]).inv()
    preconditioner = arb_mat([[preconditioner[i, j].mid() for j in range(2)] for i in range(2)])
    require(not preconditioner.det().contains(0), "invertible point preconditioner")
    center_motion = preconditioner*residual
    identity = arb_mat([[1, 0], [0, 1]])
    box_jacobian = jacobian(angles)
    error = identity-preconditioner*box_jacobian
    row_norms = [sum(abs(error[i, j]).upper() for j in range(2)) for i in range(2)]
    require(all(norm < rational(".003") for norm in row_norms), f"uniform contraction {row_norms}")
    image_radii = [abs(center_motion[i, 0]).upper()+row_norms[i]*radius for i in range(2)]
    require(all(bound < radius for bound in image_radii), "strict image containment")
    root_radius_text = "5e-12"
    root_radius = rational(root_radius_text)
    require(all(bound < root_radius for bound in image_radii), f"narrow certified image {image_radii}")
    root_box = [point+arb(0, root_radius) for point in center]
    fx = shell.determinant(-4, *root_box)[0]
    require(fx < 0, "charge -4 determinant sign")
    signed = [fx, ratios[0]*fx, ratios[1]*fx]
    require(all(value < 0 for value in signed), "full rank for the signed joint branch")
    return root_box, [-value for value in signed], {
        "jacobian_box_1e-12": [[ticks(entry, 12) for entry in row] for row in box_jacobian.tolist()],
        "contraction_row_upper_bounds_1e-9": [ticks(norm, 9)[1] for norm in row_norms],
        "image_displacement_upper_bounds_radian_1e-18": [ticks(r, 18)[1] for r in image_radii],
        "certified_root_radius_radian": root_radius_text,
        "signed_products_1e-21_in_charge_order": [ticks(value, 21) for value in signed],
    }


def differences(shell, charge, angles):
    a, b, _, diff, _ = shell.matrices(charge, *angles)
    a -= 15*shell.identity
    b -= 15*shell.identity
    a2, b2 = a*a, b*b
    return diff, a2-b2, a2*a-b2*b


def inner(left, right):
    return sum((left[i, j].conjugate()*right[i, j]).real for i in range(6) for j in range(6))


def gram_bound(shell, center, radius):
    cells = 4
    subintervals = [[p-radius+2*radius*i/cells for i in range(cells+1)] for p in center]
    bounds = []
    for i, j in product(range(cells), repeat=2):
        angles = [axis[k].union(axis[k+1]) for axis, k in zip(subintervals, (i, j))]
        blocks = [differences(shell, q, angles) for q in (1, 6)]

        def gram(i, j):
            return sum(inner(block[i], block[j]) for block in blocks)/2

        g11, g12, g13, g22, g23, g33 = (gram(i, j) for i in range(3) for j in range(i, 3))
        minor = g11*g22-g12**2
        require(g11 > 0 and minor > 0, "positive leading Gram block")
        schur = g33-(g22*g13**2-2*g12*g13*g23+g11*g23**2)/minor
        bounds.append((g11, minor, schur))

    enclosures = [[min(row[0] for row in entries), max(row[1] for row in entries)]
                  for entries in zip(*(tuple(ticks(ball, 6) for ball in row) for row in bounds))]
    require(enclosures[2][0] > 1_621_149_000 and enclosures[2][1] < 1_621_154_000,
            "Schur enclosure")
    lower_schur = arb(enclosures[2][0])/10**6
    spectral_lower = (lower_schur/6).sqrt()
    require(spectral_lower > rational("16.4"), "all-cubic positive mode")
    return spectral_lower, {
        "cells_per_angle": cells,
        "g11_1e-6": enclosures[0],
        "leading_minor_1e-6": enclosures[1],
        "schur_complement_1e-6": enclosures[2],
        "positive_mode_lower_bound_1e-6": ticks(spectral_lower, 6)[0],
    }


def relative_window(shell, selector, inertia, root_box, products):
    # The selector's coefficients are unshifted. Convert to the A-15I basis.
    scale = 10**selector["coefficient_decimal_places"]
    selected = selector["selector"]

    def coeff(name):
        lo, hi = map(int, selected[name+"_ticks"])
        return (arb(lo)/scale).union(arb(hi)/scale)

    u, v = coeff("u"), coeff("v")
    bounds = []
    for q, signed_product, middle_cap in zip(CHARGES, products, ("2", ".01", "2")):
        d1, d2, d3 = differences(shell, q, root_box)
        matrix = d3+(45+u)*d2+(675+30*u+v)*d1
        max_bound = (inner(matrix, matrix)/2).sqrt()
        middle_bound = rational(middle_cap)
        require(inertia(matrix, middle_bound) == 1, "one positive mode above middle bound")
        min_bound = signed_product/(max_bound*middle_bound)
        require(max_bound < 50 and min_bound > rational("1e-10"), "selector relative window")
        bounds.append({"charge": q, "lambda_min_lower_bound_1e-18": ticks(min_bound, 18)[0],
                       "lambda_max_upper_bound_1e-6": ticks(max_bound, 6)[1]})
    return {"example_free_unit_GeV": 10**13, "spectral_bounds": bounds}


def fetch_inputs(destination):
    for commit, name, digest in PINS:
        with urlopen(f"{RAW}/{commit}/{RESEARCH_PATH}/{name}", timeout=30) as response:
            raw = response.read()
        require(sha256(raw).hexdigest() == digest, f"source digest for fetched {name}")
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(raw)


def certify(inputs):
    paths = [inputs / name for _, name, _ in PINS]
    for path, (_, _, digest) in zip(paths, PINS):
        require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest for {path.name}")
    matrix, graph, flow, coefficients, hierarchy, spectrum = map(run_path, paths[:6])
    weighted = run_path(paths[7])  # The hierarchy loads the checked coupling parser internally.
    selector = json.loads(paths[-1].read_bytes())
    shell = matrix["Shell"](graph)

    ratios, weak, matching_record = matching(flow, coefficients, hierarchy, spectrum, weighted)
    center = list(map(rational, CENTER))
    radius = rational(RADIUS)
    angles = [p+arb(0, radius) for p in center]
    root_box, mass_products, root_record = joint_root(shell, ratios, center, radius, angles)
    mode, gram_record = gram_bound(shell, center, radius)
    # The physical difference equations use moduli. Bound M on any joint
    # root in the full box, including roots with another determinant sign.
    fx = shell.determinant(-4, *angles)[0]
    require(fx < 0, "nonzero X determinant throughout the input box")
    weak_product = (-fx)*ratios[0]
    unit = (-weak/6-weak_product.log()/3).exp()
    require(unit > rational(".225"), "absolute weak common unit")
    physical_lower = unit.lower()*mode
    require(physical_lower > rational("3.69") > (4*arb.pi()).sqrt(), "absolute mass exclusion")
    print(json.dumps({
        "arithmetic": {"flint_precision_bits": 256, "validated_light_steps": 512},
        "charges": CHARGES,
        "center_radian": CENTER,
        "box_radius_radian": RADIUS,
        "reference_phase_interval": [0, 1],
        "pins": {name: {"commit": sha, "sha256": digest} for sha, name, digest in PINS},
        "matching": matching_record,
        "root": root_record,
        "gram": gram_record,
        "absolute_M_over_v_1e-9": ticks(unit, 9),
        "absolute_max_mass_over_v_lower_bound_1e-6": ticks(physical_lower, 6)[0],
        "relative_selector": relative_window(shell, selector, matrix["inertia_shift"],
                                             root_box, mass_products),
    }, indent=2))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="offline directory of exact pinned inputs")
    args = parser.parse_args()
    require(__debug__, "run with assertions enabled for pinned source checks")
    ctx.prec, ctx.threads = 256, 1
    if args.inputs is not None:
        certify(args.inputs)
        return
    with TemporaryDirectory() as directory:
        inputs = Path(directory)
        fetch_inputs(inputs)
        certify(inputs)


if __name__ == "__main__":
    main()
