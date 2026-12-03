"""Certify fitted gauge and local gravity coefficients on three actual zeta ordinates."""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

from flint import acb, arb, arb_mat, ctx

BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
ANCHOR = (
    "dddd962e13793d2321c3d68979c9350863ba709d",
    "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
    "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579",
)
ORDINALS = (1063, 46302, 22999)
HEIGHT_BITS = 80
MP_GEV = "1.22089e19"
CUTOFF_GEV = 50_000_000
# Each sector lists a bracket for the middle and largest positive eigenvalues.
BRACKETS = (
    ((("10.67131", "10.67133"), ("17.13408", "17.13411")),
     (("9.65316", "9.65319"), ("34.04908", "34.04911")),
     ((".13818", ".13820"), ("37.14201", "37.14205"))),
    ((("2.45934", "2.45937"), ("12.12215", "12.12218")),
     (("10.62520", "10.62522"), ("33.94680", "33.94685")),
     (("6.81839", "6.81842"), ("35.72846", "35.72850"))),
    ((("10.67587", "10.67591"), ("16.60053", "16.60056")),
     (("3.17620", "3.17623"), ("18.46079", "18.46082")),
     (("1.82392", "1.82395"), ("40.21205", "40.21208"))),
)


@dataclass
class Atom:
    ordinal: int
    height_ticks: list
    counts: list
    epsilon: arb
    v: arb
    g: arb
    delta: list
    b: arb
    sigma: arb
    determinants: list
    logs: list
    eigenvalues: list
    h_unit: list

    @property
    def split(self):
        return self.logs[2] - self.logs[1] - self.sigma


def load_anchor(pins):
    commit, path, digest = ANCHOR
    if pins is None:
        with urlopen(f"{BASE}/{commit}/{RESEARCH}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (pins / commit / path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch: {commit}:{path}")
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(raw, path, "exec"), namespace)
    return namespace


def ticks(value, scale):
    assert value.is_finite(), value
    return [int((value.lower() * scale).floor().unique_fmpz()),
            int((value.upper() * scale).ceil().unique_fmpz())]


def enc(value, places):
    return ticks(value, 10**places)


def zero_box(ordinal):
    zero, = acb.zeta_zeros(ordinal, 1)
    assert zero.real == arb(1) / 2
    scale = 1 << HEIGHT_BITS
    lo, hi = ticks(zero.imag, scale)
    left, right = arb(lo) / scale, arb(hi) / scale
    assert left < zero.imag < right
    separator_left = left - arb(1) / 8
    separator_right = right + arb(1) / 8
    assert separator_left.is_exact() and separator_right.is_exact() and separator_left > 0
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (separator_left, separator_right)]
    assert counts == [ordinal - 1, ordinal], (ordinal, counts)
    return left.union(right), [lo, hi], counts


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def spectrum(shell, charge, phases, quadratic, linear, brackets, inertia):
    signed_det, a, b = shell.determinant(charge, *phases)
    product = abs(signed_det)
    assert product > 0
    comparison = a**3 - b**3 + quadratic * (a**2 - b**2) + linear * (a - b)
    det = comparison.det()
    assert det.real < 0 and (det + product**2).contains(0)
    larger = []
    for count, pair in zip((2, 1), brackets, strict=True):
        lo, hi = map(arb, pair)
        assert inertia(comparison, lo) == count, (charge, lo)
        assert inertia(comparison, hi) == count - 1, (charge, hi)
        larger.append(lo.union(hi))
    smallest = product / (larger[0] * larger[1])
    assert 0 < smallest < larger[0] < larger[1]
    return product, [smallest, *larger]


def make_atom(ordinal, brackets, gauge, shell, quadratic, linear, charges, inertia, w_form):
    gamma, endpoints, counts = zero_box(ordinal)
    lo, hi = (Fraction(t, 1 << HEIGHT_BITS) for t in endpoints)
    epsilon = gauge.epsilon_at(1 - 2 / (4 * lo**2 + 1)).union(
        gauge.epsilon_at(1 - 2 / (4 * hi**2 + 1))
    )
    g, vectors, time = gauge.high_side(epsilon)
    v = 1000 * time.exp()
    delta = gauge.light_displacement(time)
    b = (4 * arb.pi() / (3 * arb(5).sqrt()) * (v / (arb(MP_GEV) * g))**2
         * (gamma**2 + arb(1823) / 60))
    sigma = dot(w_form, delta) / 12
    theta = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    phases = [(angle - theta[0]) * gamma for angle in theta[1:]]
    pairs = [spectrum(shell, q, phases, quadratic, linear, bracket, inertia)
             for q, bracket in zip(charges, brackets, strict=True)]
    determinants, eigenvalues = map(list, zip(*pairs, strict=True))
    logs = [product.log() / 3 for product in determinants]
    k_unit = [v.log() - ell for ell in logs]
    h_unit = [
        gauge.factor / g**2 + scalar + vector - initial + beta * time - d + 4 * dot(indices, k_unit)
        for scalar, vector, initial, beta, d, indices in zip(
            gauge.scalar, vectors, gauge.initial, gauge.beta, delta,
            zip(*gauge.indices, strict=True), strict=True
        )
    ]
    assert (dot(w_form, h_unit) - 12 * (logs[2] - logs[1] - sigma)).contains(0)
    return Atom(ordinal, endpoints, counts, epsilon, v, g, delta, b, sigma,
                determinants, logs, eigenvalues, h_unit)


def log_units(weights, atoms):
    mean_u1, mean_su2, _ = [dot(weights, row) for row in zip(*(a.h_unit for a in atoms), strict=True)]
    y = mean_su2 / 6
    return (5 * mean_u1 - 14 * y) / 16, y


def physical_masses(atom, units):
    x, y = units
    return [[unit * eigenvalue for eigenvalue in sector]
            for unit, sector in zip((x, y, y), atom.eigenvalues, strict=True)]


def check_heat(atoms, weights, slopes, logs, log_slopes):
    # The entire segment contains the bare fit and a fit with exact total Newton normalization.
    x = (arb(CUTOFF_GEV) / arb(MP_GEV))**2
    from_endpoint = arb(0).union(-x)
    assert all(p + from_endpoint * dp > 0 for p, dp in zip(weights, slopes, strict=True))
    units = [(s + from_endpoint * ds).exp() for s, ds in zip(logs, log_slopes, strict=True)]
    for atom in atoms:
        for masses in physical_masses(atom, units):
            assert all(6 * CUTOFF_GEV < m < (4 * arb.pi()).sqrt() * atom.v for m in masses)
        # The positive scalars have m^2 >= v^2. At g_5=g_10=2g the
        # least massive vector has m^2=(2-sqrt(2))*(2g)^2*v^2.
        assert atom.v > 6 * CUTOFF_GEV
        assert (2 - arb(2).sqrt()).sqrt() * 2 * atom.g * atom.v > 6 * CUTOFF_GEV

    suppression = arb(-36).exp()
    sr = arb(1) / 3 + arb(0, (arb(785) / 6 * suppression).upper())
    s0 = -arb(61) / 2 + arb(0, (433 * suppression).upper())
    assert arb(1) / 4 < sr < arb(1) / 2 and -31 < s0 < -30
    induced = x * sr / (2 * arb.pi())
    assert 0 < induced < x
    # Only the 30 Dirac components change mass along this segment.
    # For a heavy y=m^2/Q^2, y E_1(y) <= exp(-y).
    derivative_bound = x / (2 * arb.pi()) * (
        sum(map(abs, slopes)) / 2 + 20 * sum(map(abs, log_slopes)) * suppression
    )
    assert derivative_bound < 1
    return {
        "common_cutoff_Q_GeV": CUTOFF_GEV,
        "x_Q_squared_over_M_P_squared_ticks_1e-42": enc(x, 42),
        "uniform_S_R_ticks_1e-16": enc(sr, 16),
        "uniform_S_0_ticks_1e-16": enc(s0, 16),
        "uniform_mean_induced_Einstein_ticks_1e-42": enc(induced, 42),
        "bare_mean_minus_one_at_exact_total_Newton_ticks_1e-42": enc(-induced, 42),
        "Lambda_times_G_at_exact_total_Newton_ticks_1e-64": enc(-x**2 * s0 / (4 * arb.pi()), 64),
        "absolute_derivative_mean_induced_Einstein_upper_ticks_1e-42": enc(derivative_bound, 42)[1],
        "comparison_interval_bare_mean": "[1-x,1]",
        "total_Newton_at_bare_fit": "1+mean_induced_Einstein>1",
        "total_Newton_at_unique_retuned_fit": "1",
    }


def atom_certificate(atom, masses):
    return {
        "ordinal": atom.ordinal,
        "full_strip_counts_at_dyadic_outer_separators": atom.counts,
        "height_ticks_2^-80": atom.height_ticks,
        "epsilon_ticks_1e-20": enc(atom.epsilon, 20),
        "v_GeV_ticks_1e-4": enc(atom.v, 4),
        "g_low_ticks_1e-20": enc(atom.g, 20),
        "delta_ticks_1e-15": [enc(d, 15) for d in atom.delta],
        "bare_Einstein_b_ticks_1e-15": enc(atom.b, 15),
        "sigma_ticks_1e-15": enc(atom.sigma, 15),
        "split_residual_ticks_1e-15": enc(atom.split, 15),
        "absolute_Krylov_determinants_ticks_1e-15": [enc(d, 15) for d in atom.determinants],
        "unit_positive_eigenvalues_ticks_1e-12": [
            [enc(e, 12) for e in sector] for sector in atom.eigenvalues
        ],
        "masses_GeV": [[enc(m, 0) for m in sector] for sector in masses],
        "mass_over_v_ticks_1e-8": [[enc(m / atom.v, 8) for m in sector] for sector in masses],
    }


def certify(pins):
    anchor = load_anchor(pins)
    load = anchor["load"]
    joint = load(anchor["JOINT"], pins)
    sources = {key: load(pin, pins) for key, pin in joint["PINS"].items()}
    selector = load(anchor["SELECTOR"], pins)
    gauge, shell = joint["Gauge"](sources), joint["Cubic"](sources).shell
    _, quadratic, linear = anchor["fixed_cubic"](selector, sources["graph"], shell)
    charges, inertia, w_form = anchor["CHARGES"], sources["shell"]["inertia_shift"], joint["W"]
    assert charges == (-4, 6, 1) and w_form == (5, 3, -8)
    direction_x = [4 * entry for entry in gauge.indices[0]]
    direction_y = [4 * (e + c) for e, c in zip(*gauge.indices[1:], strict=True)]
    for direction, expected in ((direction_x, ("16/5", "0", "2")),
                                (direction_y, ("14/5", "6", "4"))):
        assert all(ball.overlaps(gauge.real(value))
                   for ball, value in zip(direction, expected, strict=True))
        assert dot(w_form, direction).contains(0)
    atoms = [make_atom(n, bracket, gauge, shell, quadratic, linear, charges, inertia, w_form)
             for n, bracket in zip(ORDINALS, BRACKETS, strict=True)]
    system = arb_mat([[1] * 3, [a.b for a in atoms], [a.split for a in atoms]])
    determinant = system.det()
    assert determinant > 0
    weights = system.solve(arb_mat([[1], [1], [0]])).entries()
    slopes = system.solve(arb_mat([[0], [1], [0]])).entries()
    assert all(0 < p < 1 for p in weights)
    logs = log_units(weights, atoms)
    log_slopes = log_units(slopes, atoms)
    units = [s.exp() for s in logs]
    assert units[0] > units[1] > 0
    residuals = [
        dot(weights, row) - ux * logs[0] - uy * logs[1]
        for row, ux, uy in zip(zip(*(a.h_unit for a in atoms), strict=True),
                               direction_x, direction_y, strict=True)
    ]
    assert all(residual.contains(0) and abs(residual) < arb("1e-14") for residual in residuals)
    heat = check_heat(atoms, weights, slopes, logs, log_slopes)
    return {
        "evidence": "conditional written proof and directed Arb certificate",
        "precision_bits": ctx.prec,
        "model_Planck_mass_GeV": MP_GEV,
        "charge_order_X_E_C": list(charges),
        "gauge_order": ["GUT_U1", "SU2", "SU3"],
        "selector_quadratic_linear_ticks_1e-25": [enc(c, 25) for c in (quadratic, linear)],
        "weight_system_determinant_ticks_1e-13": enc(determinant, 13),
        "weights_ticks_1e-15": [enc(p, 15) for p in weights],
        "S_X_S_Y_GeV_ticks_1e-3": [enc(s, 3) for s in units],
        "S_X_over_S_Y_ticks_1e-12": enc(units[0] / units[1], 12),
        "mean_bare_Einstein_exact": 1,
        "mean_gauge_residual_exact": [0, 0, 0],
        "mean_gauge_residual_interval_ticks_1e-16": [enc(r, 16) for r in residuals],
        "atoms": [atom_certificate(a, physical_masses(a, units)) for a in atoms],
        "local_proper_time": heat,
        "original_unification_questions_solved": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs at <commit>/<research-relative path>")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 224, 1
    print(json.dumps(certify(args.pins), indent=2))


if __name__ == "__main__":
    main()
