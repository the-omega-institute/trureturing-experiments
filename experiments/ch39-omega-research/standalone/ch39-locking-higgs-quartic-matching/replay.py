"""Compute the one-loop locking threshold and enclose the fixed light SM flow."""

import argparse
import hashlib
import json
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np
import sympy as sp
from flint import acb, arb, arb_series, ctx, fmpz_mat, fmpz_poly


REPO = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
ROOT = "experiments/ch39-omega-research"
SHELL = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
QUADRATIC = "42dce4188795cff2f6fdc6fb4a15ff2d05a6844d"
PINS = {
    "ch39-locking-scalar-spectrum.py": (SHELL, "replay/ch39-locking-scalar-spectrum.py",
        "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
    "ch39-locking-coupling-match.py": (SHELL, "replay/ch39-locking-coupling-match.py",
        "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1"),
    "ch39-shell-zero-mass-hierarchy.py": (SHELL, "replay/ch39-shell-zero-mass-hierarchy.py",
        "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4"),
    "ch39-weighted-arc-zero-phase.py": (SHELL, "replay/ch39-weighted-arc-zero-phase.py",
        "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b"),
    "quadratic-certificate.json": (QUADRATIC, "standalone/ch39-locking-bosonic-doublet-threshold/certificate.json",
        "9d963620bd9658ee188368a17a27eb06e9bcdf726146ae60b3150bd0de94e1fd"),
}


def real(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def hull(*values):
    result, *rest = values
    for value in rest:
        result = result.union(value)
    return result


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def load_sources(directory, download):
    for name, (revision, path, digest) in PINS.items():
        local = directory / name
        if download:
            with urlopen(f"{REPO}/{revision}/{ROOT}/{path}", timeout=20) as response:
                data = response.read()
        else:
            data = local.read_bytes()
        assert hashlib.sha256(data).hexdigest() == digest, name
        if download:
            local.write_bytes(data)


def scalar_pencil():
    """Integer residual maps in the two realifications of the pinned Hessian."""
    pairs = list(combinations(range(5), 2))
    color = np.diag([int(j < 3) for i, j in pairs])
    other = np.eye(10, dtype=int) - color
    wedge = np.zeros((5, 10, 5), dtype=int)
    for row, (i, j) in enumerate(pairs):
        wedge[j, row, i], wedge[i, row, j] = 1, -1
    background = sum(k.T @ color @ k for k in wedge)
    assert np.array_equal(background, np.diag([2, 2, 2, 0, 0]))
    color_portal = np.concatenate([color @ k[:, :3] for k in wedge])
    weak_portal, real_columns, imag_columns = [], [], []
    for field, row, column in product(range(2), range(10), range(10)):
        u, z = np.zeros((2, 10, 10), dtype=int)
        (u if field == 0 else z)[row, column] = 1
        weak_portal.append(np.concatenate([u @ k[:, 3] for k in wedge]))
        for sign, columns in ((1, real_columns), (-1, imag_columns)):
            d = color @ u + sign * u.T @ color
            dt = sum(k.T @ d @ k for k in wedge)
            residuals = [d + z.T @ other * sign + other @ z,
                         u @ other + sign * color @ z.T,
                         sign * u.T @ other + color @ z,
                         np.array([d.trace()])]
            residuals.extend(u @ k @ (background - 2*np.eye(5, dtype=int)) + color @ k @ dt
                             for k in wedge)
            columns.append(np.concatenate([entry.ravel() for entry in residuals]))
    weak_portal = np.column_stack(weak_portal)
    b2 = weak_portal.T @ weak_portal
    c2 = weak_portal.T @ color_portal
    support = np.flatnonzero(b2.diagonal()).tolist()
    assert len(support) == 40 and np.array_equal(
        b2, np.diag([int(i in support) for i in range(200)]))
    assert np.array_equal(b2 @ c2, c2)
    assert np.array_equal(c2.T @ c2, 2*np.eye(3, dtype=int))
    blocks = []
    for columns in (real_columns, imag_columns):
        j = np.column_stack(columns)
        blocks.append(fmpz_mat((j.T @ j).tolist()))
    return blocks, support, fmpz_mat(c2.tolist())


def scalar_quartic():
    z = fmpz_poly([0, 1])
    positive = z*z - 10*z + 12
    for mass in (2, 4, 6, 10, 12, 48):
        positive *= z - mass
    polynomial = z * positive
    denominator = (z - 1) * polynomial
    blocks, support, c2 = scalar_pencil()
    b2 = fmpz_mat(200, 200)
    for i in support:
        b2[i, i] = 1
    c_square = c2 * c2.transpose()
    identity = fmpz_mat([[int(i == j) for j in range(200)] for i in range(200)])
    numerator = fmpz_poly()
    kernel_size = 0
    for block in blocks:
        # Q(z) = p(z)(z I - A)^(-1), evaluated by matrix Horner division.
        current = identity
        descending = []
        for coefficient in reversed(polynomial.coeffs()[:-1]):
            descending.append(current)
            current = block * current + coefficient * identity
        assert current == fmpz_mat(200, 200)
        resolvent_numerators = descending[::-1]
        kernel = resolvent_numerators[0]
        assert (2*b2 - c_square) * kernel == fmpz_mat(200, 200)
        kernel_size += Fraction(int(trace(kernel)), int(positive[0]))
        restricted = [[fmpz_poly([matrix[i, j] for matrix in resolvent_numerators])
                       for j in support] for i in support]
        # Multiply by 4E(z)(z-1) on the right, where E is the Schur insertion.
        worked = [[2*(z - 1)*row[j] + sum(row[k]*c_square[index, other]
                                          for k, index in enumerate(support)
                                          if c_square[index, other])
                   for j, other in enumerate(support)] for row in restricted]
        numerator += sum(worked[i][j]*worked[j][i] for i, j in product(range(40), repeat=2))
    assert kernel_size == 112
    assert not numerator[0]  # the double pole at zero cancels
    assert numerator[2*denominator.degree()-2] == 16*20
    radical = arb(13).sqrt()
    masses = [arb(s) for s in (1, 2, 4, 6, 10, 12, 48)] + [5-radical, 5+radical]
    residues = []
    for mass in masses:
        first = denominator.derivative()(mass)
        double = numerator(mass)/(16*first**2)
        single = (numerator.derivative()(mass)
                  - numerator(mass)*denominator.derivative().derivative()(mass)/first)/(16*first**2)
        residues.append((mass, double, single))
    assert (sum(d + s*c for s, d, c in residues) - 20).contains(0)
    result = sum(2*d*s.log() + 2*c*s*(s.log()-1) for s, d, c in residues)
    return result/(128*arb.pi()**2), numerator, denominator


def vector_norms():
    """Verify the two source sectors and their squared insertion traces."""
    generators = []
    for i, j in combinations(range(5), 2):
        first, second = sp.zeros(5), sp.zeros(5)
        first[i, j] = first[j, i] = sp.Rational(1, 2)
        second[i, j], second[j, i] = -sp.I/2, sp.I/2
        generators.extend([(first, i < 3 <= j), (second, i < 3 <= j)])
    for j in range(1, 5):
        generator = sp.diag(*([1]*j + [-j] + [0]*(4-j)))/sp.sqrt(2*j*(j+1))
        generators.append((generator, False))
    weak = sp.eye(5)[:, 3]
    insertion = sp.Matrix(24, 24, lambda i, j: sp.simplify(
        (weak.T*(generators[i][0]*generators[j][0]
                 + generators[j][0]*generators[i][0])*weak)[0]))
    groups = [[i for i, (_, mixed) in enumerate(generators) if mixed == kind]
              for kind in (False, True)]
    assert insertion.extract(*groups).is_zero_matrix
    unbroken, mixed = (insertion.extract(ids, ids) for ids in groups)
    characteristic = unbroken.charpoly()
    z = characteristic.gen
    assert sp.expand(characteristic.as_expr()
                     - z**9*(z-sp.Rational(1, 2))**2*(z-sp.Rational(4, 5))) == 0
    assert (sp.trace(unbroken), sp.trace(mixed)) == (sp.Rational(9, 5), 3)
    norms = tuple(Fraction(sp.trace(block**2)) for block in (unbroken, mixed))
    assert norms == (Fraction(57, 50), Fraction(3, 2))
    return tuple(map(real, norms))


def vector_threshold(g, norms):
    """Equal high gauge couplings. Include positive-zero pairs, omit zero-zero."""
    g2 = g*g
    radical = arb(2).sqrt()
    sectors = [((4*g2, real("3/4")), (arb(0), real("1/4"))),
               (((2+radical)*g2, (1+1/radical)/2),
                ((2-radical)*g2, (1-1/radical)/2))]

    def derivative(mass):
        if mass.is_zero():
            return arb(0)
        return 2*mass*(mass.log()-real("1/3"))

    quartic, quadratic = arb(0), arb(0)
    for norm, weight, entries in zip(norms, map(real, ("9/5", 3)), sectors):
        (heavy, p), (other, q) = entries
        divided = (derivative(heavy) - derivative(other))/(heavy - other)
        diagonal = 2*p*p*(heavy.log()+real("2/3"))
        quadratic += weight*(p*derivative(heavy)+q*derivative(other))
        if not other.is_zero():
            diagonal += 2*q*q*(other.log()+real("2/3"))
        quartic += norm*(diagonal + 2*p*q*divided)
    pi = arb.pi()
    quartic *= 3*g2*g2/(128*pi*pi)
    quadratic *= 3*g2/(64*pi*pi)
    soft_trace = g2*g2*norms[0]/16
    vector_slope = -3*(g2*g2*sum(norms)-soft_trace)/(32*pi*pi)
    return quartic, quadratic, vector_slope, soft_trace


class SMFlow:
    """Independent series recurrences in the ordinary hypercharge convention."""

    def __init__(self):
        self.loop = 16*arb.pi()**2
        self.b = tuple(map(real, ("41/6", "-19/6", -7)))
        self.gauge = [tuple(map(real, row)) for row in (
            ("199/18", "9/2", "44/3"), ("3/2", "35/6", 12), ("11/6", "9/2", -26))]
        self.fermion = [tuple(map(real, row)) for row in (
            ("17/6", "5/6", "5/2"), ("3/2", "3/2", "1/2"), (2, 2, 0))]
        self.yukawa = [tuple(map(real, row)) for row in (
            ("17/12", "9/4", 8), ("5/12", "9/4", 8), ("15/4", "9/4", 0))]
        self.initial = [real("5/3")/real(".467453")**2, 1/real(".63811")**2,
                        1/real("1.0583")**2]
        self.initial.extend(real(y)**2 for y in (".8616", ".01401", ".010101"))

    def rhs(self, state, bridge):
        gy, gw, gs = [1/z for z in state[:3]]
        top, bottom, tau = state[3:6]
        squared = (gy, gw, gs)
        ys = (top, bottom, tau)
        total = 3*(top+bottom)+tau
        # With the optional bridge, add only its one-loop pure-gauge terms.
        gauge = [-2/self.loop*(b + shift
                  + sum(a*g for a, g in zip(gauges, squared))/self.loop
                  - sum(d*y for d, y in zip(fermions, ys))/self.loop)
                 for b, shift, gauges, fermions
                 in zip(self.b, bridge, self.gauge, self.fermion)]
        yukawa = [2*y/self.loop*(self_term
                  - sum(a*g for a, g in zip(row, squared)))
                  for y, self_term, row in zip(ys, (
                      total + real("3/2")*(top-bottom),
                      total + real("3/2")*(bottom-top), total + real("3/2")*tau), self.yukawa)]
        linear = 4*total-9*gw-3*gy
        constant = real("3/8")*(2*gw*gw+(gw+gy)*(gw+gy))-6*(top*top+bottom*bottom)-2*tau*tau
        quartic = [(24*value*value+linear*value+constant)/self.loop for value in state[6:]]
        return gauge+yukawa+quartic

    def jets(self, state, bridge, degree):
        coefficients = [[value] for value in state]
        for order in range(degree):
            series = [arb_series(row, prec=order+1) for row in coefficients]
            for row, derivative in zip(coefficients, self.rhs(series, bridge)):
                row.append(derivative[order]/(order+1))
        return coefficients

    def advance(self, state, step, bridge):
        padding = real(".04")
        box = [value+arb(0, padding) for value in state]
        assert all(value > 0 for value in box[:3])
        rates = self.rhs(box, bridge)
        assert all(abs(step*rate) < padding for rate in rates)
        span = hull(arb(0), step)
        tube = [value+span*rate for value, rate in zip(state, rates)]
        remainders = [row[-1] for row in self.jets(tube, bridge, 6)]
        result = []
        for row, value in zip(self.jets(state, bridge, 5), remainders):
            for coefficient in reversed(row):
                value = coefficient + step*value
            result.append(value)
        return result, tube

    def run(self, state, start, end, bridge=(0, 0, 0)):
        elapsed = (end/start).log()
        count = max(1, int(abs(elapsed).upper().ceil().unique_fmpz())*16)
        step = elapsed/count
        bounds = None
        for _ in range(count):
            state, tube = self.advance(state, step, bridge)
            quartic = hull(*tube[6:]) if len(tube) > 6 else None
            if quartic is not None:
                bounds = quartic if bounds is None else hull(bounds, quartic)
        return state, bounds


def bounds(value, places=13):
    scale = 10**places
    scaled = value*scale
    lo = int(scaled.lower().floor().unique_fmpz())
    hi = int(scaled.upper().ceil().unique_fmpz())

    def decimal(integer):
        sign = "-" if integer < 0 else ""
        integer = abs(integer)
        return f"{sign}{integer//scale}.{integer%scale:0{places}d}"

    return [decimal(lo), decimal(hi)]


def require_inside(value, lower, upper):
    assert real(lower) < value < real(upper), (lower, value, upper)


def evaluate(directory):
    quadratic = json.loads((directory/"quadratic-certificate.json").read_text())
    cubic = run_path(str(directory/"ch39-weighted-arc-zero-phase.py"))
    matching = run_path(str(directory/"ch39-shell-zero-mass-hierarchy.py"))
    cubic["graph_blocks"]()
    num, den = sp.fraction(cubic["response"](3))
    polynomial_variable = cubic["U"]
    cubic["positive_on_unit_interval"](num.diff(polynomial_variable)*den-num*den.diff(polynomial_variable))
    _, _, fit = matching["parameters"]()
    value_at = cubic["evaluated"]

    def mass_ratio(u):
        return value_at(num, u)/value_at(den, u)

    scalar, numerator, denominator = scalar_quartic()
    norms = vector_norms()
    scalar_mass = arb(quadratic["scalar_at_v"])
    scalar_mass_slope = 283/(16*arb.pi()**2)
    scalar_slope = -20/(32*arb.pi()**2)
    fit_window = fit(hull(mass_ratio(arb(0)), mass_ratio(arb(1))), arb(1))
    # Use the already published enclosing rectangle, including its endpoints.
    assert real(".618") < fit_window[0] < real(".621")
    assert arb(759000000000000) < fit_window[1] < arb(763000000000000)
    assert real("1.33") < fit_window[2].exp() < real("1.35")
    g_window = hull(real("1.236"), real("1.242"))

    def threshold(g):
        vector, vector_mass, vector_slope, soft = vector_threshold(g, norms)
        at_v = scalar+vector
        slope = scalar_slope+vector_slope
        mass = scalar_mass+vector_mass
        mass_slope = scalar_mass_slope+27*g**4/(10*arb.pi()**2)
        log_root = mass/mass_slope
        return vector, at_v, slope, mass, mass_slope, log_root, soft

    rows = []
    for previous in quadratic["samples"]:
        index = previous["index"]
        zero = acb.zeta_zero(index)
        assert zero.real == real("1/2") and zero.imag > 0
        epsilon = mass_ratio(1-1/(2*(zero.imag**2+real("1/4"))))
        _, v, log_x, g, g10 = fit(epsilon, arb(1))
        assert (g-g10).contains(0)
        vector, quartic_v, slope, mass, mass_slope, log_root, soft = threshold(g)
        # Allow rounding of the printed upstream decimal balls.
        for value, name in ((g, "g5"), (v, "v_GeV"), (mass, "combined_at_v"),
                            (mass_slope, "minus_log_slope"), (log_root.exp(), "zero_mu_over_v"),
                            (slope-3*soft/(32*arb.pi()**2), "quartic_explicit_log_slope")):
            assert value.overlaps(arb(previous[name])), (index, name)
        require_inside(quartic_v, ".12037069439884", ".12037069439887")
        y_mass = v*log_x.exp()*epsilon
        require_inside(y_mass, "4.68e10", "4.70e10")
        rows.append(dict(index=index, v_GeV=bounds(v, 6), lighter_Dirac_mass_GeV=bounds(y_mass, 5),
                         vector_at_v=bounds(vector), bosonic_at_v=bounds(quartic_v),
                         scalar_log_slope=bounds(scalar_slope),
                         hard_vector_log_slope=bounds(slope-scalar_slope),
                         light_vector_trace=bounds(soft), hard_log_slope=bounds(slope),
                         mass_zero_over_v=bounds(log_root.exp()), mass_zero_GeV=bounds(v*log_root.exp(), 3),
                         hard_at_mass_zero=bounds(quartic_v+slope*log_root)))

    sm = SMFlow()
    weak_scale = real("173.34")
    tev = arb(1000)
    weak, _ = sm.run(sm.initial, tev, weak_scale)
    starting = weak + list(map(real, (".125", ".128", ".12604")))
    at_tev, _ = sm.run(starting, weak_scale, tev)
    assert all(x.contains(y) for x, y in zip(at_tev[:6], sm.initial))
    require_inside(hull(*at_tev[6:8]), ".093126798543", ".099073148592")
    # Reset the comparison gauges and Yukawas to their exact 1 TeV inputs.
    at_tev = sm.initial+at_tev[6:]

    def comparison_flow(at_tev, g, scale_box, small_mass_band):
        vector, at_v, slope, mass, mass_slope, log_root, soft = threshold(g)
        require_inside(mass, "1.3", "1.5")
        # q = m_H^2 / v^2 at fixed zero high mass. Cover also |m_H^2| <= 10^6 GeV^2.
        radius = arb(0, 10**6/(scale_box.lower()**2*mass_slope.lower())) if small_mass_band else arb(0)
        root_logs = log_root+radius
        hard_root = at_v+slope*root_logs
        root_scales = scale_box*root_logs.exp()

        def evolve_window(starting_state, start, scales, shift=(0, 0, 0)):
            lower, upper = scales.lower(), scales.upper()
            lower_state, _ = sm.run(starting_state, start, lower, shift)
            _, cover = sm.run(lower_state, lower, upper, shift)
            return cover

        low_v = evolve_window(at_tev, tev, scale_box)
        low_root = evolve_window(at_tev, tev, root_scales)
        residual_v, residual_root = at_v-low_v, hard_root-low_root
        require_inside(residual_v, ".1483", ".1545")
        require_inside(residual_root, ".0806", ".0883")
        return {
            "v_GeV": bounds(scale_box, 1), "g5_equal_g10": bounds(g, 9),
            "lambda_SM_at_v": bounds(low_v, 10), "hard_at_v": bounds(at_v, 10),
            "hard_minus_SM_at_v": bounds(residual_v, 10),
            "leading_high_quartic_needed_at_v": bounds(-residual_v, 10),
            "hard_mass_at_v_over_v_squared": bounds(mass, 10),
            "mass_zero_scale_over_v": bounds(root_logs.exp(), 10),
            "mass_zero_scale_GeV": bounds(root_scales, 1),
            "lambda_SM_at_mass_zero_scale": bounds(low_root, 10),
            "hard_at_mass_zero_scale": bounds(hard_root, 10),
            "hard_minus_SM_at_mass_zero_scale": bounds(residual_root, 10),
            "leading_high_quartic_needed_at_mass_zero_scale": bounds(-residual_root, 10),
        }

    windows = {
        "six_actual_zeros": comparison_flow(at_tev, hull(real("1.2392804592415496"), real("1.2392804592415497")),
                                            hull(arb(760578745020976), arb(760578745020977)), False),
        "full_pinned_matching_window": comparison_flow(at_tev, g_window,
            hull(arb(759000000000000), arb(763000000000000)), True),
    }
    # At its common mass the bridge has no direct one-loop Higgs determinant
    # in this benchmark. Isolate its leading effect through the gauge running.
    bridge_mass = real("46881560681.8042")
    bridge = [4*real(c+e) for c, e in zip(
        (Fraction(1, 6), Fraction(3, 2), 1), (1, 0, 0))]
    assert (bridge[0] - real("14/3")).contains(0) and bridge[1:] == [6, 4]
    at_bridge, _ = sm.run(at_tev, tev, bridge_mass)
    v_sample = real("760578745020976.53")
    zero_sample = real("1327838021695936.59")
    at_v, _ = sm.run(at_bridge, bridge_mass, v_sample, bridge)
    at_zero, _ = sm.run(at_v, v_sample, zero_sample, bridge)
    bridge_readout = {
        "shift_in_b_GUT_normalization": ["14/5", "6", "4"],
        "mu_D_GeV": "46881560681.8042",
        "lambda_at_mu_D": bounds(hull(*at_bridge[6:8])),
        "lambda_at_v": bounds(hull(*at_v[6:8])),
        "lambda_at_mass_zero": bounds(hull(*at_zero[6:8])),
        "delta_inverse_alpha_GUT_one_loop_at_v":
            [bounds(-real(delta)*(v_sample/bridge_mass).log()/(2*arb.pi())) for delta in ("14/5", 6, 4)],
    }
    return {
        "scheme": "Landau gauge MSbar bosonic potential; light SM running in MSbar",
        "scalar_hard_at_v": bounds(scalar, 15),
        "scalar_resolvent_numerator_ascending": [int(c) for c in numerator.coeffs()],
        "scalar_resolvent_denominator_before_squaring_ascending": [int(c) for c in denominator.coeffs()],
        "lambda_at_173_34_GeV": [".125", ".128"],
        "lambda_at_1_TeV_endpoints": [bounds(x) for x in at_tev[6:8]],
        "lambda_at_1_TeV_from_reference_point_12604": bounds(at_tev[8]),
        "samples": rows, "comparisons": windows, "bridge_gauge_only_diagnostic": bridge_readout,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    ctx.prec = 192
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="use local copies of the five hash-pinned sources")
    args = parser.parse_args()
    if args.pins:
        load_sources(args.pins, False)
        result = evaluate(args.pins)
    else:
        with TemporaryDirectory() as directory:
            directory = Path(directory)
            load_sources(directory, True)
            result = evaluate(directory)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
