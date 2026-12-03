"""Directed interval certificate for the full-character cubic split gauge ratio."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
CHARGES = (-4, 6, 1)
REPRESENTATIVES = (0, 1, 6, 9, 10, 11)
CENTRAL = 2
A_LEFT = "-2.676275"
A_RIGHT = "-2.6762747"
B_CENTER = "0.5"
B_RADIUS = "0.0000000001"
DENSITY_BOX_RADIUS = "0.0000000000000000001"
DENSITY_BOXES = (
    ("-2.676274807329656", "7686.9", "7687.1"),
    ("-2.676274800897508", "21698.46", "21698.51"),
)
HASHES = (
    "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "41185eca1d66c95fb548b11297af44943c744bb97253826257e1f013e895b93f",
    "6369704b75761eadfeb01025ed2b4069232e0bfccdf930209287baa4da54a2fe",
    "dff78b4df132dc546a05939a5ef43f2155a0c78a26c8e3e55dcc985b00c877b6",
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    f = Fraction(value)
    return arb(f.numerator) / f.denominator


def checked_source(path, digest):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == digest, f"source digest for {path.name}")
    return raw


def module(path, raw):
    namespace = {"__name__": "_fixed_source", "__file__": str(path)}
    exec(compile(raw, str(path), "exec"), namespace)
    return namespace


def adjoint(matrix):
    return matrix.conjugate().transpose()


def describe(value, denominator):
    scaled = value * denominator
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def small_determinant(columns):
    # Expand along the first column e, whose only nonzero entry is in row 2.
    # The remaining Leibniz sum works even when the interval contains a root.
    rows = [row for row in range(6) if row != CENTRAL]
    result = acb(0)
    for perm in permutations(range(5)):
        inversions = sum(perm[i] > perm[j] for i in range(5) for j in range(i + 1, 5))
        term = acb((-1)**(CENTRAL + inversions))
        for col, row in enumerate(perm, start=1):
            term *= columns[col][rows[row], 0]
        result += term
    return result


class Shell:
    def __init__(self, graph):
        sites, edges, _ = graph["build"]()
        addresses = {site: i for i, site in enumerate(sites)}
        rotation = [addresses[y, z, x] for x, y, z in sites]
        reflection = [addresses[y, x, z] for x, y, z in sites]
        require(len(sites) == 19 and len(edges) == 270, "shell size")
        self.sqrt3 = arb(3).sqrt()
        omega = acb(-1, self.sqrt3) / 2
        self.phase = acb(self.sqrt3, -1) / 2
        self.basis = acb_mat(19, 6)
        orbits = []
        for col, i in enumerate(REPRESENTATIVES):
            orbit = (i, rotation[i], rotation[rotation[i]])
            require(len(set(orbit)) == 3 and rotation[orbit[2]] == i, "orbit")
            orbits.append(orbit)
            for index, row in enumerate(orbit):
                self.basis[row, col] = omega**(-index) / self.sqrt3
        orbit_of = {i: col for col, orbit in enumerate(orbits) for i in orbit}
        pole, = set(range(19)) - set(orbit_of)
        require(sites[pole] == (17, 17, 17), "grounded pole")
        self.orbits = [[list(sites[i]) for i in orbit] for orbit in orbits]
        self.reflection = reflection
        require([reflection[orbit[0]] for orbit in orbits]
                == [orbits[1][2], orbits[0][2], orbits[2][0],
                    orbits[4][2], orbits[3][2], orbits[5][0]], "T phases")
        self.edges = []
        self.degrees = Counter(i for i, _ in edges)
        clock_edges = Counter()
        for (i, j), (a, b, (u, v)) in edges.items():
            require(edges[rotation[i], rotation[j]] == (a, b, (u, v)), "rotation covariance")
            require(edges[reflection[i], reflection[j]] == (a, b, (u, -v)),
                    "reflection covariance")
            if i == pole or j == pole:
                require(a == b == v == 0 and u > 0, "pole frame")
                continue
            if a > 0 or b > 0:
                clock_edges[orbit_of[i], orbit_of[j], a, b] += 1
            berry = acb(u, self.sqrt3 * v) / arb(u*u + 3*v*v).sqrt()
            self.edges.append((i, j, a, b, berry))
        require(clock_edges == {(i, CENTRAL, a, b): 3
                                for i in (0, 1) for a, b in ((1, 0), (0, 1))},
                "clock edges on the common orbit")
        self.e = acb_mat(6, 1)
        self.e[CENTRAL, 0] = 1
        self.identity = acb_mat([[int(i == j) for j in range(6)] for i in range(6)])

    def t_real_frame(self):
        omega = acb(-1, self.sqrt3) / 2
        imaginary = acb(0, 1)
        inv_sqrt2 = 1 / arb(2).sqrt()
        frame = acb_mat(6, 6)
        for i, j in ((0, 1), (3, 4)):
            frame[i, i] = inv_sqrt2
            frame[i, j] = imaginary * inv_sqrt2
            frame[j, i] = omega**2 * inv_sqrt2
            frame[j, j] = -imaginary * frame[j, i]
        frame[2, 2] = frame[5, 5] = 1
        return frame

    def matrices(self, q, a, b):
        plus = acb_mat(19, 19)
        minus = acb_mat(19, 19)
        plus_da = acb_mat(19, 19)
        diff = acb_mat(19, 19)
        diff_da = acb_mat(19, 19)
        for i, degree in self.degrees.items():
            plus[i, i] = minus[i, i] = degree
        for i, j, u, v, berry in self.edges:
            phase = acb(0, q*(u*a + v*b)).exp()
            weight = -berry**q
            plus[j, i] = weight * phase
            minus[j, i] = weight * phase.conjugate()
            plus_da[j, i] = plus[j, i] * acb(0, q*u)
            diff[j, i] = weight * acb(0, 2*phase.imag)
            diff_da[j, i] = weight * acb(0, 2*q*u*phase.real)
        basis_h = adjoint(self.basis)
        return [basis_h * matrix * self.basis
                for matrix in (plus, minus, plus_da, diff, diff_da)]

    def determinant(self, q, a, b, derivative=False):
        A, B, A_da, diff, diff_da = self.matrices(q, a, b)
        # Common scalar shift is a unit triangular change of Krylov columns.
        shifted = A - 15*self.identity
        d = diff*self.e
        d_da = diff_da*self.e
        columns = [self.e, d]
        rates = [acb_mat(6, 1), d_da]
        for k in range(4):
            columns.append(shifted*columns[k])
            rates.append(A_da*columns[k] + shifted*rates[k])
        value = small_determinant(columns) * self.phase
        require(value.imag.contains(0), "signed determinant reality cross-check")
        result = (value.real, A, B)
        if derivative:
            rate = sum(small_determinant(columns[:i] + [rates[i]] + columns[i+1:])
                       for i in range(1, 6)) * self.phase
            require(rate.imag.contains(0), "signed derivative reality cross-check")
            return (*result, rate.real)
        return result


def pfaffian(matrix, indices):
    if not indices:
        return arb(1)
    return sum((-1)**(k+1) * matrix[indices[0], indices[k]].real
               * pfaffian(matrix, indices[1:k] + indices[k+1:])
               for k in range(1, len(indices)))


def inertia_shift(matrix, shift):
    # Hermitian Schur congruence gives the inertia from the real pivot signs.
    size = matrix.nrows()
    entries = [[matrix[i, j] - (shift if i == j else 0) for j in range(size)]
               for i in range(size)]
    positive = 0
    for k in range(size):
        pivot = entries[k][k].real
        require(pivot > 0 or pivot < 0, f"Schur pivot {k} at shift {shift}")
        positive += int(pivot > 0)
        for i in range(k+1, size):
            for j in range(k+1, size):
                entries[i][j] -= entries[i][k] * entries[k][j] / pivot
    return positive


def ratio(values):
    x, e, c = (abs(v).root(3) for v in values)
    return x * ((23*e.log() - 90*c.log())/67).exp()


def gauge_data(benchmark, flow_source, flow_inputs):
    bounds = benchmark["bounds"]
    one_loop = [arb(t)/10**9 for t in bounds["fixed_cubic_target_mass_ratio"]]
    endpoints = bounds["light_displacement_at_matching_endpoints"]
    light_delta = (arb(endpoints[0][0])/10**13).union(arb(endpoints[1][1])/10**13)
    light_target = one_loop[0].union(one_loop[1])*(-arb.pi()*light_delta/2).exp()
    require(arb(7686) < light_target < arb(7688), "coupled-light target")

    flow = flow_source["LightFlow"](flow_inputs)
    lower, upper = [(arb(v)/1000).log() for v in bounds["matching_window_GeV"]]
    step = lower / 256
    state = flow.initial
    for _ in range(256):
        state = flow.advance(state, step)
    # Applying the Taylor enclosure with a time interval covers the entire window.
    window_step = arb(0).union(upper - lower)
    state = flow.advance(state, window_step)
    one_loop_state = [x+(lower+window_step)*f for x, f in zip(flow.initial[:3], flow.slope)]
    delta_w = 8*arb.pi()**2*sum(w*(x-y) for w, x, y in zip((5, 3, -8), state, one_loop_state))
    require(arb(-40) < delta_w < arb(40), "orthogonal light displacement")
    return light_target, delta_w


def certify(shell, benchmark, flow_source, flow_inputs):
    left, right = map(rational, (A_LEFT, A_RIGHT))
    b = rational(B_CENTER)
    a_box = left.union(right)
    b_box = b + arb(0, B_RADIUS)
    _, A, B, rate = shell.determinant(1, a_box, b_box, derivative=True)
    require(arb("-1.13") < rate < arb("-1.11"), "transverse derivative throughout the rectangle")
    ends = [shell.determinant(1, a, b)[0] for a in (left, right)]
    require(ends[0] > 0 > ends[1], "strict signed interval bracket")
    ticks = [left + i*(right-left)/32 for i in range(33)]
    numerator = []
    for q in CHARGES[:2]:
        parts = [shell.determinant(q, lo.union(hi), b_box)[0]
                 for lo, hi in zip(ticks, ticks[1:])]
        value = parts[0]
        for part in parts[1:]:
            value = value.union(part)
        numerator.append(value)
    require(arb("-5.25") < numerator[0] < arb("-5.24"), "charge -4 stays nonzero")
    require(arb("-1.52") < numerator[1] < arb("-1.51"), "charge +6 stays nonzero")

    sample_left = []
    frame = shell.t_real_frame()
    for q in CHARGES:
        signed, A_left, B_left = shell.determinant(q, left, b)
        skew = -acb(0, 1) * adjoint(frame) * (A_left**3 - B_left**3) * frame
        pf = pfaffian(skew, list(range(6)))
        require(pf*signed < 0 and (pf+signed).contains(0), "Pfaffian orientation")
        sample_left.append(signed)
    low_ratio = ratio(sample_left)
    require(arb(1700) < low_ratio < arb(1750), "finite value below both targets")
    sample_a = rational("-2.6762748003")
    sample_high = [shell.determinant(q, sample_a, b)[0] for q in CHARGES]
    require(left < sample_a < right and sample_high[2] > 0, "high endpoint on full-rank side")
    high_ratio = ratio(sample_high)
    require(high_ratio > 22000, "finite value above both targets")

    inner_boxes = []
    for center, low, high in DENSITY_BOXES:
        a_inner = rational(center) + arb(0, DENSITY_BOX_RADIUS)
        b_inner = b + arb(0, DENSITY_BOX_RADIUS)
        values = [shell.determinant(q, a_inner, b_inner)[0] for q in CHARGES]
        require(values[0] < 0 and values[1] < 0 and values[2] > 0, "density box full rank")
        observation = ratio(values)
        require(rational(low) < observation < rational(high), "whole density box ratio")
        inner_boxes.append({"center_a": center, "ratio_ticks_1e-5": describe(observation, 10**5)})
    require(rational(DENSITY_BOX_RADIUS)**2 / arb.pi()**2 > rational("1e-39"), "Haar lower bound")

    D = A**3 - B**3
    require(inertia_shift(D, rational("0.13")) == 2, "middle positive eigenvalue exceeds 0.13")
    require(inertia_shift(D, arb(1300)) == 1, "largest positive eigenvalue exceeds 1300")
    light_target, delta_w = gauge_data(benchmark, flow_source, flow_inputs)
    # Cover both matching benchmarks and small tolerances with R >= 7600.
    x_upper, e_upper = arb("5.25").root(3), arb("1.52").root(3)
    e_lower = arb("1.51").root(3)
    c_over_e = ((x_upper / (arb(7600)*e_lower)).log()*67/90).exp()
    smallest_upper = ((x_upper*(23*e_upper.log()/67).exp()/7600).log()*201/90).exp() / (1300*rational("0.13"))
    spread_lower = 1300/smallest_upper
    require(c_over_e < rational("0.002"), "split C/E incompatible with second difference")
    require(12*c_over_e.log() - delta_w < -48, "negative second residual with light running")
    scale_span = 67*(arb(763)/759).log()
    require(scale_span < rational("0.36"), "maximum second running difference in matching window")
    require(spread_lower > arb("1e13"), "bridge mass spread")
    mass_window = (4*arb.pi()).sqrt()*763000000000000/1000
    require(mass_window < arb("2.71e12") < spread_lower, "perturbative absolute mass window")
    neutral = shell.determinant(0, a_box, b_box)[0]
    require(neutral == 0, "zero charge has no cubic difference")

    return {
        "precision_bits": ctx.prec,
        "charge_order": list(CHARGES),
        "orbits": shell.orbits,
        "rectangle_radians": [[A_LEFT, A_RIGHT], ["0.4999999999", "0.5000000001"]],
        "q1_det_at_first_clock_endpoints_b_0.5_ticks_1e-15":
            [describe(end, 10**15) for end in ends],
        "q1_derivative_ticks_1e-6": describe(rate, 10**6),
        "numerator_signed_determinants_ticks_1e-6": [describe(v, 10**6) for v in numerator],
        "low_ratio_at_left_ticks_1e-5": describe(low_ratio, 10**5),
        "high_endpoint_a": "-2.6762748003",
        "high_endpoint_q1_signed_det_ticks_1e-18": describe(sample_high[2], 10**18),
        "high_endpoint_ratio_ticks_1e-5": describe(high_ratio, 10**5),
        "t_real_frame_pfaffian_equals_minus_signed_det": True,
        "density_boxes_b_center": B_CENTER,
        "density_boxes_radius_radians": DENSITY_BOX_RADIUS,
        "density_boxes": inner_boxes,
        "density_per_box_lower": "1e-39",
        "coupled_light_target_ticks_1e-5": describe(light_target, 10**5),
        "coupled_light_delta_w_in_2pi_A_units_ticks_1e-5": describe(delta_w, 10**5),
        "c_over_e_upper_bound_ticks_1e-9": int((c_over_e*10**9).upper().ceil().unique_fmpz()),
        "q1_smallest_positive_upper_bound_ticks_1e-16":
            int((smallest_upper*10**16).upper().ceil().unique_fmpz()),
        "mass_spread_lower_floor": int(spread_lower.lower().floor().unique_fmpz()),
        "mass_window_maximum_ratio_ceiling": int(mass_window.upper().ceil().unique_fmpz()),
        "target_checks_apply_at_ratio_at_least": 7600,
        "q0_cubic_rank": 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graph", type=Path, default=ROOT/"../../replay/ch39-shell-clock-holonomy.py")
    parser.add_argument("--benchmark", type=Path, default=ROOT/"../ch39-prime19-annealed-gauge/certificate.json")
    parser.add_argument("--flow", type=Path, default=ROOT/"../../replay/ch39-cubic-bridge-coupled-light-flow.py")
    parser.add_argument("--flow-inputs", type=Path, default=ROOT/"../../replay/ch39-cubic-bridge-light-two-loop.py")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 256, 1
    paths = (args.graph, args.benchmark, args.flow, args.flow_inputs)
    graph, benchmark, flow, inputs = [checked_source(path, h) for path, h in zip(paths, HASHES)]
    result = certify(Shell(module(args.graph, graph)), json.loads(benchmark),
                     module(args.flow, flow), module(args.flow_inputs, inputs))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
