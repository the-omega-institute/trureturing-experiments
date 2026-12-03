"""Continue the certified dddd962e physical mass root with sharp Dirac thresholds."""
import argparse
from fractions import Fraction
import json
from math import exp, log, pi, sqrt
from pathlib import Path
from urllib.request import urlopen
from hashlib import sha256

from flint import arb, ctx
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
DIRECTORY = "experiments/ch39-omega-research"
ABSOLUTE = (
    "dddd962e13793d2321c3d68979c9350863ba709d",
    "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
    "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579",
)
SEED = ("2.4518431564591534616914", "-0.2594291257594691488139")
UNIT = "74360441291581.585"
CHARGES = (-4, 6, 1)
NAMES = [f"{sector}{i}" for sector in "XEC" for i in (1, 2, 3)]
MU0 = 1000
Q = 1.22089e19
TQ = log(Q/MU0)
F = 8*pi*pi
LOOP = 16*pi*pi

INDICES = (("4/5", 0, "1/2"), ("3/5", 0, 0), ("1/10", "3/2", 1))
CASIMIRS = (("4/15", 0, "4/3"), ("3/5", 0, 0), ("1/60", "3/4", "4/3"))
ADJOINT = (0, 2, 3)


def read_pin(pin, local):
    commit, path, digest = pin
    if local is None:
        with urlopen(f"{BASE}/{commit}/{DIRECTORY}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (local / commit / path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {commit}:{path}")
    return raw


def as_floats(values):
    return np.array([float(value) for value in values])


def rows_as_floats(rows):
    return np.array([as_floats(row) for row in rows])


def dirac_coefficients():
    indices = [tuple(map(Fraction, row)) for row in INDICES]
    casimirs = [tuple(map(Fraction, row)) for row in CASIMIRS]
    one = [[Fraction(4, 3)*index for index in row] for row in indices]
    two = [
        [[row[i]*(4*casimir[j] + (Fraction(20, 3)*ADJOINT[i] if i == j else 0))
          for j in range(3)] for i in range(3)]
        for row, casimir in zip(indices, casimirs, strict=True)
    ]
    return one, two


class Experiment:
    def __init__(self, pins, method, tolerance):
        ctx.prec = 224
        raw = read_pin(ABSOLUTE, pins)
        absolute = {"__name__": "_absolute", "__file__": ABSOLUTE[1]}
        exec(compile(raw, ABSOLUTE[1], "exec"), absolute)
        assert tuple(absolute["CENTER"]) == SEED
        load = absolute["load"]
        joint = load(absolute["JOINT"], pins)
        selector = load(absolute["SELECTOR"], pins)
        sources = {key: load(pin, pins) for key, pin in joint["PINS"].items()}
        gauge = joint["Gauge"](sources)
        self.cubic = joint["Cubic"](sources)
        _, quadratic, linear = absolute["fixed_cubic"](selector, sources["graph"], self.cubic.shell)
        self.quadratic, self.linear = quadratic, linear
        self.seed = [arb(x) for x in SEED]
        self.unit = float(UNIT)
        self.method, self.tolerance = method, tolerance

        epsilon = gauge.epsilon[1]
        g, vector, time = gauge.high_side(epsilon)
        self.time = float(time)
        self.v = float(MU0*time.exp())
        self.ceiling = sqrt(4*pi)*self.v
        self.tree = float(gauge.factor/g**2)
        self.scalar = as_floats(gauge.scalar)
        self.vector = as_floats(vector)
        self.high = as_floats([gauge.factor/g**2+s+d
                              for s, d in zip(gauge.scalar, vector, strict=True)])
        self.g_low = float(g)
        self.epsilon = float(epsilon)
        flow = gauge.flow
        self.initial = np.r_[as_floats(gauge.initial), as_floats(flow.initial[3:])]
        self.b = as_floats(gauge.beta)
        self.B = -128*pi**4*rows_as_floats(flow.gauge)
        self.D = 128*pi**4*rows_as_floats(flow.yukawa)
        self.y_self = F*rows_as_floats(flow.yukawa_self)
        self.y_gauge = -F*rows_as_floats(flow.yukawa_gauge)
        one, two = dirac_coefficients()
        self.heavy_b = np.array(one, dtype=float)
        self.heavy_B = np.array(two, dtype=float)
        self.all_b = self.b + 3*self.heavy_b.sum(axis=0)
        self.high_q = self.high-self.all_b*(TQ-self.time)
        self.sm_at_v = self.evolve(self.initial, 0, self.time)[0]

        # The determinant triple gives the exact old-equation differential.
        # Rescale the tiny angular directions using d(log|F_E|), d(log|F_C|).
        values = as_floats(self.cubic.values(*self.seed))
        gradients = rows_as_floats(self.cubic.rates(*self.seed))/values[:, None]
        scale = np.eye(3)
        scale[:2, :2] = np.linalg.inv(gradients[1:])
        log_sums = np.column_stack((gradients, np.full(3, 3.0)))
        jacobian = -self.heavy_b.T @ log_sums @ scale
        _, sigma, vh = np.linalg.svd(jacobian)
        vectors = vh.T
        # Fix the free column signs for portable stored continuation coordinates.
        vectors *= np.sign(vectors[np.argmax(abs(vectors), axis=0), np.arange(3)])
        self.basis = scale @ (vectors/sigma)
        self.seed_jacobian = jacobian @ (vectors/sigma)

    def spectrum(self, point):
        offset = self.basis @ point
        angles = [angle+arb(float(delta)) for angle, delta in zip(self.seed, offset[:2], strict=True)]
        unit = self.unit*exp(offset[2])
        masses = []
        products = []
        for charge in CHARGES:
            product, a, b = self.cubic.shell.determinant(charge, *angles)
            matrix = a**3-b**3 + self.quadratic*(a*a-b*b) + self.linear*(a-b)
            dense = np.array([[complex(float(matrix[i, j].real), float(matrix[i, j].imag))
                               for j in range(6)] for i in range(6)])
            middle, largest = np.linalg.eigvalsh(dense)[-2:]
            signed = float(product)
            smallest = abs(signed)/(middle*largest)
            if not 0 < smallest < middle < largest or signed >= 0:
                raise ArithmeticError("Left the ordered negative-determinant component")
            masses.append([unit*smallest, unit*middle, unit*largest])
            products.append(signed)
        return angles, unit, np.array(masses), products

    def evolve(self, state, start, end, logs=None, weight=0., two_loop=1., trace=False):
        cuts = [start, end]
        if logs is not None:
            cuts.extend(t for t in logs.flat if min(start, end) < t < max(start, end))
        cuts = sorted(set(cuts), reverse=end < start)
        segments = []
        for left, right in zip(cuts, cuts[1:]):
            counts = np.zeros(3) if logs is None else (logs < (left+right)/2).sum(axis=1)
            b = self.b + weight*(counts @ self.heavy_b)
            B = self.B + weight*np.einsum("r,rij->ij", counts, self.heavy_B)

            def derivative(_, y):
                Y, h = y[:3], y[3:]
                if min(Y) <= 0:
                    raise ArithmeticError("Gauge inverse coupling reached zero")
                g2 = F/Y
                dY = -b + two_loop*(self.D @ h-B @ g2)/LOOP
                dh = h*(self.y_self @ h-self.y_gauge @ g2)/F
                return np.r_[dY, dh]

            solved = solve_ivp(derivative, (left, right), state, method=self.method,
                               rtol=self.tolerance, atol=self.tolerance/100, dense_output=trace)
            if not solved.success:
                raise ArithmeticError(solved.message)
            state = solved.y[:, -1]
            if trace:
                segments.append(solved.sol)
        return state, segments

    def residual(self, logs, eta, side, two_loop=1., trace=False):
        start = min(0., float(logs.min()))
        low_start, _ = self.evolve(self.initial, 0, start, two_loop=two_loop)
        low, low_segments = self.evolve(low_start, start, self.time, logs, eta, two_loop, trace)
        above = np.minimum(self.time-logs, 0.).sum(axis=1) @ self.heavy_b
        all_logs = (self.time-logs).sum(axis=1) @ self.heavy_b
        residual = self.high + (1-eta)*all_logs + eta*above - low[:3]
        high, high_segments = None, []
        if side == "two-sided" and eta:
            if logs.max() >= TQ:
                raise ArithmeticError("An upper threshold exceeds the auxiliary reference scale")
            high, high_segments = self.evolve(low, self.time, TQ, logs, 1., two_loop, trace)
            one_loop_q = low[:3]-self.all_b*(TQ-self.time)-above
            residual -= eta*(high[:3]-one_loop_q)
        return residual, low, high, low_segments + high_segments

    def evaluate(self, point, eta, side):
        _, _, masses, _ = self.spectrum(point)
        return self.residual(np.log(masses/MU0), eta, side)[0]

    def jacobian(self, point, eta, side):
        steps = 1e-4*np.eye(3)
        return np.column_stack([
            (self.evaluate(point+step, eta, side)-self.evaluate(point-step, eta, side))/2e-4
            for step in steps
        ])

    def solve(self, eta, side, guess):
        solved = root(self.evaluate, guess, (eta, side), jac=self.jacobian,
                      options={"xtol": 2e-10})
        if np.linalg.norm(solved.fun, ord=np.inf) >= 3e-9:
            raise ArithmeticError(f"{side} eta={eta}: {solved.message}, {solved.fun}")
        return solved.x

    def record(self, point, eta, side):
        angles, unit, masses, products = self.spectrum(point)
        residual = self.residual(np.log(masses/MU0), eta, side)[0]
        return {
            "eta": eta,
            "scaled_point": point.tolist(),
            "angles_rad": [angle.str(34, radius=False) for angle in angles],
            "mass_unit_GeV": unit,
            "masses_GeV": masses.ravel().tolist(),
            "signed_determinant_products": products,
            "residual_Y": residual.tolist(),
            "inside_mass_window": bool(masses.min() > MU0 and masses.max() < self.ceiling),
            "above_v": [name for name, mass in zip(NAMES, masses.flat, strict=True) if mass > self.v],
            "above_ceiling": [name for name, mass in zip(NAMES, masses.flat, strict=True)
                              if mass > self.ceiling],
        }

    def event_locations(self, side, points, records):
        events = []
        for j, name in enumerate(NAMES):
            for label, bound in (("1 TeV", MU0), ("v", self.v), ("sqrt(4pi)*v", self.ceiling)):
                for k, (left, right) in enumerate(zip(records, records[1:])):
                    lvalue, rvalue = (row["masses_GeV"][j]/bound-1 for row in (left, right))
                    if lvalue*rvalue >= 0:
                        continue

                    def point_at(eta):
                        fraction = (eta-left["eta"])/(right["eta"]-left["eta"])
                        guess = (1-fraction)*points[k]+fraction*points[k+1]
                        return self.solve(eta, side, guess)

                    def gap(eta):
                        return self.spectrum(point_at(eta))[2].flat[j]/bound-1

                    eta = brentq(gap, left["eta"], right["eta"], xtol=1e-12)
                    state = self.record(point_at(eta), eta, side)
                    events.append({
                        "mass": name, "boundary": label, "direction": "up" if rvalue > 0 else "down",
                        "eta": eta, "sample_bracket": [left["eta"], right["eta"]],
                        "mass_GeV": state["masses_GeV"][j], "residual_Y": state["residual_Y"],
                    })
        return sorted(events, key=lambda event: event["eta"])

    def gauge_readouts(self, side, logs):
        _, low, high, segments = self.residual(logs, 1., side, trace=True)
        crossings = []
        samples = []
        for segment in segments:
            grid = np.linspace(segment.t_min, segment.t_max, 129)
            y = segment(grid)
            samples.append(y)
            for i, j in ((0, 1), (0, 2), (1, 2)):
                diffs = y[i]-y[j]
                for k in np.where(diffs[:-1]*diffs[1:] < 0)[0]:
                    def gap(t):
                        state = segment(t)
                        return state[i]-state[j]

                    time = brentq(gap, grid[k], grid[k+1], xtol=1e-13)
                    crossings.append({
                        "pair": [i+1, j+1], "scale_GeV": MU0*exp(time),
                        "Y": segment(time)[:3].tolist(),
                    })
        sampled = np.concatenate(samples, axis=1)
        result = {
            "Y_low_at_v": low[:3].tolist(),
            "Y_low_at_v_minus_pairwise": [float(low[i]-low[j]) for i, j in ((0, 1), (0, 2), (1, 2))],
            "gauge_pair_crossings": sorted(crossings, key=lambda row: row["scale_GeV"]),
            "max_alpha_by_gauge_component_sampled": (2*pi/sampled[:3]).max(axis=1).tolist(),
            "max_yukawa_squared_sampled": sampled[3:].max(axis=1).tolist(),
        }
        if high is not None:
            back, _ = self.evolve(np.r_[self.high_q, high[3:]], TQ, self.time, logs, 1.)
            result.update({
                "Y_at_Q": high[:3].tolist(),
                "boundary_Q_minus_run_Y": (self.high_q-high[:3]).tolist(),
                "backward_at_v_minus_low_state": (back-low).tolist(),
            })
        return result

    def path(self, side, steps):
        current = np.zeros(3)
        points, records, singular_values = [], [], []
        for i in range(steps+1):
            eta = i/steps
            solved = self.solve(eta, side, current) if i else current
            if np.linalg.norm(solved-current) > 0.5:
                raise ArithmeticError(f"{side} eta={eta}: discontinuous numerical continuation step")
            current = solved
            points.append(current)
            records.append(self.record(current, eta, side))
            singular_values.append(np.linalg.svd(self.jacobian(current, eta, side), compute_uv=False)[-1])
        logs = np.log(np.array(records[-1]["masses_GeV"]).reshape(3, 3)/MU0)
        return {
            "continuation": records,
            "events": self.event_locations(side, points, records),
            "min_sampled_scaled_jacobian_singular_value": min(singular_values),
            "max_scaled_step": max(np.linalg.norm(b-a) for a, b in zip(points, points[1:])),
            "unmoved_seed_full_weight_residual_Y": self.evaluate(points[0], 1., side).tolist(),
            "endpoint_gauge_readouts": self.gauge_readouts(side, logs),
        }

    def check_conventions(self):
        _, _, masses, _ = self.spectrum(np.zeros(3))
        logs = np.log(masses/MU0)
        reference = self.high+(self.time-logs).sum(axis=1) @ self.heavy_b-self.sm_at_v[:3]
        one_loop = reference + self.sm_at_v[:3]-(self.initial[:3]-self.b*self.time)
        errors = {}
        for side in ("low", "two-sided"):
            errors[side] = {
                "seed_residual_Y": self.residual(logs, 0., side)[0].tolist(),
                "manual_vs_eta_0_Y": (self.residual(logs, 0., side)[0]-reference).tolist(),
                "all_logs_vs_one_loop_eta_1_Y": (
                    self.residual(logs, 1., side, two_loop=0.)[0]-one_loop
                ).tolist(),
            }
            assert np.max(np.abs(np.array(list(errors[side].values())))) < 3e-9
        return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path)
    parser.add_argument("--steps", type=int, default=40)
    parser.add_argument("--method", choices=("DOP853", "RK45"), default="DOP853")
    parser.add_argument("--rtol", type=float, default=2e-11)
    arguments = parser.parse_args()
    experiment = Experiment(arguments.pins, arguments.method, arguments.rtol)
    checks = experiment.check_conventions()
    one, two = dirac_coefficients()
    result = {
        "seed_commit": ABSOLUTE[0],
        "seed_angles_rad": SEED,
        "seed_mass_unit_GeV": UNIT,
        "mass_order": NAMES,
        "gauge_order": ["U(1) GUT normalized", "SU(2)", "SU(3)"],
        "epsilon_at_u_1": experiment.epsilon,
        "v_GeV": experiment.v,
        "mass_window_GeV": [MU0, experiment.ceiling],
        "Q_GeV": Q,
        "g_diag_at_v": experiment.g_low,
        "tree_Y_at_v": experiment.tree,
        "scalar_Y_at_v": experiment.scalar.tolist(),
        "vector_Y_at_v": experiment.vector.tolist(),
        "K_Y_at_v": experiment.high.tolist(),
        "fixed_auxiliary_Y_at_Q": experiment.high_q.tolist(),
        "SM_b": experiment.b.tolist(),
        "SM_B": experiment.B.tolist(),
        "SM_D": experiment.D.tolist(),
        "Dirac_delta_b": np.array(one, dtype=str).tolist(),
        "Dirac_delta_B": np.array(two, dtype=str).tolist(),
        "initial_gauge_Y_and_yukawa_squared": experiment.initial.tolist(),
        "seed_Hessian_scaled_basis": experiment.basis.tolist(),
        "seed_scaled_jacobian": experiment.seed_jacobian.tolist(),
        "ODE_method": arguments.method,
        "ODE_rtol": arguments.rtol,
        "convention_checks": checks,
        "paths": {side: experiment.path(side, arguments.steps) for side in ("low", "two-sided")},
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
