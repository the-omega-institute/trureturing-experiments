"""Arb certificate for the two projected split-bridge gauge equations."""
import argparse
from copy import copy
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

from flint import arb, arb_mat, ctx

RESEARCH = "experiments/ch39-omega-research"
BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
PINS = {
    "graph": ("fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
              "replay/ch39-shell-clock-holonomy.py",
              "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"),
    "shell": ("92e141aff5941111555f8fe5cd93dcdc6185bedf",
              "standalone/ch39-cubic-gauge-torus-range/replay.py",
              "5e3cd927f796938a55abe4db770f59945b3440d9db63bdf8780a66f04e92df94"),
    "scalars": ("595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed",
                "replay/ch39-locking-scalar-spectrum.py",
                "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
    "chords": ("595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed",
               "replay/ch39-weighted-arc-zero-phase.py",
               "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b"),
    "flow": ("987b6b67a8148502f80564f6b235b60e1e407d8a",
             "replay/ch39-cubic-bridge-coupled-light-flow.py",
             "6369704b75761eadfeb01025ed2b4069232e0bfccdf930209287baa4da54a2fe"),
    "light": ("987b6b67a8148502f80564f6b235b60e1e407d8a",
              "replay/ch39-cubic-bridge-light-two-loop.py",
              "dff78b4df132dc546a05939a5ef43f2155a0c78a26c8e3e55dcc985b00c877b6"),
}
CHARGES = (-4, 6, 1)
L = (115, -333, 218)
W = (5, 3, -8)
SEED = ("0.38291489182226", "-0.34145448579783")
EIGEN_BRACKETS = (
    (("0.92590", "0.92591"), ("3706.7205", "3706.7206")),
    (("1.08122", "1.08123"), ("2205.6542", "2205.6545")),
    (("0.018337", "0.018339"), ("1001.5054", "1001.5055")),
)


def source(key, pins):
    oid, path, digest = PINS[key]
    if pins is None:
        with urlopen(f"{BASE}/{oid}/{RESEARCH}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (pins / oid / path).read_bytes()
    assert sha256(raw).hexdigest() == digest, path
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(raw, path, "exec"), namespace)
    return namespace


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def box(center, radius):
    return [value + arb(0, radius) for value in center]


class Gauge:
    def __init__(self, sources):
        self.real = sources["shell"]["rational"]
        scalar_weights = sources["scalars"]["spectrum"]()[1]
        self.scalar = [
            -sum(self.real(weight[i])*arb(abs(key[-1])).log()
                 for key, weight in scalar_weights.items() if key[-1])/12
            for i in range(3)
        ]
        self.flow = sources["flow"]["LightFlow"](sources["light"])
        self.factor = 8*arb.pi()**2
        self.initial = [self.factor*x for x in self.flow.initial[:3]]
        self.beta = tuple(map(self.real, ("41/10", "-19/6", "-7")))
        self.indices = [tuple(map(self.real, row)) for row in (
            ("4/5", 0, "1/2"), ("3/5", 0, 0), ("1/10", "3/2", 1),
        )]
        assert dot(L, self.beta).contains(0) and dot(W, self.beta).contains(67)
        assert all(sum(row).contains(self.real("3/2")) for row in zip(*self.indices))
        for projection, expected in ((L, (201, 69, -270)), (W, (0, 3, -3))):
            assert all(dot(projection, row).contains(value)
                       for row, value in zip(self.indices, expected, strict=True))
        chord = sources["chords"]
        response = chord["response"](3)
        numerator, denominator = response.as_numer_denom()
        u = chord["U"]
        chord["positive_on_unit_interval"](denominator**2)
        chord["positive_on_unit_interval"](numerator.diff(u)*denominator
                                           - numerator*denominator.diff(u))
        self.epsilon_at = lambda point: self.real(str(response.subs(u, point)))
        self.epsilon = [self.epsilon_at(endpoint) for endpoint in (0, 1)]
        assert 0 < self.epsilon[0] < self.epsilon[1]

    def high_side(self, epsilon):
        z = (dot(L, [ai-si for ai, si in zip(self.initial, self.scalar)])
             + 2 - 804*epsilon.log())/42
        g_low = z.exp()/arb(2).sqrt()
        # Weak vector threshold is taken from the published hierarchy fit at k=1.
        vector_weak = self.real("7/2")*(5*(4*g_low).log() + 3*z
                                         + 25*(2*g_low).log()) - self.real("33/6")
        vector = [vector_weak + (h-2)*(-self.real("7/2")*z + self.real("1/6"))
                  for h in (0, 2, 3)]
        t_star = dot(W, [a-s-v for a, s, v in zip(self.initial, self.scalar, vector)])/67
        return g_low, vector, t_star

    def light_displacement(self, time):
        # Enclose the trajectory to the lower time endpoint. A final step with the entire
        # nonnegative time remainder covers every t in the input interval.
        first = time.lower()
        state = self.flow.initial
        for _ in range(2048):
            state = self.flow.advance(state, first/2048)
        span = arb(0).union(time.upper()-first)
        # Integrate delta' on a tube so the one-loop term cancels before
        # interval evaluation. This is tighter for an interval of scales.
        padding = (".02", ".02", ".02", ".02", ".00002", ".00002")
        trial = [x+arb(0, pad) for x, pad in zip(state, padding)]
        assert all(x > 0 for x in trial)
        rates = self.flow.jets(trial, 1)[1]
        assert all(abs(span*rate) < self.real(pad) for rate, pad in zip(rates, padding))
        tube = [x+span*rate for x, rate in zip(state, rates)]
        assert all(x > 0 for x in tube)
        beta_correction = [
            dot(row_g, [1/x for x in tube[:3]]) + dot(row_y, tube[3:])
            for row_g, row_y in zip(self.flow.gauge, self.flow.yukawa)
        ]
        return [self.factor*(x-y-first*s + (time-first)*d)
                for x, y, s, d in zip(state, self.flow.initial, self.flow.slope, beta_correction)]

    def matching(self, epsilon, scale=None):
        g_low, vector, t_star = self.high_side(epsilon)
        time = t_star if scale is None else (scale/1000).log()
        v = 1000*time.exp()
        delta = self.light_displacement(time)
        # High-side plus threshold minus upward-evolved low-side.
        offset = [self.factor/g_low**2 + s + vt - a + b*time - d
                  for s, vt, a, b, d in zip(self.scalar, vector, self.initial, self.beta, delta)]
        log_target = -epsilon.log()-dot(L, delta)/804
        split_target = (dot(W, delta)-67*(time-t_star))/12
        assert (dot(L, offset)-804*log_target).contains(0)
        assert (dot(W, offset)+12*split_target).contains(0)
        log_c_over_x = -log_target-self.real("23/67")*split_target
        ratios = [((log_c_over_x-split_target)*3).exp(), (log_c_over_x*3).exp()]
        return v, g_low, offset, log_target, split_target, ratios


class Cubic:
    def __init__(self, sources):
        pinned = sources["shell"]
        self.real = pinned["rational"]
        self.shell = pinned["Shell"](sources["graph"])
        self.swapped = copy(self.shell)
        self.swapped.edges = [(i, j, v, u, phase) for i, j, u, v, phase in self.shell.edges]
        self.inertia_shift = pinned["inertia_shift"]

    def values(self, a, b):
        return [self.shell.determinant(q, a, b)[0] for q in CHARGES]

    def rates(self, a, b):
        return [(self.shell.determinant(q, a, b, derivative=True)[-1],
                 self.swapped.determinant(q, b, a, derivative=True)[-1])
                for q in CHARGES]

    def eigenvalues(self, point, values):
        result = []
        for q, signed_product, brackets in zip(CHARGES, values, EIGEN_BRACKETS, strict=True):
            assert signed_product < 0
            _, a, b = self.shell.determinant(q, *point)
            _, a_mid, b_mid = self.shell.determinant(q, *(x.mid() for x in point))
            cubic = a_mid**3-b_mid**3
            difference_matrix = a**3-b**3-cubic
            # For a Hermitian matrix the maximal absolute row sum bounds
            # the operator norm. Weyl's bound transfers the two intervals.
            perturbation = max(sum(abs(difference_matrix[i, j]) for j in range(6)).upper()
                               for i in range(6))
            larger = []
            for above, bracket in zip((2, 1), brackets, strict=True):
                low, high = map(self.real, bracket)
                assert self.inertia_shift(cubic, low) == above
                assert self.inertia_shift(cubic, high) == above - 1
                larger.append((low-perturbation).union(high+perturbation))
            light = -signed_product/(larger[0]*larger[1])
            assert 0 < light < larger[0] < larger[1]
            result.append([light, *larger])
        return result


def difference(values, ratios):
    x, *other = values
    return arb_mat([[y-r*x] for y, r in zip(other, ratios, strict=True)])


def derivative(rates, ratios):
    x, *other = rates
    return arb_mat([[y-r*dx for y, dx in zip(row, x, strict=True)]
                    for row, r in zip(other, ratios, strict=True)])


def root_box(cubic, ratios, radius):
    center = list(map(cubic.real, SEED))
    # The iterations provide a candidate only. The bounds below do the proof.
    point_ratios = [x.mid() for x in ratios]
    for _ in range(4):
        estimate = derivative(cubic.rates(*center), point_ratios).inv()
        shift = estimate*difference(cubic.values(*center), point_ratios)
        center = [(x-shift[i, 0]).mid() for i, x in enumerate(center)]
    enclosure = box(center, radius)
    prec = derivative(cubic.rates(*center), point_ratios).inv()
    preconditioner = arb_mat([[prec[i, j].mid() for j in range(2)] for i in range(2)])
    assert not preconditioner.det().contains(0)
    jacobian = derivative(cubic.rates(*enclosure), ratios)
    identity = arb_mat([[1, 0], [0, 1]])
    variation = identity-preconditioner*jacobian
    contraction = [sum(abs(variation[i, j]) for j in range(2)) for i in range(2)]
    correction = preconditioner*difference(cubic.values(*center), ratios)
    rho = cubic.real(radius)
    for i in range(2):
        assert contraction[i] < 1
        assert abs(correction[i, 0])+rho*contraction[i] < rho
    assert not jacobian.det().contains(0)
    x = cubic.values(*enclosure)[0]
    values = [x, *(r*x for r in ratios)]
    assert all(x < 0 for x in values)
    return center, enclosure, values, jacobian.det(), contraction


def centered_values(cubic, center, enclosure):
    rates = cubic.rates(*enclosure)
    displacement = [interval-midpoint for interval, midpoint in zip(enclosure, center)]
    return [value+dot(rate, displacement) for value, rate in zip(cubic.values(*center), rates)]


def check_masses(gauge, cubic, v, point, values, offset):
    eigenvalues = cubic.eigenvalues(point, values)
    log_means = [(-x).log()/3 for x in values]
    common_term = [o-4*dot(row, log_means) for o, row in zip(offset, zip(*gauge.indices))]
    # Solves the remaining scalar equation, using the weak component.
    unit = v*(common_term[1]/6).exp()
    masses = [[unit*eigenvalue for eigenvalue in row] for row in eigenvalues]
    room = (4*arb.pi()).sqrt()*v
    assert masses[2][0] < 1000 and 1000 < masses[1][0] and 1000 < masses[0][0]
    for row in masses:
        assert row[1] < v < room < row[2]
    spread = eigenvalues[0][2]/eigenvalues[2][0]
    assert spread > gauge.real("1.5e15") > room/1000
    return unit, masses, spread


def certify(sources):
    gauge, cubic = Gauge(sources), Cubic(sources)
    real = gauge.real
    describe = sources["shell"]["describe"]
    eps = gauge.epsilon[1]
    case = gauge.matching(eps)
    v, g_low, offset, log_target, split_target, ratios = case
    center, region, values, jacobian, contraction = root_box(cubic, ratios, "1e-21")
    # At a common root d(G_L,G_W)/d(P_E,P_C) has determinant
    # 1072/(F_E*F_C), by differentiating the two log projections.
    projected_jacobian = jacobian*1072/(values[1]*values[2])
    assert not projected_jacobian.contains(0)
    unit, masses, spread = check_masses(gauge, cubic, v, region, values, offset)

    tolerance = real("1e-6")
    tolerance_radius = "1e-21"
    tolerance_box = box(center, tolerance_radius)
    local_values = centered_values(cubic, center, tolerance_box)
    assert all(value < 0 for value in local_values)
    lx, le, lc = [(-value).log()/3 for value in local_values]
    projected = [804*(log_target-lx-real("23/67")*le+real("90/67")*lc),
                 12*(lc-le-split_target)]
    assert all(abs(value) < tolerance/2 for value in projected)
    check_masses(gauge, cubic, v, tolerance_box, local_values, offset)
    # At actual heights above this cutoff, monotonicity of the fixed rational
    # response encloses epsilon and the one-loop reference scale together.
    height_floor = 100_000
    u_floor = 1-Fraction(2, 4*height_floor**2+1)
    actual = gauge.matching(gauge.epsilon_at(u_floor).union(eps))
    av, _, ao, ar, asym_split, _ = actual
    actual_residual = [projected[0]+804*(ar-log_target),
                       projected[1]-12*(asym_split-split_target)]
    assert all(abs(value) < tolerance for value in actual_residual)
    check_masses(gauge, cubic, av, tolerance_box, local_values, ao)
    density = real(tolerance_radius)**2/arb.pi()**2
    assert density > real("1e-43")

    scale = real("7.59e14").union(real("7.63e14"))
    epsilon = gauge.epsilon[0].union(eps)
    v_range, _, offset_range, _, split_range, ratio_range = gauge.matching(epsilon, scale)
    _, family_box, family_values, family_jacobian, family_contraction = root_box(
        cubic, ratio_range, "3e-10"
    )
    family_unit, family_masses, family_spread = check_masses(
        gauge, cubic, v_range, family_box, family_values, offset_range
    )
    assert -12*split_range > 27
    return {
        "precision_bits": ctx.prec,
        "light_steps": 2048,
        "charge_order_X_E_C": list(CHARGES),
        "fixed_benchmark_u": 1,
        "g_low_ticks_1e-12": describe(g_low, 10**12),
        "v_GeV": describe(v, 1),
        "target_R_eff_ticks_1e-7": describe(log_target.exp(), 10**7),
        "target_w_ticks_1e-8": describe(12*split_target, 10**8),
        "signed_F_ticks_1e-25": [describe(x, 10**25) for x in values],
        "root_radian_ticks_1e-21": [describe(x, 10**21) for x in region],
        "contraction_ticks_1e-10": [describe(x, 10**10) for x in contraction],
        "det_projected_jacobian_ticks_1e18": describe(projected_jacobian, real("1e-18")),
        "unit_GeV": describe(unit, 1),
        "masses_GeV": [[describe(m, 1) for m in row] for row in masses],
        "max_over_min_mass_lower": describe(spread, 1)[0],
        "max_over_perturbative_ceiling_lower": describe(masses[0][2]/((4*arb.pi()).sqrt()*v), 1)[0],
        "tolerance_2pi_alpha_inverse": "1e-6",
        "tolerance_box_radius_radians": tolerance_radius,
        "tolerance_residual_ticks_1e-12": [describe(d, 10**12) for d in projected],
        "tolerance_Haar_density_lower": "1e-43",
        "actual_ordinate_height_floor": height_floor,
        "actual_residual_ticks_1e-12": [describe(d, 10**12) for d in actual_residual],
        "scale_family_v_GeV": [759000000000000, 763000000000000],
        "scale_family_u": [0, 1],
        "family_contraction_ticks_1e-6": [describe(x, 10**6) for x in family_contraction],
        "family_det_signed_equations_jacobian_ticks_1e-9": describe(family_jacobian, 10**9),
        "family_root_radian_ticks_1e-15": [describe(x, 10**15) for x in family_box],
        "family_w_target_ticks_1e-5": describe(12*split_range, 10**5),
        "family_unit_GeV": describe(family_unit, 1),
        "family_masses_GeV": [[describe(m, 1) for m in row] for row in family_masses],
        "family_max_over_min_mass_lower": describe(family_spread, 1)[0],
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path,
                        help="offline inputs under <commit>/<path> relative to the research directory")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 256, 1
    sources = {key: source(key, args.pins) for key in PINS}
    print(json.dumps(certify(sources), indent=2))


if __name__ == "__main__":
    main()
