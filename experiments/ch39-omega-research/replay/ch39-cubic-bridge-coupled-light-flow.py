"""Certify the coupled light SM displacement for the pinned cubic bridge."""
from fractions import Fraction
from hashlib import sha256
from json import dumps
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

SOURCE_HASHES = {
    "ch39-cubic-bridge-light-two-loop.py":
        "dff78b4df132dc546a05939a5ef43f2155a0c78a26c8e3e55dcc985b00c877b6",
    "ch39-weighted-arc-zero-phase.py":
        "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
    "ch39-unit-shell-rational-bandwidth.py":
        "086bfe267189578c1f334832b96f1fe3c7a7e46329daa318a2cc59a88587004c",
}


def source(filename):
    path = Path(__file__).with_name(filename)
    assert sha256(path.read_bytes()).hexdigest() == SOURCE_HASHES[filename], path
    return run_path(str(path))


def real(value):
    exact = Fraction(value)
    return arb(exact.numerator) / exact.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


class LightFlow:
    def __init__(self, pinned):
        beta, self.projected_gauge, self.projected_yukawa = pinned["coefficients"]()
        hypercharge = pinned["HYPERCHARGE"]
        gauge = tuple(tuple(hypercharge[i] * Fraction(entry) * hypercharge[j]
                            for j, entry in enumerate(row))
                      for i, row in enumerate(pinned["B_SMDR"]))
        yukawa = tuple(tuple(h * Fraction(entry) for entry in row)
                       for h, row in zip(hypercharge, pinned["D_SMDR"]))
        self.projection = pinned["L"]
        self.normalization = pinned["NORMALIZATION"]
        assert tuple(dot(self.projection, col) for col in zip(*gauge)) == self.projected_gauge
        assert tuple(dot(self.projection, col) for col in zip(*yukawa)) == self.projected_yukawa

        self.projected_gauge = tuple(map(real, self.projected_gauge))
        self.projected_yukawa = tuple(map(real, self.projected_yukawa))
        self.pi = arb.pi()
        one_loop = 8 * self.pi**2
        two_loop = 128 * self.pi**4
        self.slope = [-real(b) / one_loop for b in beta]
        self.gauge = [[-real(b) / two_loop for b in row] for row in gauge]
        self.yukawa = [[real(d) / two_loop for d in row] for row in yukawa]
        # Coefficients of d log(y_f**2)/dt with the same hypercharge convention.
        self.yukawa_self = [[arb(c) / (2 * one_loop) for c in row]
                            for row in ((9, 3, 2), (3, 9, 2), (6, 6, 5))]
        self.yukawa_gauge = [[-real(c) / one_loop for c in row]
                             for row in (("17/20", "9/4", 8), ("1/4", "9/4", 8), ("9/4", "9/4", 0))]
        self.initial = ([real(1 / g**2) for g in pinned["GAUGE_INPUTS"]]
                        + [real(Fraction(y)**2) for y in pinned["YUKAWA_INPUTS"]])

    def jets(self, state, order):
        """Normalized time derivatives up to order at any state in the box."""
        inverse_gauge = [state[:3]]
        squared_yukawa = [state[3:]]
        squared_gauge = [[1 / value for value in inverse_gauge[0]]]
        yukawa_rate = []
        for k in range(order):
            if k:
                squared_gauge.append([
                    -sum(inverse_gauge[j][i] * squared_gauge[k - j][i]
                         for j in range(1, k + 1)) / inverse_gauge[0][i]
                    for i in range(3)
                ])
            inverse_gauge.append([
                ((base if k == 0 else 0) + dot(row_g, squared_gauge[k])
                 + dot(row_y, squared_yukawa[k])) / (k + 1)
                for base, row_g, row_y in zip(self.slope, self.gauge, self.yukawa)
            ])
            yukawa_rate.append([
                dot(row_y, squared_yukawa[k]) + dot(row_g, squared_gauge[k])
                for row_y, row_g in zip(self.yukawa_self, self.yukawa_gauge)
            ])
            squared_yukawa.append([
                sum(squared_yukawa[j][i] * yukawa_rate[k - j][i]
                    for j in range(k + 1)) / (k + 1)
                for i in range(3)
            ])
        return [g + y for g, y in zip(inverse_gauge, squared_yukawa)]

    def advance(self, state, step):
        padding = (".02", ".02", ".02", ".02", ".00002", ".00002")
        box = [value + arb(0, pad) for value, pad in zip(state, padding)]
        assert all(value > 0 for value in box)
        slope = self.jets(box, 1)[1]
        assert all(abs(step * rate) < real(pad) for rate, pad in zip(slope, padding))
        # The first-exit check bounds the whole step. Integrating its slope
        # tightens the tube used for the remainder and monotonicity checks.
        span = arb(0).union(step)
        tube = [value + span * rate for value, rate in zip(state, slope)]
        assert all(value > 0 for value in tube)
        numerator = (-dot(self.projected_gauge, [1 / x for x in tube[:3]])
                     + dot(self.projected_yukawa, tube[3:]))
        assert numerator > 0

        # Evaluate the degree-five Taylor polynomial with a sixth-order
        # Lagrange remainder for each coordinate.
        remainder = self.jets(tube, 6)[6]
        for term in reversed(self.jets(state, 5)):
            remainder = [coefficient + step * value for coefficient, value in zip(term, remainder)]
        return remainder

    def run(self, times, counts):
        state = self.initial
        previous = arb(0)
        displacement = []
        for end, count in zip(times, counts):
            step = (end - previous) / count
            assert 0 < step <= real("1/8")
            for _ in range(count):
                state = self.advance(state, step)
            baseline = [x + end * slope for x, slope in zip(self.initial[:3], self.slope)]
            delta = [4 * self.pi * (actual - ref) for actual, ref in zip(state[:3], baseline)]
            displacement.append(dot(self.projection, delta) / self.normalization)
            previous = end
        return displacement


def enclose(value, low, high):
    assert real(low) < value < real(high), (low, value.str(18), high)
    return [low, high]


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    ctx.prec = 160
    pinned = source("ch39-cubic-bridge-light-two-loop.py")
    lower, upper = pinned["MATCHING_SCALES"]
    zero_lower, zero_upper = pinned["ZERO_MATCHING_SCALES"]
    scales = (lower, zero_lower, zero_upper, upper, 10**19)
    times = [(arb(scale) / 1000).log() for scale in scales]
    flow = LightFlow(pinned)
    edges = flow.run(times, (256, 1, 1, 1, 128))
    matching = edges[0].union(edges[3])
    samples = edges[1].union(edges[2])

    # Derivative of the reduced rational cubic response is strictly positive.
    cubic = source("ch39-weighted-arc-zero-phase.py")
    response = cubic["response"](3)
    phase = cubic["U"]
    numerator, denominator = response.as_numer_denom()
    cubic["positive_on_unit_interval"](denominator**2)
    cubic["positive_on_unit_interval"](numerator.diff(phase) * denominator
                                      - numerator * denominator.diff(phase))
    eps0, eps1 = [real(str(response.subs(phase, u))) for u in (0, 1)]
    assert 0 < eps0 < eps1
    target_ratio = (1 / eps1).union(1 / eps0)

    # Both sides use the same mass unit. The inherited strict eigenvalue
    # bounds apply to every isometric rank-three compression at every phase.
    spectral = source("ch39-unit-shell-rational-bandwidth.py")["BOUNDS"]
    min_x, max_x = map(real, spectral[-4])
    min_y, max_y = map(real, spectral[2])
    min_ratio, max_ratio = (min_x / max_y).sqrt(), (max_x / min_y).sqrt()
    ratio = min_ratio.union(max_ratio)
    deficit = ((2 * (1 / (eps1 * max_ratio)).log() / flow.pi - edges[3])
               .union(2 * (1 / (eps0 * min_ratio)).log() / flow.pi - edges[0]))
    deficit_at_cap = ((2 * (1 / (eps1 * max_ratio)).log() / flow.pi - edges[3])
                      .union(2 * (1 / (eps0 * max_ratio)).log() / flow.pi - edges[0]))
    broad_deficit_lower = 2 * (1 / (eps1 * max_ratio)).log() / flow.pi - edges[-1]

    # The one-loop-trajectory insertion is replaced by the coupled result.
    gauge_lo, gauge_hi, _, yukawa_lo, yukawa_hi, _ = pinned["verify"]()
    insertion = (gauge_lo + yukawa_lo).union(gauge_hi + yukawa_hi)
    difference = insertion - matching
    assert broad_deficit_lower > real("3.50498")
    result = {
        "matching_scales_GeV": [lower, upper],
        "upward_displacement_at_lower_edge": enclose(edges[0], "0.66057874040", "0.66057874042"),
        "upward_displacement_at_upper_edge": enclose(edges[3], "0.66064914739", "0.66064914741"),
        "upward_displacement_matching_window": enclose(matching, "0.66057874", "0.66064915"),
        "six_pinned_zero_scales_GeV": [zero_lower, zero_upper],
        "upward_displacement_at_six_pinned_zero_scales": enclose(samples, "0.66060657452", "0.66060657454"),
        "cubic_target_mass_ratio": enclose(target_ratio, "21698.4758", "21698.4838"),
        "magnetic_trial_mass_ratio": enclose(ratio, "0.07628", "26.17651"),
        "additional_negative_correction_magnitude": enclose(deficit, "3.61752158", "7.33427910"),
        "magnitude_at_favorable_mass_cap": enclose(deficit_at_cap, "3.61752158", "3.61759224"),
        "one_loop_trajectory_insertion_minus_coupled": enclose(difference, "0.0043902", "0.00455541"),
        "broad_scale_GeV": [1000, scales[-1]],
        "upward_displacement_at_broad_upper_edge": enclose(edges[-1], "0.77318673615", "0.77318673618"),
        "upward_displacement_broad_window": ["0", "0.773187"],
        "broad_deficit_lower_if_high_side_is_held_fixed": "3.50498",
    }
    print(dumps(result, sort_keys=True, indent=2))



if __name__ == "__main__":
    main()
