"""Certify the signed gauge residual for the fixed monic heavy spectrum."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
from urllib.request import urlopen

from flint import acb, acb_mat, arb, ctx

from zeros import COUNT, HEIGHT, height_box, ordinate_blocks

RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
ANCHOR = (
    "dddd962e13793d2321c3d68979c9350863ba709d",
    "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
    "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579",
)
REGGE = (
    "4c266e926d0d54246296dd8eaa7aae0e52ff6aff",
    "standalone/ch39-regge-all-actual-zeros/replay.py",
    "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf",
)
WINDOW = (
    "48eca43c1ecb0f793d7bcca4fc68da3d6d388a71",
    "standalone/ch39-prime-window-regge/certificate.json",
    "310bce5f463c14316e937fa085b14020b5307cc449152be2f639873e351dd9ab",
)
SHIFT = Fraction(1823, 60)
SLOPE = Fraction(53, 50)
CROSSING = Fraction(127, 100)
NEWTON_TOL = Fraction(44, 10**8)
CHARGES = (-4, 6, 1)
PIVOT = 2
ROWS = (0, 1, 3, 4, 5)
POWERS = tuple(combinations_with_replacement(range(3), 2))


def read_pin(pin, directory):
    commit, path, digest = pin
    if directory is None:
        with urlopen(f"{RAW}/{commit}/{RESEARCH}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (directory / commit / path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch: {commit}:{path}")
    return raw


def load(pin, directory):
    raw = read_pin(pin, directory)
    path = pin[1]
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(raw, path, "exec"), namespace)
    return namespace


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def enclosure(value, places=8):
    scale = 10**places
    return [int((value.lower() * scale).floor().unique_fmpz()),
            int((value.upper() * scale).ceil().unique_fmpz())]


def column(matrix, j):
    return [matrix[i, j] for i in range(matrix.nrows())]


def columns(*vectors):
    return acb_mat(list(map(list, zip(*vectors, strict=True))))


def full_det(selector, terms, z, w):
    a, b = selector["matrices"](terms, z, w)
    p = a - 15 * acb_mat([[int(i == j) for j in range(6)] for i in range(6)])
    u = columns([int(i == PIVOT) for i in range(6)], column(a - b, PIVOT))
    pu = p * u
    ppu = p * pu
    return columns(*[column(matrix, j) for matrix in (u, pu, ppu) for j in (0, 1)]).det()


def minor_determinant(*vectors):
    # Coefficient minors can be identically singular. Division-free Laplace
    # expansion avoids interval pivoting on those minors.
    @cache
    def expand(rows):
        if not rows:
            return acb(1)
        vector = vectors[len(vectors) - len(rows)]
        value = acb(0)
        for j, row in enumerate(rows):
            if not vector[row].is_zero():
                term = vector[row] * expand(rows[:j] + rows[j + 1:])
                value += -term if j % 2 else term
        return value

    return expand(tuple(range(len(vectors))))


class KrylovDeterminant:
    def __init__(self, terms):
        assert all(
            (m, n) in {(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)}
            and ((m, n) == (0, 0) or (i, j) in {
                (0, PIVOT), (1, PIVOT), (PIVOT, 0), (PIVOT, 1)
            })
            for i, j, m, n in terms
        )
        zero = acb(0)
        h_const = [terms.get((i, PIVOT, 0, 0), zero) for i in ROWS]
        # The two arms of the pivot star carry both clock variables.
        self.arms = [
            (h_const[i], [(m, n, c) for (row, col, m, n), c in terms.items()
                          if row == i and col == PIVOT and (m or n)])
            for i in (0, 1)
        ]
        h_const[:2] = [zero, zero]
        h = acb_mat([[terms.get((i, j, 0, 0), zero) - 15 * int(i == j)
                      for j in ROWS] for i in ROWS])
        basis = [list(map(acb, (int(i == k) for i in range(5)))) for k in (0, 1)]
        d_vectors = columns(*basis)
        h_vectors = columns(*basis, h_const)
        hd = h * d_vectors
        hh = h * h_vectors
        hhd = h * hd
        coefficients = {(k, i, j): acb(0) for k in range(4) for i, j in POWERS}
        for k1, k2, k3, i, j in product(range(2), range(2), range(2), range(3), range(3)):
            key = (k1 + k2 + k3, *sorted((i, j)))
            coefficients[key] += minor_determinant(
                column(d_vectors, k1), column(h_vectors, i), column(hd, k2),
                column(hh, j), column(hhd, k3),
            )
        self.coefficients = [[coefficients[k, i, j] for i, j in POWERS] for k in range(4)]

    def evaluate(self, z, w):
        clocks = {(1, 0): z, (-1, 0): z.conjugate(),
                  (0, 1): w, (0, -1): w.conjugate()}
        h = []
        d = []
        for constant, terms in self.arms:
            arm = constant
            diff = acb(0)
            for m, n, coefficient in terms:
                clock = clocks[m, n]
                arm += coefficient * clock
                diff += coefficient * acb(0, 2 * clock.imag)
            h.append(arm)
            d.append(diff)
        h.append(acb(1))
        d0, d1 = d
        d00, d11 = d0 * d0, d1 * d1
        cubics = [d00 * d0, d00 * d1, d0 * d11, d11 * d1]
        quadratics = [h[i] * h[j] for i, j in POWERS]
        return sum(
            cubic * sum(c * weight for c, weight in zip(row, quadratics, strict=True))
            for cubic, row in zip(cubics, self.coefficients, strict=True)
        )


def gauge_inputs(pins):
    anchor = load(ANCHOR, pins)
    selector = load(anchor["SELECTOR"], pins)
    joint = load(anchor["JOINT"], pins)
    sources = {key: load(pin, pins) for key, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](sources)
    geometry = selector["shell"]()
    terms = [selector["orbit_terms"](geometry, q) for q in CHARGES]
    _, quadratic, linear = selector["selector"](dict(zip(CHARGES, terms, strict=True)))

    def target_bounds(lower_height):
        u_start = 1 - Fraction(2, 4 * lower_height**2 + 1)
        epsilon = gauge.epsilon_at(u_start).union(gauge.epsilon[1])
        low, _, time = gauge.high_side(epsilon)
        v = 1000 * time.exp()
        delta = gauge.light_displacement(time)
        target = -epsilon.log() - anchor["dot"](joint["L"], delta) / 804
        return v, low, target

    regge = load(REGGE, pins)
    window = json.loads(read_pin(WINDOW, pins))
    assert regge["MP"] == "1.22089e19"
    # Reduce the Regge matching linear forms to those of Gauge.high_side.
    h = (0, 2, 3)
    l_form, w_form = joint["L"], joint["W"]
    assert sources["light"]["GAUGE_INPUTS"] == tuple(map(Fraction, ("0.467453", "0.63811", "1.0583")))
    assert sum(l_form) == sum(w_form) == 0
    assert sum(x * y for x, y in zip(l_form, h, strict=True)) == -12
    assert sum(x * y for x, y in zip(w_form, h, strict=True)) == -18
    regge_form = [
        Fraction(134, 7) * Fraction(15, 48)
        * (d - Fraction(109, 15 * 67) * w)
        for d, w in zip((1, -1, 0), w_form, strict=True)
    ]
    assert regge_form == [Fraction(n, 42) for n in l_form]
    assert Fraction(134, 7) == Fraction(804, 42)
    assert SHIFT == 30 + Fraction(1, 4) + Fraction(2, 15)
    factor = 4 * arb.pi() / (3 * arb(5).sqrt())
    mp = arb(regge["MP"])

    def constants(lower_height):
        v, low, target = target_bounds(lower_height)
        assert 0 < v < arb("7.63e14") and 0 < low
        bare_factor = factor * (v / (mp * low))**2
        cap = ball(Fraction(90, 67)) * ((4 * arb.pi()).sqrt() * v / 1000).log()
        return target, bare_factor, cap

    limits = constants(14)
    tail = constants(HEIGHT)
    newton_cap = window["model"]["absolute_induced_Newton_cap_enclosure"][1]
    assert Fraction(newton_cap, 10**15) < NEWTON_TOL
    return selector, terms, [quadratic, linear], limits, tail, window


def certify(pins, blocks):
    selector, terms, cubic, limits, tail, window = gauge_inputs(pins)
    target, bare_factor, mass_cap = limits
    tail_target, tail_factor, tail_cap = tail
    slope, crossing, shift = map(ball, (SLOPE, CROSSING, SHIFT))
    tail_b = tail_factor * (HEIGHT**2 + shift)
    tail_slack = tail_target - tail_cap - slope * (crossing - tail_b)
    assert mass_cap < 39 and tail_cap < 39 and tail_b > 30
    assert tail_target > ball("8.94")
    assert ball("8.94") - 39 - slope * (crossing - 30) > 0
    assert tail_slack > ball("1.26")
    determinants = [KrylovDeterminant(t) for t in terms]
    theta = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    alpha, beta = (angle - theta[0] for angle in theta[1:])
    minimum = None
    minimum_log = None
    cap_count = 0
    records = []
    checked = 0
    for first, rows in blocks:
        assert first == checked + 1
        block_min = None
        for ordinal, endpoints in enumerate(rows, start=first):
            gamma = height_box(*endpoints)
            b = bare_factor * (gamma**2 + shift)
            raw_cap_slack = target - mass_cap - slope * (crossing - b)
            logs = []
            for q, t, determinant in zip(CHARGES, terms, determinants, strict=True):
                z, w = (acb(0, q * gamma * freq).exp() for freq in (alpha, beta))
                value = determinant.evaluate(z, w)
                if ordinal in (1, 8049, COUNT):
                    reference = full_det(selector, t, z, w)
                    assert (reference - value).contains(0) and not reference.contains(0)
                absolute = abs(value)
                assert absolute > 0, (ordinal, q, absolute)
                logs.append(absolute.log())
            x, e, c = logs
            log_ratio = (x + (23 * e - 90 * c) / 67) / 3
            if ordinal == 1:
                assert ball("42.7231737") < log_ratio.exp() < ball("42.7231738")
            log_slack = target - log_ratio - slope * (crossing - b)
            if minimum_log is None or log_slack.lower() < minimum_log[0].lower():
                minimum_log = (log_slack, ordinal)
            if raw_cap_slack.lower() > log_slack.lower():
                slack = raw_cap_slack
                cap_count += 1
            else:
                slack = log_slack
            if minimum is None or slack.lower() < minimum[0].lower():
                minimum = (slack, ordinal)
            if block_min is None or slack.lower() < block_min[0].lower():
                block_min = (slack, ordinal)
        checked += len(rows)
        records.append([first, checked, block_min[1], enclosure(block_min[0])])

    assert checked == COUNT
    assert minimum[0] > 0, (minimum, minimum_log)
    newton_residual = slope * (crossing - 1 - ball(NEWTON_TOL))
    assert newton_residual > ball("0.2861995")
    fixed_residuals = {}
    for key in ("W", "W_P19"):
        mean_cap = ball(Fraction(window["cutoffs"]["8192"][key]["all_positive_mean_b"][1], 10**15))
        lower_bound = slope * (crossing - mean_cap)
        assert lower_bound > ball("1.3247")
        fixed_residuals[key] = enclosure(lower_bound)
    return {
        "evidence": "conditional written proof and directed interval certificate",
        "cutoff_height": HEIGHT,
        "full_strip_positive_zero_count": checked,
        "slope": str(SLOPE),
        "intercept_b": str(CROSSING),
        "cubic_coefficients_ticks_1e-8": [enclosure(c) for c in cubic],
        "target_interval_ticks_1e-8": enclosure(target),
        "tail_target_interval_ticks_1e-8": enclosure(tail_target),
        "bare_factor_interval_ticks_1e-23": enclosure(bare_factor, 23),
        "mass_log_cap_interval_ticks_1e-8": enclosure(mass_cap),
        "tail_b_at_cutoff_ticks_1e-8": enclosure(tail_b),
        "tail_slack_at_cutoff_ticks_1e-8": enclosure(tail_slack),
        "finite_pointwise_slack_bound_ordinal": minimum[1],
        "finite_pointwise_slack_witness_interval_ticks_1e-8": enclosure(minimum[0]),
        "determinant_only_minimum_ordinal": minimum_log[1],
        "determinant_only_slack_witness_interval_ticks_1e-8": enclosure(minimum_log[0]),
        "rows_with_stronger_mass_cap": cap_count,
        "block_first_last_minimum_ordinal_and_enclosure_ticks_1e-8": records,
        "signed_mean_lower_bound_at_newton_cap_ticks_1e-8": enclosure(newton_residual),
        "fixed_marginal_signed_mean_lower_bounds_ticks_1e-8": fixed_residuals,
        "original_unification_questions_solved": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs at <commit>/<research-relative path>")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    print(json.dumps(certify(args.pins, ordinate_blocks()), indent=2))


if __name__ == "__main__":
    main()
