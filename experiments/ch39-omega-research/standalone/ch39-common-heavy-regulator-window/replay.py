"""Directed certificate for a common proper-time cutoff on the cubic locking spectrum."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import arb, acb, ctx

PACKAGE = "experiments/ch39-omega-research"
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
REGGE = "4c266e926d0d54246296dd8eaa7aae0e52ff6aff"
MIXTURE = "463fbc72bd77337bfe6e10a98a7b35d2c4b36620"
GAUGE = ("0.467453", "0.63811", "1.0583")
MP = arb(122089) * 10**14
L = (115, -333, 218)
W = (5, 3, -8)
WEAK = (0, 1, 0)


def rational(value):
    q = Fraction(value)
    return arb(q.numerator) / q.denominator


LIGHT_BETA = tuple(map(Fraction, ("41/10", "-19/6", "-7")))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def pinned(directory, name, commit, path, digest, offline):
    local = directory / name
    if offline:
        data = local.read_bytes()
    else:
        with urlopen(f"{RAW}/{commit}/{PACKAGE}/{path}", timeout=15) as response:
            data = response.read(100_000)
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"source hash mismatch: {name}")
    if not offline:
        local.write_bytes(data)
    return run_path(str(local))


def heat(rows, order, y):
    return sum(g * n * (arb(1) / (order - 1) if c.is_zero() else (c / y).expint(order))
               for (g, _), n, c in rows)


def heat_trace(rows, y):
    return sum(g * n * (-c / y).exp() for (g, _), n, c in rows)


def newton(rows, y, v):
    return (v / MP)**2 * y * sum(
        rational(Fraction(alpha * n, 6)) * (1 if c.is_zero() else (c / y).expint(2))
        for (_, alpha), n, c in rows) / (2 * arb.pi())


def gauge_rows(low, yukawa, epsilon, indices):
    # Exact beta coefficients. All masses below are squared and in units of v^2.
    h = (0, 2, 3)
    mixed = tuple(5 - index for index in h)
    g_squared = 4 * low**2
    gap = arb(2).sqrt()
    rows = [
        (4 * g_squared, h, "-7/2"),
        ((2 - gap) * g_squared, mixed, "-7/2"),
        ((2 + gap) * g_squared, mixed, "-7/2"),
        (g_squared, (25, 25, 25), "-7/2"),
        (yukawa**2, ("4/5", 0, "1/2"), "4"),
        ((yukawa * epsilon)**2, ("7/10", "3/2", 1), "4"),
        (arb(1), ("2/5", 0, 1), "1/6"),
    ]
    for factor, index in indices.items():
        if len(factor) == 3:
            rows.extend((5 + sign * arb(13).sqrt(), index, "1/6") for sign in (-1, 1))
        elif factor[-1]:
            rows.append((arb(-factor[-1]), index, "1/6"))
    return [(c, tuple(Fraction(beta) * Fraction(index) for index in charges))
            for c, charges, beta in rows]


def projection(rows, vector):
    return [(c, dot(vector, beta) / 2) for c, beta in rows if dot(vector, beta)]


def threshold(terms, y):
    total = arb(0)
    for c, coef in terms:
        arg = c / y
        kernel = arg.upper().expint(1).union(arg.lower().expint(1))
        total += rational(coef) * kernel
    return total


def f_bounds(rows, lo, hi):
    lower, upper = arb(0), arb(0)
    for (g, _), n, c in rows:
        small = arb(1) / 2 if c.is_zero() else (c / lo).expint(3)
        large = arb(1) / 2 if c.is_zero() else (c / hi).expint(3)
        lower += g * n * (small if g > 0 else large)
        upper += g * n * (large if g > 0 else small)
    return lower, upper


def root_bracket(rows, quantity, lower, upper):
    lo, hi = rational(lower), rational(upper)
    assert quantity(rows, lo) < 0 < quantity(rows, hi), (lower, upper, quantity(rows, lo), quantity(rows, hi))
    return lo, hi


def certify_spectrum(rows, tight):
    masses = [c for _, _, c in rows]
    weights = [g * n for (g, _), n, _ in rows]
    assert weights[:9] == [24, 36, 36, 36, 225, -90, -36, -84, 1]
    assert sum(weights) == 446
    assert sum(w for w, c in zip(weights, masses) if c.is_zero()) == -61
    assert sum(w for w in weights if w > 0) == 656
    assert sum(w for w in weights if w < 0) == -210
    # Pair each negative massive term with a positive derivative in H(1/y).
    light_vector, pure_vector = masses[2], masses[4]
    dirac_x, dirac_y = masses[6], masses[7]
    assert 0 < dirac_y < light_vector < 1
    assert all(c >= light_vector for w, c in zip(weights, masses)
               if w > 0 and not c.is_zero() and c is not light_vector)
    assert pure_vector < dirac_x and 225 * pure_vector > 36 * dirac_x
    assert 36 * light_vector * (-(light_vector - dirac_y) * 10).exp() > 84 * dirac_y
    assert -61 + 656 * (-light_vector * 10).exp() < 0
    assert any(c == 48 for c in masses) and all(c <= 48 for c in masses)
    assert sum(c * w for w, c in zip(weights, masses) if w > 0) < 2300

    if not tight:
        root_bracket(rows, lambda rows, y: heat(rows, 3, y), "2.65", "2.68")
    min_interval = ("1.707", "1.708") if tight else ("1.70", "1.72")
    min_bound = 82 if tight else 87
    derivative_lo, derivative_hi = root_bracket(rows, heat_trace, *min_interval)
    assert f_bounds(rows, derivative_lo, derivative_hi)[0] * derivative_hi**2 > -min_bound
    def volume(y):
        y = rational(y)
        return y**2 * heat(rows, 3, y)

    if tight:
        assert volume("1.71") < -80
        assert volume("48") > 426600
        assert volume("12") > 16500
        assert volume("5") > 1180
        assert volume("9") > 7580
        print("central V minimum > -82, with sample < -80. V(12)>16500 and V(48)>426600.")
    else:
        print("input box: 2.65 < y_* < 2.68, V minimum > -87")
    return tuple(map(Fraction, min_interval)), min_bound


def certify_projection(rows, gauge, goal, min_interval, min_bound):
    # The W and L light contractions are exactly 67 and 0.
    assert dot(W, LIGHT_BETA) == 67 and dot(L, LIGHT_BETA) == 0
    beta_total = tuple(LIGHT_BETA[i] + sum(beta[i] for _, beta in gauge) for i in range(3))
    assert beta_total == (Fraction(-589, 6),) * 3
    terms = projection(gauge, L)
    assert sum(coef for _, coef in terms) == 0
    # Raw four-dimensional kernel and its asymptotic logarithmic limit.
    asymptote = -sum(rational(coef) * c.log() for c, coef in terms)
    assert abs(asymptote - goal - 2) < 10, asymptote - goal
    negative_mass_sum = sum(rational(-coef) * c for c, coef in terms if coef < 0)
    assert negative_mass_sum < 6000
    # For 0<y<=1/8 discard all the positive terms in P.
    start = Fraction(1, 8)
    lower_p = threshold([(c, coef) for c, coef in terms if coef < 0], rational(start))
    assert lower_p - goal - min_bound * rational("0.05") > 5
    # For intermediate y, use monotonicity of V on either side of its minimum.
    # For P, a term's derivative in log(y) has absolute value at most |coef|.
    slope_lower = sum(-coef for _, coef in terms if coef < 0)
    min_lo, min_hi = min_interval
    for octave in range(7):
        left = start * 2**octave
        step = left / 256
        for j in range(256):
            low, high = left + j * step, left + (j + 1) * step
            y = rational(low)
            if high <= min_lo:
                endpoint = rational(high)
                volume_lower = endpoint**2 * heat(rows, 3, endpoint)
            elif low >= min_hi:
                volume_lower = y**2 * heat(rows, 3, y)
            else:
                volume_lower = arb(-min_bound)
            lower_p = threshold(terms, y) - rational(slope_lower * step / low)
            margin = lower_p - goal + volume_lower / 20
            assert margin > 5, (str(low), str(high), margin)
    # For y>=16, E1(s)=-gamma-log(s)+delta(s), 0<=delta(s)<=s.
    # Both components of this lower bound are increasing there.
    assert asymptote - goal - rational(Fraction(6000, 16)) + (
        223 * 16**2 - 2300 * 16) / arb(20) > 5
    print("all-y regulated L margin: P(y) - L.goal + V(y)/20 > 5")


def certify_refit(make_rows, scalars, indices, epsilon, targets):
    # An explicitly different fit, at y=1, using the same proper-time kernel.
    y = arb(1)
    low_min, low_max = rational(".586"), rational(".588")
    low_range = low_min.union(low_max)
    x_min, x_max = rational("1.050"), rational("1.053")
    x_range = x_min.union(x_max)
    l_goal, w_goal = dot(L, targets), dot(W, targets)

    def weak_residual(low, x):
        gauge = gauge_rows(low, x, epsilon, indices)
        light = (w_goal - threshold(projection(gauge, W), y)) / 67
        weak_threshold = threshold(projection(gauge, WEAK), y)
        return (8 * arb.pi()**2 / low**2 + rational(LIGHT_BETA[1]) * light
                + weak_threshold - targets[1]), light

    # L residual is strictly increasing in x>0 because epsilon<1.
    for x, sign in ((x_min, -1), (x_max, 1)):
        value = threshold(projection(gauge_rows(low_range, x, epsilon, indices), L), y)
        assert sign * (value - l_goal) > 0, (x, value - l_goal)
    residual_min, _ = weak_residual(low_min, x_range)
    residual_max, _ = weak_residual(low_max, x_range)
    assert residual_min > 0 > residual_max, (residual_min, residual_max)

    _, light = weak_residual(low_range, x_range)
    # Recover v by the strictly increasing half-E1((1 TeV/v)^2).
    vmin, vmax = arb("1.02e15"), arb("1.05e15")
    assert ((1000 / vmin)**2).expint(1) / 2 < light
    assert ((1000 / vmax)**2).expint(1) / 2 > light
    g = 2 * low_range
    rows = make_rows(arb(1), g, g, x_range, x_range * epsilon, arb(1), scalars, True)
    v_range = vmin.union(vmax)
    vacuum = -(v_range / MP)**4 * heat(rows, 3, y) / (4 * arb.pi())
    b = 1 - newton(rows, y, v_range)
    assert rational("1e-16") < vacuum < rational("4e-16")
    assert rational(".9999997") < b < rational("1.0000003")
    assert all(c < 48 for (_, _), _, c in rows if c != 48)
    print("refit, Q/v=1: .586<g_low<.588, 1.050<|x_a|<1.053,")
    print("1.02e15<v/GeV<1.05e15, 1e-16<Lambda G<4e-16, |b-1|<3e-7")


def certify(directory, offline):
    ctx.prec = 200
    regge = pinned(directory, "regge.py", REGGE, "standalone/ch39-regge-all-actual-zeros/replay.py",
                   "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf", offline)
    regge["verify_inputs"](directory, offline)
    mixture = pinned(directory, "mixtures.py", MIXTURE,
                     "standalone/ch39-locking-gravity-supertrace/replay.py",
                     "5eceb3b3c12c77c4bbf51e66872a0146b90d0f3a151637222dca2584df2bcfa4", offline)
    hierarchy = run_path(str(directory / "ch39-shell-zero-mass-hierarchy.py"))
    graph = run_path(str(directory / "ch39-weighted-arc-zero-phase.py"))
    scalar_spectrum = run_path(str(directory / "ch39-locking-scalar-spectrum.py"))
    vector = pinned(directory, "ch39-locking-vector-spectrum.py", regge["PIN"],
                    "replay/ch39-locking-vector-spectrum.py",
                    "65a4b48c33fe8948d00061838a210c84020d4d659a041362750600e56909bf40", offline)
    vector["verify"]()
    _, inputs, fit = hierarchy["parameters"]()
    assert all((target - 4 * arb.pi() / rational(g)**2).contains(0)
               for target, g in zip(inputs, GAUGE, strict=True))
    spectrum, indices = scalar_spectrum["spectrum"]()
    scalars = regge["scalar_masses"](spectrum)
    make_rows = mixture["heat_rows"]
    eps, _ = regge["verify_response"](graph)

    first = acb.zeta_zero(1)
    assert first.real == rational("1/2")
    assert rational("14.13").zeta_nzeros() == 0
    assert rational("14.13") < first.imag < rational("14.14")
    assert rational("14.14").zeta_nzeros() == 1

    def phase(gamma):
        return 1 - 1 / (2 * (gamma**2 + rational("1/4")))

    eps_range = eps(phase(first.imag)).union(eps(arb(1)))
    assert rational("4.6086186281e-5") < eps_range < rational("4.6086186338e-5")

    def matched(epsilon, inverse):
        low, v, log_x, g5, g10 = fit(epsilon, arb(1), inverse)
        x = log_x.exp()
        rows = make_rows(arb(1), g5, g10, x, epsilon * x, arb(1), scalars, True)
        return low, v, x, rows

    low, v, x, rows = matched(eps_range, inputs)
    # Exact mass ratios enclose all actual heights by monotonicity of the phase and response.
    assert rational("7.60578e14") < v < rational("7.60580e14")
    assert rational("1.33747") < x < rational("1.33749")
    assert rational("6.163e-5") < x * eps_range < rational("6.166e-5")
    assert rational("4.687e10") < v * x * eps_range < rational("4.690e10")
    assert rational(".94850") < rows[2][2].sqrt() < rational(".94851")
    assert rational("5.269e15") < arb(48).sqrt() * v < rational("5.271e15")
    minimum = certify_spectrum(rows, tight=True)
    eps_lower = rational("4.6086186281e-5")
    eps_upper = rational("4.6086186338e-5")
    step = (eps_upper - eps_lower) / 128
    for i in range(128):
        e = (eps_lower + i * step).union(eps_lower + (i + 1) * step)
        _, _, _, subrows = matched(e, inputs)
        root_bracket(subrows, lambda rows, y: heat(rows, 3, y), "2.664210", "2.664213")
    print("all-height central root: 2.664210 < y_* < 2.664213")
    assert (rational("2.664210") / 48).sqrt() > rational(".2355936")
    assert rational("2.664210").sqrt() > rational("1.6322407")
    assert rational("2.664213").sqrt() < rational("1.6322418")
    assert (rational("2.664213") / 48).sqrt() < rational(".2355939")
    print("central masses in GeV:",
          "v", v.str(9), "lightest heavy", (v*x*eps_range).str(9))
    target = [2 * arb.pi() * q for q in inputs]
    certify_projection(rows, gauge_rows(low, x, eps_range, indices), dot(L, target), *minimum)

    # Vary all three inputs independently across a box containing the Regge retuning.
    rel = rational("0.000000006")
    factor = (1 - rel).union(1 + rel)
    shifted = [4 * arb.pi() / (rational(g) * factor)**2 for g in GAUGE]
    low_s, v_s, x_s, rows_s = matched(eps_range, shifted)
    shifted_minimum = certify_spectrum(rows_s, tight=False)
    assert rational("7.60e14") < v_s < rational("7.61e14")
    shifted_target = dot(L, [2 * arb.pi() * q for q in shifted])
    certify_projection(rows_s, gauge_rows(low_s, x_s, eps_range, indices), shifted_target, *shifted_minimum)

    scalar_mass_sum = 6 + sum(-factor[1] * n for factor, n in spectrum.items())
    assert scalar_mass_sum == 1506
    assert sum(n for (g, _), n, _ in rows if g == 1) == 299
    assert next(beta for c, beta in gauge_rows(low, x, eps_range, indices) if c == 48) == (0, 0, 0)
    assert any(c == 12 and any(beta) for c, beta in gauge_rows(low, x, eps_range, indices))
    y_mev = rational("1e-61") * (MP / v)**2
    assert y_mev < rational("2.58e-53")
    assert 105 * y_mev**2 / 426600 < rational("1.7e-109")
    assert (MP * rational("1e-61").sqrt()) / (v * x * eps_range) < rational("8.3e-23")
    assert Fraction("56.5") - Fraction(1506, 48) == Fraction("25.125")
    assert Fraction(82, 82 + 426600) < Fraction("0.000193")
    assert Fraction(82, 82 + 16500) < Fraction("0.00495")
    assert (-arb(12)/5).exp() + rational(Fraction(82, 82+1180)) < rational(".161")
    assert (-arb(48)/9).exp() + rational(Fraction(82, 82+7580)) < rational(".017")
    # Fixed-spectrum common gravity-law counterexample, with a freely chosen bare b.
    yl, yh, p_high = rational("1.71"), arb(48), rational("0.0001")
    mixed = (1-p_high) * yl**2 * heat(rows, 3, yl) + p_high * yh**2 * heat(rows, 3, yh)
    mixed_b = 1 - ((1-p_high)*newton(rows, yl, v) + p_high*newton(rows, yh, v))
    assert mixed < -37 and abs(mixed_b - 1) < rational("1e-7")
    print("fixed-spectrum law: mixture volume < -37 with high probability 1e-4 and |b-1|<1e-7")

    gamma, _ = regge["adjacent_ordinates"]()
    ordinal_epsilon = eps(phase(gamma))
    _, _, _, rows_7003 = matched(ordinal_epsilon, inputs)
    root_bracket(rows_7003, lambda rows, y: heat(rows, 3, y), "2.66421114082", "2.66421114084")
    print("ordinal 7003 fixed-spectrum threshold: 2.66421114082 < y_* < 2.66421114084")
    certify_refit(make_rows, scalars, indices, ordinal_epsilon, target)
    print("certificate passed")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="read the eight hash-checked source files locally")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    if args.pins:
        certify(args.pins, offline=True)
    else:
        with TemporaryDirectory() as temporary:
            certify(Path(temporary), offline=False)
