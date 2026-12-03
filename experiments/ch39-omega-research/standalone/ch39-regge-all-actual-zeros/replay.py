"""Certify the fixed cubic bridge with its original bare Regge coefficient."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, arb, ctx
from sympy import Matrix, Poly, Rational, fraction

PIN = "8a5804de60e7dc26277c3913c9654073b1be9847"
ROOT = f"https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/{PIN}"
PACKAGE = "experiments/ch39-omega-research"
SOURCES = {
    "ch39-weighted-arc-zero-phase.py": "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
    "ch39-shell-zero-mass-hierarchy.py": "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4",
    "ch39-locking-coupling-match.py": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "ch39-locking-scalar-spectrum.py": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "supertrace.py": "524f415fde236f9973337ce1032ff84154dcc0fd79b9deb2489d1bce1dca26ff",
}
MP = "1.22089e19"
MASS_CAP = "2e-7"
VECTOR_CAP = "2.5e-8"


def verify_inputs(directory, offline):
    for name, digest in SOURCES.items():
        file = directory / name
        if offline:
            data = file.read_bytes()
        else:
            path = f"replay/{name}" if name != "supertrace.py" else (
                "standalone/ch39-locking-gravity-supertrace/replay.py"
            )
            with urlopen(f"{ROOT}/{PACKAGE}/{path}", timeout=15) as response:
                data = response.read(100_000)
        assert sha256(data).hexdigest() == digest, name
        if not offline:
            file.write_bytes(data)


def verify_response(graph):
    graph["graph_blocks"]()
    u = graph["U"]
    num, den = fraction(graph["response"](3))
    derivative_num = num.diff(u) * den - num * den.diff(u)
    for expression in (den, derivative_num):
        p = Poly(expression, u)
        assert p.eval(0) * p.eval(1) > 0
        assert p.count_roots(0, 1) == 0
    assert derivative_num.subs(u, 0) > 0

    def epsilon(arg):
        evaluate = graph["evaluated"]
        return evaluate(num, arg) / evaluate(den, arg)

    first, last = epsilon(arb(0)), epsilon(arb(1))
    assert arb("4.60e-5") < first < last < arb("4.61e-5")
    return epsilon, first.union(last)


def scalar_masses(spectrum):
    assert spectrum == {(1, 0): 112, (1, -2): 66, (1, -4): 49, (1, -6): 96,
                        (1, -10): 14, (1, -12): 14, (1, -48): 1, (1, -10, 12): 24}
    masses = [(arb(-factor[-1]), n) for factor, n in spectrum.items()
              if len(factor) == 2 and factor[-1]]
    masses.extend((5 + sign * arb(13).sqrt(), spectrum[1, -10, 12]) for sign in (-1, 1))
    assert sum(n for _, n in masses) == 288
    assert all(0 < z <= 48 for z, _ in masses)
    return masses


def verified_rows(make_rows, fit, epsilon, scalars, inputs):
    low, v, log_yukawa, g5, g10 = fit(epsilon, arb(1), inputs)
    yukawa = log_yukawa.exp()
    assert arb(".618") < low < arb(".621") and g5 > 0 and g10 > 0
    assert arb("7.59e14") < v < arb("7.63e14")
    assert arb("1.33") < yukawa < arb("1.35")
    assert 0 < epsilon < 1 and v * yukawa * epsilon > 1000
    assert 3 * g5**2 + g10**2 < 48 and yukawa**2 < 48
    mp = arb(MP)
    assert 48 * (v / mp)**2 < arb(MASS_CAP)
    rows = make_rows(v, g5, g10, yukawa, yukawa * epsilon, mp, scalars, True)
    assert all(z.is_zero() or arb("1e-18") < z < arb(MASS_CAP) for _, _, z in rows)
    assert all(z < arb(VECTOR_CAP) for (_, six_a), _, z in rows if six_a < 0)
    return rows


def adjacent_ordinates():
    first, second = acb.zeta_zeros(7003, 2)
    assert first.real == second.real == arb("1/2")
    a, b = first.imag, second.imag
    lo, mid, hi = arb("7267.02"), arb("7267.5"), arb("7267.86")
    assert lo < a < mid < b < hi
    assert [h.zeta_nzeros() for h in (lo, mid, hi)] == [7002, 7003, 7004]
    return a, b


def bare_scale(fit, gamma, epsilon, inputs):
    low, v, *_ = fit(epsilon, arb(1), inputs)
    geom = 3 * arb(5).sqrt() / 2
    clock = gamma**2 + arb("1/4") + 30 + arb("2/15")
    return (v / low) * (2 * arb.pi() * clock / geom).sqrt()


def verify_gap(rows, b_low, b_high):
    g = sum(n * g for (g, _), n, _ in rows)
    g_plus = sum(n * g for (g, _), n, _ in rows if g > 0)
    six_alpha = sum(n * a for (_, a), n, _ in rows)
    six_a_plus = sum(n * a for (_, a), n, _ in rows if a > 0)
    six_a_minus = sum(-n * a for (_, a), n, _ in rows if a < 0)
    six_massive_a_minus = sum(-n * a for (_, a), n, z in rows if a < 0 and not z.is_zero())
    assert (g, g_plus, six_alpha, six_a_plus, six_a_minus, six_massive_a_minus) == (
        446, 656, 23, 404, 381, 333
    )
    alpha, a_plus, a_minus, massive_a_minus = (
        arb(count) / 6 for count in (six_alpha, six_a_plus, six_a_minus, six_massive_a_minus)
    )
    ir = [(g, a, n) for (g, a), n, z in rows if z.is_zero()]
    assert sum(n * g for g, _, n in ir) == -61
    assert sum(n * a for _, a, n in ir) == 2

    two_pi = 2 * arb.pi()
    beta = arb(g) / 2
    tilt = g_plus * arb(MASS_CAP)
    joint_window = max(a_plus, a_minus) * tilt / (two_pi * beta)
    assert joint_window < arb("6.31e-6")
    assert arb("6.22e-5") < 1 - b_low < arb("6.23e-5")
    assert arb("1.657e-4") < b_high - 1 < arb("1.659e-4")
    minimum_mean = two_pi * (1 - b_low) / a_plus
    assert minimum_mean > tilt / beta

    def curvature_bound(mean):
        return -(beta * mean**2 - tilt * mean) / (2 * two_pi)

    weak_bound = curvature_bound(minimum_mean)
    assert weak_bound < arb("-5.3e-10")
    mean = arb("9.85e-5")
    vector_cap = arb(VECTOR_CAP)
    upper_a = alpha * mean + massive_a_minus * vector_cap * (1 + (mean / vector_cap).log())
    assert mean > tilt / beta and mean > vector_cap and upper_a < two_pi * (1 - b_low)
    improved_bound = curvature_bound(mean)
    assert improved_bound < arb("-1.70e-7")
    negative_dip = a_plus**2 * arb(MASS_CAP) / (two_pi * alpha)
    assert negative_dip < arb("3.77e-5") and b_high - negative_dip - 1 > arb("1.28e-4")
    print("Joint b window radius", joint_window.str(9), "low ordinal bounds",
          weak_bound.str(9), improved_bound.str(9), "high ordinal Newton shortfall",
          (b_high - negative_dip - 1).str(9))


def verify_witness(moments, rows, b_low):
    target = 2 * arb.pi() * (1 - b_low)
    left, right = Fraction("1e-4"), Fraction("1.1e-4")

    def residual(x):
        point = arb(x.numerator) / x.denominator
        sr, _ = moments(rows, point)
        return point * sr - target

    assert residual(left) < 0 < residual(right)
    for _ in range(35):
        mid = (left + right) / 2
        value = residual(mid)
        assert value < 0 or value > 0
        if value < 0:
            left = mid
        else:
            right = mid
    x = (arb(left.numerator) / left.denominator).union(arb(right.numerator) / right.denominator)
    _, s0 = moments(rows, x)
    coupling = -x**2 * s0 / (4 * arb.pi())
    assert arb("-1.885e-7") < coupling < arb("-1.884e-7")
    print("Ordinal 7003 single-cutoff witness", x.str(11), coupling.str(10))


def verify_retuning(fit, make_rows, scalars, inputs, gamma, epsilon, bare):
    # Differentiate the two pinned linear formulas for t0 and z, with epsilon held fixed.
    t0 = Matrix([[5, 3, -8]]) / 67
    r0 = Rational(15, 16) * (Matrix([[1, -1, 0]]) - Rational(109, 15) * t0)
    z = Rational(134, 21) * r0
    assert 2 * (t0 - (1 + Rational(63, 67)) * z) == Matrix([[-220, 648, -428]]) / 21
    assert (1 + Rational(63, 67)) * Rational(134, 7) == Rational(260, 7)

    mp = arb(MP)
    pi = arb.pi()
    assert mp * (1 - arb("0.000014e19") / mp) > bare
    delta_log = (mp / bare).log()
    delta = 7 * delta_log / (216 * pi)
    ratio = (inputs[1] / (inputs[1] + delta)).sqrt()
    assert arb("-5.21e-9") < ratio - 1 < arb("-5.19e-9")
    print("Ordinal 7003 log retuning", delta_log.str(12), "relative g2 shift", (ratio - 1).str(10))

    # The whole retuning interval keeps the same phase, field census and mass hierarchy.
    bracket = arb("1e-8")
    changes = []
    for b in (1 - bracket, 1 + bracket):
        change = 7 * (mp * b.sqrt() / bare).log() / (216 * pi)
        shifted = [inputs[0], inputs[1] + change, inputs[2]]
        computed_b = (bare_scale(fit, gamma, epsilon, shifted) / mp)**2
        assert (computed_b - b).contains(0)
        assert abs((inputs[1] / shifted[1]).sqrt() - 1) < arb("5.3e-9")
        changes.append(change)
    assert changes[0] < delta < changes[1]
    shifted_range = [inputs[0], inputs[1] + changes[0].union(changes[1]), inputs[2]]
    rows = verified_rows(make_rows, fit, epsilon, scalars, shifted_range)

    # At x <= 10^-61, each massive exponential is <= x/(x+z).
    x_left, x_right = arb("1e-62"), arb("1e-61")
    suppression = x_right / (x_right + arb("1e-18"))
    g_abs_massive = sum(n * abs(g) for (g, _), n, z in rows if not z.is_zero())
    six_a_abs_massive = sum(n * abs(a) for (_, a), n, z in rows if not z.is_zero())
    assert g_abs_massive * suppression < 1
    assert six_a_abs_massive * suppression / 6 < arb("1/12")
    assert 31 * x_left**2 / (4 * pi) < arb("1e-122") < 30 * x_right**2 / (4 * pi)
    assert (arb(404) / 6) * x_right / (2 * pi) < bracket
    print("Retuned positive-vacuum witness exists for x in", x_left.str(2), x_right.str(2))


def verify(directory):
    ctx.prec = 200
    source = {name: run_path(str(directory / name)) for name in (
        "ch39-weighted-arc-zero-phase.py", "ch39-shell-zero-mass-hierarchy.py",
        "ch39-locking-scalar-spectrum.py", "supertrace.py"
    )}
    _, inputs, fit = source["ch39-shell-zero-mass-hierarchy.py"]["parameters"]()
    assert all((x - 4 * arb.pi() / arb(g)**2).contains(0)
               for x, g in zip(inputs, (".467453", ".63811", "1.0583")))
    spectrum, _ = source["ch39-locking-scalar-spectrum.py"]["spectrum"]()
    scalars = scalar_masses(spectrum)
    epsilon, all_responses = verify_response(source["ch39-weighted-arc-zero-phase.py"])
    make_rows = source["supertrace.py"]["heat_rows"]
    verified_rows(make_rows, fit, all_responses, scalars, inputs)
    gamma_low, gamma_high = adjacent_ordinates()
    eps_low, eps_high = [epsilon(1 - 1 / (2 * (g**2 + arb("1/4")))) for g in (gamma_low, gamma_high)]
    bare_low = bare_scale(fit, gamma_low, eps_low, inputs)
    bare_high = bare_scale(fit, gamma_high, eps_high, inputs)
    assert -arb(".00003933") < bare_low / arb("1.2209e19") - 1 < -arb(".00003931")
    assert arb(".00007468") < bare_high / arb("1.2209e19") - 1 < arb(".00007471")
    b_low, b_high = [(mass / arb(MP))**2 for mass in (bare_low, bare_high)]
    print("Ordinate and b at 7003", gamma_low.str(17), b_low.str(17))
    print("Ordinate and b at 7004", gamma_high.str(17), b_high.str(17))
    rows = verified_rows(make_rows, fit, eps_low, scalars, inputs)
    verify_gap(rows, b_low, b_high)
    verify_witness(source["supertrace.py"]["moments"], rows, b_low)
    verify_retuning(fit, make_rows, scalars, inputs, gamma_low, eps_low, bare_low)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory containing the five hash-checked inputs")
    args = parser.parse_args()
    if args.pins:
        verify_inputs(args.pins, offline=True)
        verify(args.pins)
    else:
        with TemporaryDirectory() as temporary:
            directory = Path(temporary)
            verify_inputs(directory, offline=False)
            verify(directory)
