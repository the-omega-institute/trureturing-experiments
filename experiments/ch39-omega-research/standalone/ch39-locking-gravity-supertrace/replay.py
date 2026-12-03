"""Replay signed gravity and the common cutoff-mixture bound for the locking bridge."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, arb, ctx
from sympy import fraction

RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
PINS = ("fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
        "595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed")
SOURCES = {
    "triality-locking-vacuum": "21addf66c750152abd74810444bd9c8acb66f37bcf6155e064afdd4b5c3fa0d1",
    "locking-vector-spectrum": "65a4b48c33fe8948d00061838a210c84020d4d659a041362750600e56909bf40",
    "three-family-locking-masses": "b8ff847bc8a44b89bb7c9759520215690fd8a6156c7dbe3e480ec707186e504f",
    "locking-scalar-spectrum": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "locking-coupling-match": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "shell-zero-mass-hierarchy": "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4",
    "weighted-arc-zero-phase": "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
    "common-shell-planck-scale": "ec8c0c5cd7bef9e4e71c2fa3e22ddca1b8ba7ee967d5c2ab9a7f7ad494627da5",
}
# Per real scalar, Weyl component, Dirac component, gauge generator and Proca field.
SCALAR, WEYL, DIRAC, GAUGE, PROCA = ((1, 1), (-2, 1), (-4, 2), (2, -4), (3, -3))


def verify_inputs(directory, offline):
    for name, digest in SOURCES.items():
        file = directory / f"ch39-{name}.py"
        if offline:
            assert sha256(file.read_bytes()).hexdigest() == digest, file.name
            continue
        relative = f"experiments/ch39-omega-research/replay/{file.name}"
        for pin in PINS:
            with urlopen(f"{RAW}/{pin}/{relative}", timeout=12) as response:
                data = response.read(100_000)
            assert sha256(data).hexdigest() == digest, (pin, file.name)
        file.write_bytes(data)


def heat_rows(v, g5, g10, yukawa_x, yukawa_y, mp, scalar_rows, include_h):
    unit = (v/mp)**2
    total = 3*g5**2 + g10**2
    gap = ((3*g5**2 - g10**2)**2 + 4*g5**2*g10**2).sqrt()
    rows = [(GAUGE, 12, arb(0)), (PROCA, 12, unit*total),
            (PROCA, 12, unit*(total-gap)/2), (PROCA, 12, unit*(total+gap)/2),
            (PROCA, 75, unit*g10**2),
            (WEYL, 45, arb(0)), (DIRAC, 9, unit*yukawa_x**2),
            (DIRAC, 21, unit*yukawa_y**2), (SCALAR, 1, arb(0))]
    rows.extend((SCALAR, n, unit*t) for t, n in scalar_rows)
    if include_h:
        rows.extend([(SCALAR, 4, arb(0)), (SCALAR, 6, unit)])
    return rows


def moments(rows, x):
    sr, s0 = arb(0), arb(0)
    for (g, six_alpha), count, z in rows:
        u = z/x
        e2, e3 = (arb(1), arb(1)/2) if z.is_zero() else (u.expint(2), u.expint(3))
        sr += (arb(count*six_alpha)/6)*e2
        s0 += (count*g)*e3
    return sr, s0


def ultraviolet(rows):
    return tuple(sum(kind[i]*n for kind, n, _ in rows) for i in (0, 1))


def cutoff_bounds(rows, a):
    pi = arb.pi()
    b, six_a = ultraviolet(rows)
    total = arb(six_a)/6
    a_plus = sum(arb(n*kind[1])/6 for kind, n, _ in rows if kind[1] > 0)
    a_abs = sum(arb(n*abs(kind[1]))/6 for kind, n, _ in rows)
    b_plus = sum(n*kind[0] for kind, n, _ in rows if kind[0] > 0)
    cap = a("2e-7")
    earliest = 2*pi/a_plus
    assert all(z.is_zero() or 0 < z < cap for _, _, z in rows)
    assert total - a_abs*cap/earliest > 0
    assert arb(b)/2 - b_plus*cap/earliest > 0
    dip = a_plus**2*cap/(2*pi*total)
    assert dip < a("7e-5")
    return dip


def solve(rows, a):
    pi = arb.pi()
    lo, hi = Fraction(1, 10), Fraction(4)

    def newton_residual(x):
        return x*moments(rows, x)[0] - 2*pi

    assert newton_residual(a(lo)) < 0 < newton_residual(a(hi))
    for _ in range(50):
        mid = (lo+hi)/2
        residual = newton_residual(a(mid))
        if residual > 0:
            hi = mid
        else:
            assert residual < 0
            lo = mid
    x = a(lo).union(a(hi))
    # Evaluate both moments over the full verified cutoff interval.
    sr, s0 = moments(rows, x)
    return x, x.sqrt(), sr, s0, -x*x*s0/(4*pi)


def certify_mixtures(rows, result, a):
    x, _, _, s0, _ = result
    z_cap = Fraction(1, 5_000_000)
    threshold = Fraction(1, 50)
    x_lo, x_hi = Fraction(1639, 1000), Fraction(41, 25)
    assert a(x_lo) < x < a(x_hi)
    assert all(z.is_zero() or 0 < z < a(z_cap) for _, _, z in rows)

    alpha_plus = sum(Fraction(n * kind[1], 6) for kind, n, _ in rows if kind[1] > 0)
    alpha_minus = -sum(Fraction(n * kind[1], 6) for kind, n, _ in rows if kind[1] < 0)
    g_plus = sum(n * kind[0] for kind, n, _ in rows if kind[0] > 0)
    g_minus = -sum(n * kind[0] for kind, n, _ in rows if kind[0] < 0)
    assert (alpha_plus, alpha_minus, g_plus, g_minus) == (
        Fraction(404, 6), Fraction(381, 6), 656, 210)
    alpha = alpha_plus - alpha_minus
    g = g_plus - g_minus
    u = z_cap / x_lo
    alpha_low, alpha_high = alpha - alpha_plus*u, alpha + alpha_minus*u
    assert alpha_low > 0
    assert x_lo*(g-g_plus*u) > 190*alpha_high
    assert x_hi*(g+g_minus*u) < 192*alpha_low

    # Rational bounds for the intercept, curvature and small-cutoff gap.
    pi = arb.pi()
    pi_lower = Fraction(157, 50)
    assert pi > a(pi_lower)
    assert Fraction(g, 2)*x_hi**2 + g_minus*z_cap*x_hi - 190*2*pi_lower < -593
    assert g - Fraction(g_plus, 2)*(z_cap/threshold)**2 - (
        192*alpha_plus*z_cap/threshold**2) > 439
    assert 593 - 192*alpha_plus*threshold - Fraction(g_minus, 2)*threshold**2 > 124*x_hi**2
    assert Fraction(439, 2) > 124

    # Enclose the actual tangent, separately from the rational inequalities.
    terms = [(kind, n, (-z/x).exp()) for kind, n, z in rows]
    d_a = sum(a(Fraction(n * kind[1], 6))*e for kind, n, e in terms)
    d_b = x*sum(n*kind[0]*e for kind, n, e in terms)
    assert d_a > 0
    slope = d_b / d_a
    b_star = x*x*s0
    target = 2*pi
    intercept = b_star - slope*target
    assert 190 < slope < 192 and intercept < -593

    # Use exact endpoint locations and weights defined by the Newton constraint.
    def point(t):
        if t == 0:
            return arb(0), arb(0)
        sr, s0 = moments(rows, t)
        return t*sr, t*t*s0

    for left, right in ((0, 2), (Fraction(1, 100), 20), (Fraction(8, 5), Fraction(17, 10))):
        lo, hi = a(left), a(right)
        a_lo, b_lo = point(lo)
        a_hi, b_hi = point(hi)
        assert a_lo < target < a_hi
        p = (a_hi - target)/(a_hi - a_lo)
        assert 0 < p < 1
        assert (p*a_lo + (1-p)*a_hi - target).contains(0)
        distance = p*(lo-x)**2 + (1-p)*(hi-x)**2
        penalty = Fraction(439, 2) if left >= threshold else Fraction(124)
        assert p*b_lo + (1-p)*b_hi - b_star > a(penalty)*distance
    return slope, intercept


def verify(directory):
    ctx.prec = 180

    def load(name):
        return run_path(str(directory / f"ch39-{name}.py"))

    for name in ("triality-locking-vacuum", "locking-vector-spectrum",
                 "three-family-locking-masses", "weighted-arc-zero-phase"):
        run_path(str(directory / f"ch39-{name}.py"), run_name="__main__")
    spectrum, indices = load("locking-scalar-spectrum")["spectrum"]()
    assert spectrum == {(1, 0): 112, (1, -2): 66, (1, -4): 49, (1, -6): 96,
                        (1, -10): 14, (1, -12): 14, (1, -48): 1, (1, -10, 12): 24}
    assert indices[1, 0] == [35, 33, 32]
    scalar_rows = [(arb(-factor[-1]), n) for factor, n in spectrum.items()
                   if len(factor) == 2 and factor[-1]]
    scalar_rows.extend((5+sign*arb(13).sqrt(), spectrum[1, -10, 12]) for sign in (-1, 1))
    assert sum(n for _, n in scalar_rows) == 288

    graph = load("weighted-arc-zero-phase")
    a, _, fit = load("shell-zero-mass-hierarchy")["parameters"]()
    mp = a("1.22089e19")
    num, den = fraction(graph["response"](3))
    value = graph["evaluated"]
    all_rows = []
    mixtures = []
    for j in range(11485, 11491):
        zero = acb.zeta_zero(j)
        assert zero.real == a("1/2")
        gamma = zero.imag
        u = 1 - 1/(2*(gamma**2 + a("1/4")))
        epsilon = value(num, u)/value(den, u)
        g_low, v, log_x, g5, g10 = fit(epsilon, a(1))
        yukawa_x = log_x.exp()
        yukawa_y = epsilon*yukawa_x
        assert a("7.59e14") < v < a("7.63e14")
        assert a("1.33") < yukawa_x < a("1.35")
        assert g5 > 0 and g10 > 0 and 3*g5**2+g10**2 < 48
        assert v*yukawa_y > 1000 and yukawa_y < yukawa_x
        bare_mp = v/g_low*(2*arb.pi()*(gamma**2+30+a("1/4")+a("2/15")) /
                           (3*arb(5).sqrt()/2)).sqrt()
        assert a("1.870e19") < bare_mp < a("1.873e19")
        b = (bare_mp/mp)**2
        assert a("2.34") < b < a("2.36")

        for include_h in (False, True):
            rows = heat_rows(v, g5, g10, yukawa_x, yukawa_y, mp, scalar_rows, include_h)
            h = 10*include_h
            uv = [(GAUGE, 123, 0), (SCALAR, 400+h, 0), (WEYL, 105, 0)]
            assert ultraviolet(uv) == ultraviolet(rows) == (436+h, 13+h)
            ir = [r for r in rows if r[2].is_zero()]
            assert ultraviolet(ir) == (-65+4*include_h, -2+4*include_h)
            dip = cutoff_bounds(rows, a)
            assert b - dip > 1
            result = solve(rows, a)
            q_lo, q_hi, c_lo, c_hi = (
                ("1.280270", "1.280272", "-47.67633", "-47.67631") if include_h else
                ("1.702919", "1.702921", "-145.88929", "-145.88926")
            )
            assert a(q_lo) < result[1] < a(q_hi)
            assert a(c_lo) < result[-1] < a(c_hi)
            all_rows.append((j, include_h, result))
            if include_h:
                mixtures.append((j, *certify_mixtures(rows, result, a)))
    for include_h in (False, True):
        combined = [values for _, h, values in all_rows if include_h == h]
        description = "matched fundamental included" if include_h else "locking core"
        print(description)
        for label, series in zip(("x", "Q/M_P", "S_R", "S_0", "Lambda G"), zip(*combined)):
            box = series[0]
            for part in series[1:]:
                box = box.union(part)
            print(f"  {label}: {box.str(14)}")
    print("Six actual zeros verified. Inherited bare Einstein coefficient: 2.34 < b < 2.36.")
    print("Global one-loop lower bound: K_ind > -0.00007 in both spectra.")
    for j, slope, intercept in mixtures:
        print(f"  zero {j}: slope {slope.str(14)}, intercept {intercept.str(14)}")
    print("Support gap >= 124*(x-x*)^2 globally and >= (439/2)*(x-x*)^2 for x >= 1/50.")
    print("Checked three Newton-normalized two-atom laws per zero, including the zero endpoint.")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the source certificates execute.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory with the hash-pinned scripts")
    args = parser.parse_args()
    if args.pins:
        verify_inputs(args.pins, offline=True)
        verify(args.pins)
    else:
        with TemporaryDirectory(prefix="ch39-locking-") as name:
            directory = Path(name)
            verify_inputs(directory, offline=False)
            verify(directory)


if __name__ == "__main__":
    main()
